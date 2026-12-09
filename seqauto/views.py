import os
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import timedelta
from typing import Optional, Union

from django.conf import settings
from django.contrib import messages
from django.contrib.contenttypes.models import ContentType
from django.contrib.humanize.templatetags.humanize import naturaltime
from django.core.exceptions import PermissionDenied
from django.db.models import QuerySet
from django.http import Http404
from django.http.response import HttpResponse, HttpResponseRedirect, JsonResponse
from django.shortcuts import get_object_or_404, render
from django.urls import reverse
from django.utils import timezone
from django.utils.html import format_html
from django.views.decorators.http import require_POST

from eventlog.models import ApiRequestLog, create_event
from genes.models import CanonicalTranscriptCollection
from library.log_utils import log_traceback
from patients.enums import NucleicAcid
from patients.models import Extraction, Patient
from seqauto import forms
from seqauto.enrichment_kit_setup import (
    reload_coverage_for_canonical_transcripts,
    upload_gene_table,
)
from seqauto.enums import QCCompareType
from seqauto.forms import (
    AllEnrichmentKitForm,
    AutocompleteSequencingRunForm,
    EnrichmentKitSettingsForm,
    GeneTableUploadForm,
    SequencingRunForm,
)
from seqauto.illumina.run_parameters import get_run_parameters
from seqauto.models import (
    QC,
    AlignmentFile,
    DragenTSO500CombinedVariantOutput,
    EnrichmentKit,
    Experiment,
    FastQC,
    Flagstats,
    GoldGeneCoverageCollection,
    GoldReference,
    JointCalledVCF,
    LibraryQC,
    LibraryQCMetric,
    QCGeneCoverage,
    QCType,
    SequencingRun,
    SequencingSample,
    SingleSampleVCF,
    UnalignedReads,
)
from seqauto.qc.library_qc_summary import summarise_library_qc
from seqauto.qc.sequencing_run_utils import SEQUENCING_RUN_QC_COLUMNS
from seqauto.seqauto_permissions import can_write_seqauto
from snpdb.enums import ProcessingStatus
from snpdb.models import VCF, Sample, UserSettings
from upload.enums import UploadedFileTypes
from upload.models import UploadPipeline
from upload.tasks.retry_upload_pipelines_task import (
    fail_stuck_upload_pipelines,
    get_retryable_upload_pipelines,
    retry_message,
    retry_upload_pipelines,
)


def sequencing_data(request):
    return render(request, 'seqauto/sequencing_data.html')


def experiments(request):
    return render(request, 'seqauto/experiments.html')


def sequencing_runs(request):
    context = {
        "enrichment_kit_form": AllEnrichmentKitForm(),
        "sequencing_run_form": AutocompleteSequencingRunForm(),
    }
    return render(request, 'seqauto/sequencing_runs.html', context)


def unaligned_reads(request):
    return render(request, 'seqauto/unaligned_reads.html')


def alignment_files(request):
    return render(request, 'seqauto/alignment_files.html')


def vcf_files(request):
    return render(request, 'seqauto/vcf_files.html')


def qcs(request):
    return render(request, 'seqauto/qc.html')


def view_experiment(request, experiment_id):
    experiment = get_object_or_404(Experiment, pk=experiment_id)
    context = {"experiment": experiment}
    return render(request, 'seqauto/view_experiment.html', context)


def get_illumina_qc_and_show_stats_for_sample_sheet(sample_sheet):
    try:
        illumina_qc = sample_sheet.illuminaflowcellqc
        show_stats = True
    except Exception:
        illumina_qc = None
        show_stats = False

    return illumina_qc, show_stats


@dataclass
class RunVCF:
    """ A VCF made from a run: the seqauto record of the file on disk (None when it was uploaded
        and linked afterwards, eg the RNA arm's SpliceGirl VCF) next to the imported snpdb VCF """
    record: Optional[Union[SingleSampleVCF, JointCalledVCF]]
    vcf: Optional[VCF]
    can_view: bool
    label: Optional[str] = None
    # Earlier VCFs this one replaced, newest first, through every re-send - they no longer have a run link of their own (#2929)
    replaced_vcfs: list[VCF] = field(default_factory=list)

    @property
    def is_joint_called(self) -> bool:
        return isinstance(self.record, JointCalledVCF)

    @property
    def record_url(self) -> Optional[str]:
        if isinstance(self.record, JointCalledVCF):
            return reverse("view_joint_called_vcf", kwargs={"joint_called_vcf_id": self.record.pk})
        if isinstance(self.record, SingleSampleVCF):
            return reverse("view_single_sample_vcf", kwargs={"single_sample_vcf_id": self.record.pk})
        return None


def _get_sequencing_run_vcfs(sequencing_run: SequencingRun, sample_sheet, user) -> dict:
    """ VCFs with more than one sample belong to the run, the rest to their sequencing sample """

    def run_vcf(record, vcf, label=None) -> RunVCF:
        return RunVCF(record=record, vcf=vcf, can_view=bool(vcf and vcf.can_view(user)), label=label)

    sheet_sequencing_sample_ids = set(sample_sheet.sequencingsample_set.values_list("pk", flat=True))
    multi_sample_vcfs = []
    sequencing_sample_vcfs = defaultdict(list)

    for joint_called_vcf in sample_sheet.get_joint_called_vcfs():
        sequencing_sample_ids = list(joint_called_vcf.get_sequencing_samples().values_list("pk", flat=True))
        rv = run_vcf(joint_called_vcf, joint_called_vcf.vcf)
        if len(sequencing_sample_ids) == 1 and sequencing_sample_ids[0] in sheet_sequencing_sample_ids:
            sequencing_sample_vcfs[sequencing_sample_ids[0]].append(rv)
        else:
            multi_sample_vcfs.append(rv)

    uploaded_qs = sequencing_run.vcffromsequencingrun_set.filter(vcf__uploadedvcf__backendvcf__isnull=True)
    for vcf_for_run in uploaded_qs.select_related("vcf__uploadedvcf__file_upload"):
        vcf = vcf_for_run.vcf
        label = "Uploaded VCF"
        if hasattr(vcf, "uploadedvcf") and vcf.uploadedvcf.file_upload.file_type != UploadedFileTypes.VCF:
            label = vcf.uploadedvcf.file_upload.get_file_type_display()
        rv = run_vcf(None, vcf, label)
        sequencing_sample_ids = list(vcf.sample_set.values_list("samplefromsequencingsample__sequencing_sample", flat=True))
        if len(sequencing_sample_ids) == 1 and sequencing_sample_ids[0] in sheet_sequencing_sample_ids:
            sequencing_sample_vcfs[sequencing_sample_ids[0]].append(rv)
        else:
            multi_sample_vcfs.append(rv)

    single_sample_vcfs = {}
    ss_vcf_qs = SingleSampleVCF.objects.filter(sequencing_sample__sample_sheet=sample_sheet)
    for single_sample_vcf in ss_vcf_qs.select_related("backendvcf__uploaded_vcf__vcf"):
        single_sample_vcfs[single_sample_vcf.pk] = run_vcf(single_sample_vcf, single_sample_vcf.vcf)

    run_vcfs = {
        "multi_sample_vcfs": multi_sample_vcfs,
        "sequencing_sample_vcfs": dict(sequencing_sample_vcfs),
        "single_sample_vcfs": single_sample_vcfs,
    }
    _add_replaced_vcfs(run_vcfs)
    return run_vcfs


def _iter_run_vcfs(run_vcfs: dict):
    """ Every RunVCF from _get_sequencing_run_vcfs """
    yield from run_vcfs["multi_sample_vcfs"]
    yield from run_vcfs["single_sample_vcfs"].values()
    for sample_run_vcfs in run_vcfs["sequencing_sample_vcfs"].values():
        yield from sample_run_vcfs


def _add_replaced_vcfs(run_vcfs: dict):
    run_vcf_by_vcf_id = defaultdict(list)
    for run_vcf in _iter_run_vcfs(run_vcfs):
        if run_vcf.vcf:
            run_vcf_by_vcf_id[run_vcf.vcf.pk].append(run_vcf)
    for vcf_id, earlier_vcfs in VCF.get_earlier_vcfs(run_vcf_by_vcf_id).items():
        for run_vcf in run_vcf_by_vcf_id[vcf_id]:
            run_vcf.replaced_vcfs = earlier_vcfs


def _get_run_upload_pipelines_qs(run_vcfs: dict) -> QuerySet[UploadPipeline]:
    """ The import pipelines of the run's VCFs (from _get_sequencing_run_vcfs) """
    vcf_ids = {run_vcf.vcf.pk for run_vcf in _iter_run_vcfs(run_vcfs) if run_vcf.vcf}
    return UploadPipeline.objects.filter(uploadedvcf__vcf__in=vcf_ids)


def _get_run_import_counts(run_vcfs: dict, user) -> dict:
    """ For the run page's retry form (#2188): failed imports the user may retry, and imports still processing -
        the retry checks whether a worker is still running those """
    upload_pipelines_qs = _get_run_upload_pipelines_qs(run_vcfs)
    return {
        "num_retryable_imports": len(get_retryable_upload_pipelines(upload_pipelines_qs, user)),
        "num_processing_imports": upload_pipelines_qs.filter(status=ProcessingStatus.PROCESSING).count(),
    }


@require_POST
def sequencing_run_retry_failed_imports(request, sequencing_run_id):
    sequencing_run = get_object_or_404(SequencingRun, pk=sequencing_run_id)
    sample_sheet = sequencing_run.get_current_sample_sheet()
    run_vcfs = _get_sequencing_run_vcfs(sequencing_run, sample_sheet, request.user)
    upload_pipelines_qs = _get_run_upload_pipelines_qs(run_vcfs)
    num_stuck = fail_stuck_upload_pipelines(upload_pipelines_qs)
    num_queued = retry_upload_pipelines(get_retryable_upload_pipelines(upload_pipelines_qs, request.user))
    messages.add_message(request, messages.INFO, retry_message(num_queued, num_stuck))
    return HttpResponseRedirect(reverse("view_sequencing_run", kwargs={"sequencing_run_id": sequencing_run.pk}))


@dataclass
class RunSampleRow:
    """ A sample sheet row with the Sample imported for it (None if not imported yet). The Sample's
        extraction is the join key, falling back on the sequencing sample's claim """
    sequencing_sample: SequencingSample
    sample: Optional[Sample]
    can_view_vcf: bool

    @property
    def extraction(self) -> Optional[Extraction]:
        if self.sample and self.sample.extraction:
            return self.sample.extraction
        return self.sequencing_sample.extraction

    @property
    def patient(self) -> Optional[Patient]:
        if extraction := self.extraction:
            return extraction.specimen.patient
        if self.sample:
            return self.sample.patient
        return None

    @property
    def match_record(self) -> Union[Sample, SequencingSample]:
        """ Whichever of the pair carries the extraction match status """
        if self.sample and self.sample.extraction_match_status:
            return self.sample
        return self.sequencing_sample


def _get_sequencing_run_patients(sample_sheet, user) -> dict:
    """ Sample sheet rows grouped patient -> extraction, the rows without a patient left over as unmatched """
    sequencing_samples = sample_sheet.sequencingsample_set.select_related(
        "extraction__specimen__patient", "extraction__specimen__tissue",
    ).prefetch_related(
        "samplefromsequencingsample_set__sample__extraction__specimen__patient",
        "samplefromsequencingsample_set__sample__extraction__specimen__tissue",
        "samplefromsequencingsample_set__sample__patient",
        "samplefromsequencingsample_set__sample__vcf",
    )
    rows = []
    for ss in sequencing_samples:
        samples = [sfss.sample for sfss in ss.samplefromsequencingsample_set.all()] or [None]
        for sample in samples:
            can_view_vcf = bool(sample and sample.vcf.can_view(user))
            rows.append(RunSampleRow(sequencing_sample=ss, sample=sample, can_view_vcf=can_view_vcf))
    rows.sort(key=lambda r: r.sequencing_sample.sample_number)

    extractions_by_patient = defaultdict(lambda: defaultdict(list))
    unmatched = []
    for row in rows:
        if patient := row.patient:
            extractions_by_patient[patient][row.extraction].append(row)
        else:
            unmatched.append(row)

    pair_urls_by_sequencing_sample = _tso500_pair_urls_by_sequencing_sample(sample_sheet.sequencing_run)
    run_patients = []
    for patient, rows_by_extraction in sorted(extractions_by_patient.items(), key=lambda pe: str(pe[0])):
        tso500_pairs = {}
        for rows_for_extraction in rows_by_extraction.values():
            for row in rows_for_extraction:
                tso500_pairs.update(pair_urls_by_sequencing_sample.get(row.sequencing_sample.pk, {}))
        run_patients.append({"patient": patient, "extractions": list(rows_by_extraction.items()),
                             "tso500_pairs": sorted(tso500_pairs.items())})
    return {"run_patients": run_patients, "unmatched_run_samples": unmatched}


def _tso500_pair_urls_by_sequencing_sample(sequencing_run) -> dict[int, dict[str, str]]:
    """ {sequencing_sample_id: {pair_id: url}} - joined on the arms' sheet rows rather than the specimen, as the
        pair's accession can be a different specimen of the patient than the one the sheet row was claimed for """
    pair_urls = defaultdict(dict)
    cvo_qs = DragenTSO500CombinedVariantOutput.objects.filter(sequencing_run_name=sequencing_run.name)
    for cvo in cvo_qs.only("sequencing_run_name", "pair_id", "dna_sequencing_sample", "rna_sequencing_sample"):
        for sequencing_sample_id in (cvo.dna_sequencing_sample_id, cvo.rna_sequencing_sample_id):
            if sequencing_sample_id:
                pair_urls[sequencing_sample_id][cvo.pair_id] = cvo.get_absolute_url()
    qc_qs = LibraryQC.objects.filter(sequencing_run_name=sequencing_run.name, sequencing_sample__isnull=False)
    for qc in qc_qs.only("sequencing_run_name", "pair_id", "sequencing_sample"):
        pair_urls[qc.sequencing_sample_id][qc.pair_id] = qc.get_absolute_url()
    return pair_urls


API_LOG_NOTE_MESSAGE_DAYS = 7


def _add_recent_api_log_note_message(request, sequencing_run):
    """ Points an admin at the API Log tab when a recent call did something to the run worth knowing about,
        eg moved its data onto a re-sent sample sheet (#2349) """
    content_type = ContentType.objects.get_for_model(SequencingRun)
    since = timezone.now() - timedelta(days=API_LOG_NOTE_MESSAGE_DAYS)
    latest = ApiRequestLog.for_object(content_type, sequencing_run.pk).filter(created__gte=since) \
        .exclude(notes=[]).order_by("-created").first()
    if latest:
        api_log_url = reverse("view_sequencing_run_tab", kwargs={"sequencing_run_id": sequencing_run.pk,
                                                                 "tab": "api-log"})
        message = format_html('API call {}: {} - see the <a href="{}">API Log</a>',
                              naturaltime(latest.created), latest.notes[0], api_log_url)
        messages.add_message(request, messages.INFO, message, extra_tags="html")


def view_sequencing_run(request, sequencing_run_id, tab=None):
    sequencing_run = get_object_or_404(SequencingRun, pk=sequencing_run_id)

    sequencing_run_form = SequencingRunForm(request.POST or None, instance=sequencing_run)
    if request.method == "POST":
        if not request.user.is_staff:
            msg = "Only admin users can alter sequencing runs!"
            raise PermissionDenied(msg)

        if sequencing_run_form.is_valid():
            for f in sequencing_run_form.changed_data:
                val = sequencing_run_form.cleaned_data.get(f)
                message = f"{f} set to {val}"
                #SequencingRunModification.objects.create(sequencing_run=sequencing_run,
                #                                         user=request.user,
                #                                         message=message)

            sequencing_run = sequencing_run_form.save()

    context = {
        "sequencing_run": sequencing_run,
        "sequencing_run_form": sequencing_run_form,
        'tab': tab,
        "show_api_log": request.user.is_superuser and ApiRequestLog.has_any_for_model(SequencingRun),
        "combined_variant_outputs": DragenTSO500CombinedVariantOutput.objects.filter(
            sequencing_run_name=sequencing_run.name).select_related("specimen").order_by("pair_id"),
        "library_qc_summaries": summarise_library_qc(
            LibraryQC.objects.filter(sequencing_run_name=sequencing_run.name)
                             .select_related("specimen")
                             .order_by("pair_id", "nucleic_acid", "category")),
    }

    try:  # May not have sample sheet and die
        sample_sheet = sequencing_run.get_current_sample_sheet()
        illumina_qc, show_stats = get_illumina_qc_and_show_stats_for_sample_sheet(sample_sheet)
        has_sequencing_sample_data = sample_sheet.sequencingsample_set.filter(sequencingsampledata__isnull=False).exists()
        context['sample_sheet'] = sample_sheet
        context['illumina_qc'] = illumina_qc
        context['show_stats'] = show_stats
        context['has_sequencing_sample_data'] = has_sequencing_sample_data
        context["sequencing_samples"] = sample_sheet.sequencingsample_set.order_by("sample_number").select_related(
            "enrichment_kit",
        ).prefetch_related("samplefromsequencingsample_set__sample__patient",
                           "samplefromsequencingsample_set__sample__vcf", "sequencingsampledata_set")
        run_vcfs = _get_sequencing_run_vcfs(sequencing_run, sample_sheet, request.user)
        context.update(run_vcfs)
        if settings.UPLOAD_ENABLED:
            context.update(_get_run_import_counts(run_vcfs, request.user))
        context.update(_get_sequencing_run_patients(sample_sheet, request.user))
    except Exception:
        log_traceback()

    if request.user.is_superuser:
        _add_recent_api_log_note_message(request, sequencing_run)

    if not tab:
        tab = "patients" if context.get("run_patients") else "data"
    context['active_tab'] = tab
    return render(request, 'seqauto/view_sequencing_run.html', context)


@dataclass
class TSO500PairArm:
    """ One nucleic acid arm of a TSO 500 pair, as far as each feed has reached it: the file's sample
        name, the run's sheet row, the imported Sample and the QC categories about that arm """
    nucleic_acid: str
    sample_name: str
    sequencing_sample: Optional[SequencingSample]
    sample: Optional[Sample]
    library_qc: list[LibraryQC]


def _tso500_pair_arms(cvo: Optional[DragenTSO500CombinedVariantOutput],
                      library_qc: list[LibraryQC], user) -> list[TSO500PairArm]:
    """ A row per arm the pair has, from whichever of the two records landed - the analysis names both
        arms' sample IDs, and each QC category names the arm it is about """
    arms = []
    for nucleic_acid in (NucleicAcid.DNA, NucleicAcid.RNA):
        arm_qc = [qc for qc in library_qc if qc.nucleic_acid == nucleic_acid]
        sample_name = ""
        sequencing_sample = None
        sample = None
        if cvo:
            prefix = "dna" if nucleic_acid == NucleicAcid.DNA else "rna"
            sample_name = getattr(cvo, f"{prefix}_sample_name")
            sequencing_sample = getattr(cvo, f"{prefix}_sequencing_sample")
            sample = getattr(cvo, f"{prefix}_sample")
        if sequencing_sample is None and arm_qc:
            sequencing_sample = next((qc.sequencing_sample for qc in arm_qc if qc.sequencing_sample), None)
        if not (sample_name or sequencing_sample or arm_qc):
            continue
        if sample and not sample.can_view(user):
            sample = None
        arms.append(TSO500PairArm(nucleic_acid=NucleicAcid(nucleic_acid).label,
                                  sample_name=sample_name or (sequencing_sample.sample_name if sequencing_sample else ""),
                                  sequencing_sample=sequencing_sample, sample=sample, library_qc=arm_qc))
    return arms


@dataclass
class LibraryQCRow:
    """ One line of the pair page's Library QC table - a metric under the arm and category it belongs to.
        The arm and category cells span their metrics' lines, so are set on the first line of each only """
    metric: Optional[LibraryQCMetric]
    arm: Optional[TSO500PairArm] = None
    arm_rowspan: int = 0
    qc: Optional[LibraryQC] = None
    qc_rowspan: int = 0


def _library_qc_rows(arms: list[TSO500PairArm]) -> list[LibraryQCRow]:
    """ Every arm's categories and their metrics as one table. A category with no metrics still gets a line
        so its call is shown """
    rows = []
    for arm in arms:
        arm_rows = []
        for qc in arm.library_qc:
            metrics = qc.metric_rows or [None]
            arm_rows.append(LibraryQCRow(metric=metrics[0], qc=qc, qc_rowspan=len(metrics)))
            arm_rows.extend(LibraryQCRow(metric=metric) for metric in metrics[1:])
        if arm_rows:
            arm_rows[0].arm = arm
            arm_rows[0].arm_rowspan = len(arm_rows)
            rows.extend(arm_rows)
    return rows


def view_tso500_pair(request, sequencing_run_name, pair_id):
    """ One sequenced TSO 500 pair on one run: the DRAGEN analysis of it and the library QC of its arms,
        which are keyed the same way and are the two halves of what a scientist asks about a case """
    cvo = DragenTSO500CombinedVariantOutput.objects.filter(sequencing_run_name=sequencing_run_name,
                                                           pair_id=pair_id) \
        .select_related("sequencing_run", "specimen__patient", "file_upload").first()
    library_qc = list(LibraryQC.objects.filter(sequencing_run_name=sequencing_run_name, pair_id=pair_id)
                      .select_related("sequencing_run", "specimen__patient", "sequencing_sample", "file_upload")
                      .order_by("nucleic_acid", "category"))
    if cvo is None and not library_qc:
        raise Http404(f"No DRAGEN TSO500 records for pair '{pair_id}' on run '{sequencing_run_name}'")

    records = [cvo, *library_qc] if cvo else library_qc
    sequencing_run = next((r.sequencing_run for r in records if r.sequencing_run_id), None)
    if specimen := next((r.specimen for r in records if r.specimen_id), None):
        specimen.check_can_view(request.user)
    elif sequencing_run is None and not request.user.is_superuser:
        # Nothing to read it through - the pair claims no specimen and names no run we have registered
        raise PermissionDenied(f"'{pair_id}' is attached to no specimen or sequencing run")

    arms = _tso500_pair_arms(cvo, library_qc, request.user)
    context = {
        "sequencing_run_name": sequencing_run_name,
        "pair_id": pair_id,
        "sequencing_run": sequencing_run,
        "specimen": specimen,
        "specimen_match_error": next((r.specimen_match_error for r in records if r.specimen_match_error), None),
        "specimen_reference": next((r.specimen_reference for r in records if r.specimen_reference), ""),
        "cvo": cvo,
        "cvo_file_upload": cvo.file_upload if cvo and cvo.file_upload and
                           cvo.file_upload.can_view(request.user) else None,
        # [Analysis Status] and the measured date are the pair's, carried by each of its QC rows
        "library_qc": library_qc[0] if library_qc else None,
        "arms": arms,
        "library_qc_rows": _library_qc_rows(arms),
    }
    return render(request, 'seqauto/view_tso500_pair.html', context)


def view_sequencing_run_stats_tab(request, sequencing_run_id):
    sequencing_run = get_object_or_404(SequencingRun, pk=sequencing_run_id)

    compare_against = [QCCompareType.ALL_RUNS]
    if sequencing_run.sequencer.sequencingrun_set.exclude(pk=sequencing_run).exists():
        compare_against.append(QCCompareType.SEQUENCER)

    if sequencing_run.enrichment_kit:
        if sequencing_run.enrichment_kit.sequencingrun_set.exclude(pk=sequencing_run).exists():
            compare_against.append(QCCompareType.ENRICHMENT_KIT)
        if sequencing_run.enrichment_kit.get_gold_sequencing_runs_qs().exists():
            compare_against.append(QCCompareType.GOLD_ENRICHMENT_KIT_RUNS)

    graph_form = forms.QCCompareTypeForm(columns=SEQUENCING_RUN_QC_COLUMNS,
                                         compare_against=compare_against)
    sample_sheet = sequencing_run.get_current_sample_sheet()
    illumina_qc, show_stats = get_illumina_qc_and_show_stats_for_sample_sheet(sample_sheet)
    read_q30s = None
    try:
        read_q30s = {read: illumina_qc.readq30_set.get(read=read).percent for read in ['R1', 'R2']}
    except Exception:
        pass

    context = {"sequencing_run": sequencing_run,
               'graph_form': graph_form,
               'read_q30s': read_q30s,
               'show_stats': show_stats,
               'illumina_qc': illumina_qc}
    return render(request, 'seqauto/tabs/view_sequencing_run_stats_tab.html', context)


@require_POST
def delete_sequencing_run(request, sequencing_run_id):
    sequencing_run = get_object_or_404(SequencingRun, pk=sequencing_run_id)
    if not request.user.is_superuser:
        raise PermissionDenied()

    sequencing_run.delete()
    return HttpResponse()


@require_POST
def reload_experiment_name(request, sequencing_run_id):
    sequencing_run = get_object_or_404(SequencingRun, pk=sequencing_run_id)
    if not request.user.is_superuser:
        raise PermissionDenied()

    old_experiment = sequencing_run.experiment

    # TODO: Event log message??
    run_parameters_dir = os.path.join(sequencing_run.path, settings.SEQAUTO_RUN_PARAMETERS_SUB_DIR)
    _, experiment_name = get_run_parameters(run_parameters_dir)
    experiment = None
    if experiment_name:
        experiment, _ = Experiment.objects.get_or_create(name=experiment_name)

    sequencing_run.experiment = experiment
    sequencing_run.save()

    msg = f"{sequencing_run}: experiment {old_experiment} to {experiment}"
    create_event(request.user, "SequencingRun Experiment change", msg)

    return JsonResponse(str(experiment), safe=False)


def view_unaligned_reads(request, unaligned_reads_id):
    unaligned_reads = get_object_or_404(UnalignedReads, pk=unaligned_reads_id)

    fastqs = []
    for read_id, fastq in enumerate([unaligned_reads.fastq_r1, unaligned_reads.fastq_r2]):
        try:
            fastqc = fastq.fastqc
        except FastQC.DoesNotExist:
            fastqc = None

        fastqs.append({"read_id": read_id + 1,
                       "fastq": fastq,
                       "fastqc": fastqc})

    context = {"unaligned_reads": unaligned_reads,
               "fastqs": fastqs}
    return render(request, 'seqauto/view_unaligned_reads.html', context)


def view_alignment_file(request, alignment_file_id):
    alignment_file = get_object_or_404(AlignmentFile, pk=alignment_file_id)
    form = forms.AlignmentFileForm(instance=alignment_file)

    try:
        flagstats = alignment_file.flagstats
    except Flagstats.DoesNotExist:
        flagstats = None

    context = {"alignment_file": alignment_file,
               'form': form,
               'flagstats': flagstats}
    return render(request, 'seqauto/view_alignment_file.html', context)


def view_single_sample_vcf(request, single_sample_vcf_id):
    single_sample_vcf = get_object_or_404(SingleSampleVCF, pk=single_sample_vcf_id)
    context = {"single_sample_vcf": single_sample_vcf}
    return render(request, 'seqauto/view_single_sample_vcf.html', context)


def view_vcf_file(request, vcf_file_id):
    return view_single_sample_vcf(request, vcf_file_id)


def view_joint_called_vcf(request, joint_called_vcf_id):
    joint_called_vcf = get_object_or_404(JointCalledVCF, pk=joint_called_vcf_id)
    context = {"joint_called_vcf": joint_called_vcf}
    return render(request, 'seqauto/view_joint_called_vcf.html', context)


def view_combo_vcf_file(request, combo_vcf_file_id):
    return view_joint_called_vcf(request, combo_vcf_file_id)


def view_qc(request, qc_id):
    qc = get_object_or_404(QC, pk=qc_id)
    form = forms.QCFileForm(instance=qc)

    historical_exec_summaries = list(qc.qcexecsummary_set.all())

    try:
        gene_coverage_collection = qc.qcgenecoverage.gene_coverage_collection
    except QCGeneCoverage.DoesNotExist:
        gene_coverage_collection = None

    context = {"qc": qc,
               'form': form,
               "historical_exec_summaries": historical_exec_summaries,
               "gene_coverage": gene_coverage_collection}
    return render(request, 'seqauto/view_qc.html', context)


def view_qc_exec_summary_tab(request, qc_id):
    qc = get_object_or_404(QC, pk=qc_id)
    graph_form = None
    exec_summary = None
    historical_exec_summaries = list(qc.qcexecsummary_set.all())
    if historical_exec_summaries:
        exec_summary_qc = QCType.objects.get(name="ExecSummaryQC")
        qc_exec_summary_columns = list(exec_summary_qc.qccolumn_set.all().values_list("field", flat=True))

        exec_summary = historical_exec_summaries.pop()
        coverage_columns = exec_summary.get_coverage_columns()
        graph_form = forms.QCCompareTypeForm(initial={"compare_against": QCCompareType.SEQUENCING_RUN},
                                             columns=qc_exec_summary_columns + coverage_columns)

    context = {"qc": qc,
               'graph_form': graph_form,
               "exec_summary": exec_summary}
    return render(request, 'seqauto/tabs/view_qc_exec_summary_tab.html', context)


def view_qc_gene_list_tab(request, qc_id):
    qc = get_object_or_404(QC, pk=qc_id)

    context = {"qc": qc}
    return render(request, 'seqauto/tabs/view_qc_gene_list_tab.html', context)


def view_qc_gene_coverage_collection_tab(request, qc_id):
    qc = get_object_or_404(QC, pk=qc_id)
    try:
        gene_coverage_collection = qc.qcgenecoverage.gene_coverage_collection
    except Exception:
        gene_coverage_collection = None

    context = {"qc": qc,
               "gene_coverage": gene_coverage_collection}
    return render(request, 'seqauto/tabs/view_qc_gene_coverage_collection_tab.html', context)


def view_sample_qc_tab(request, sample_id):
    sample = Sample.get_for_user(request.user, sample_id)
    try:
        qc = sample.samplefromsequencingsample.sequencing_sample.get_single_qc()
    except Exception:
        qc = None

    context = {"sample": sample,
               "qc": qc}
    return render(request, 'seqauto/tabs/view_sample_qc_tab.html', context)


def view_enrichment_kit_gene_coverage(request, enrichment_kit_id, gene_symbol):
    user_settings = UserSettings.get_for_user(request.user)
    genome_build = user_settings.default_genome_build

    enrichment_kit = get_object_or_404(EnrichmentKit, pk=enrichment_kit_id)
    context = {"enrichment_kit": enrichment_kit,
               "genome_build": genome_build,
               "gene_symbol": gene_symbol}
    return render(request, 'seqauto/view_enrichment_kit_gene_coverage.html', context)


def view_gold_coverage_summary(request, pk):
    gold_reference = get_object_or_404(GoldReference, pk=pk)
    gold_sequencing_samples_by_run = defaultdict(list)
    qs = gold_reference.goldgenecoveragecollection_set
    for ggcc in qs.order_by(GoldGeneCoverageCollection.SEQUENCING_SAMPLE_PATH):
        gold_sequencing_samples_by_run[ggcc.sequencing_run] = ggcc.sequencing_sample

    context = {"gold_reference": gold_reference,
               "gold_sequencing_samples_by_run": gold_sequencing_samples_by_run}
    return render(request, 'seqauto/view_gold_coverage_summary.html', context)


def enrichment_kits_list(request):
    return render(request, 'seqauto/enrichment_kits_list.html')


def _coverage_reloads_message(request, num_coverage_reloads: int):
    if num_coverage_reloads:
        messages.add_message(request, messages.INFO,
                             f"Reloading {num_coverage_reloads} gene coverage files for the new canonical transcripts")


def view_enrichment_kit(request, pk):
    enrichment_kit = get_object_or_404(EnrichmentKit, pk=pk)
    default_canonical_transcript_collection = CanonicalTranscriptCollection.get_default()

    settings_form = None
    gene_table_form = None
    if can_write_seqauto(request.user):
        old_collection_id = enrichment_kit.canonical_transcript_collection_id
        is_settings_post = request.method == "POST" and "save-settings" in request.POST
        is_gene_table_post = request.method == "POST" and "upload-gene-table" in request.POST
        # Its own instance, as an invalid form leaves its values on it and the page shows the saved kit
        settings_form = EnrichmentKitSettingsForm(request.POST if is_settings_post else None,
                                                  instance=EnrichmentKit.objects.get(pk=pk), user=request.user)
        gene_table_form = GeneTableUploadForm(request.POST if is_gene_table_post else None,
                                              request.FILES if is_gene_table_post else None,
                                              initial={"create_gene_list": enrichment_kit.gene_list is None})
        if is_settings_post and settings_form.is_valid():
            enrichment_kit = settings_form.save()
            messages.add_message(request, messages.INFO, "Enrichment kit saved")
            _coverage_reloads_message(request,
                                      reload_coverage_for_canonical_transcripts(enrichment_kit, old_collection_id))
            return HttpResponseRedirect(enrichment_kit.get_absolute_url())

        if is_gene_table_post and gene_table_form.is_valid():
            gene_table = gene_table_form.cleaned_data["gene_table"]
            try:
                upload = upload_gene_table(enrichment_kit, gene_table_form.cleaned_data["genome_build"],
                                           gene_table.read(), gene_table.name,
                                           create_gene_list=gene_table_form.cleaned_data["create_gene_list"])
            except ValueError as ve:
                gene_table_form.add_error("gene_table", str(ve))
            else:
                collection = upload.canonical_transcript_collection
                imported = "Imported" if upload.created else "Already imported"
                messages.add_message(request, messages.INFO,
                                     f"{imported} GeneTable as canonical transcripts: {collection.get_match_counts()}")
                if upload.gene_list:
                    messages.add_message(request, messages.INFO, f"Gene list set to '{upload.gene_list}'")
                _coverage_reloads_message(request, upload.num_coverage_reloads)
                return HttpResponseRedirect(enrichment_kit.get_absolute_url())
    elif request.method == "POST":
        raise PermissionDenied("Setting up enrichment kits requires sequencing write permission")

    context = {"enrichment_kit": enrichment_kit,
               "gold_sequencing_runs_qs": enrichment_kit.get_gold_sequencing_runs_qs(),
               "default_canonical_transcript_collection": default_canonical_transcript_collection,
               "settings_form": settings_form,
               "gene_table_form": gene_table_form}
    return render(request, 'seqauto/view_enrichment_kit.html', context)
