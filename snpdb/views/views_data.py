import json
import os
from collections import defaultdict
from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from django.conf import settings
from django.contrib import messages
from django.core.exceptions import ObjectDoesNotExist, PermissionDenied
from django.db import transaction
from django.forms.models import inlineformset_factory
from django.http import HttpRequest
from django.http.response import (
    HttpResponseRedirect,
)
from django.shortcuts import get_object_or_404, redirect, render
from django.template.defaultfilters import pluralize
from django.utils.html import format_html

from analysis.analysis_templates import get_sample_analysis
from analysis.forms import AnalysisOutputNodeChoiceForm
from analysis.models import AnalysisTemplate
from analysis.tasks.analysis_grid_export_tasks import get_annotated_download_files_cgf
from annotation.manual_variant_entry import can_create_variants, create_manual_variants
from annotation.models import (
    AnnotationVersion,
    CohortGenotypeClinVarAnnotationStats,
    CohortGenotypeGeneAnnotationStats,
    CohortGenotypeVariantAnnotationStats,
    VCFAnnotationStats,
)
from annotation.models.models_manual_variant import ManualVariantEntryCollection
from annotation.serializers import ManualVariantEntryCollectionSerializer
from annotation.tasks.calculate_sample_stats import (
    SAMPLE_STATS_CODE_VERSION,
    enqueue_cohort_stats_recompute,
)
from classification.views.classification_datatables import ClassificationColumns
from library.django_utils import (
    add_save_message,
    get_model_fields,
    set_form_read_only,
)
from library.django_utils.data_archive_mixin import DataArchivedError
from library.utils import full_class_name
from patients.forms import PatientForm
from patients.models.models_phenotype import patient_phenotypes_for_samples
from patients.views_json import get_patient_upload_csv
from snpdb import forms
from snpdb.archive import (
    ArchivePreconditionError,
    check_vcf_archive_precondition,
    mark_vcf_archive_started,
    restore_vcf,
    vcf_can_be_archived,
)
from snpdb.enums import ImportStatus
from snpdb.forms import (
    SampleChoiceForm,
    SampleForm,
    VCFChoiceForm,
)
from snpdb.import_status import set_vcf_and_samples_import_status
from snpdb.models import (
    VCF,
    Cohort,
    CohortGenotypeCollection,
    CohortGenotypeStats,
    GenomeBuild,
    GenomicIntervalsCollection,
    Sample,
    SampleLocusCount,
    SomalierRelatePairs,
    SomalierSampleExtract,
    SomalierVCFExtract,
    Variant,
    VariantZygosityCountCollection,
    VariantZygosityCountForVCF,
    VCFLengthStatsCollection,
    get_igv_data,
)
from snpdb.models.models_somalier import DUPLICATE_SAMPLE_RELATEDNESS
from snpdb.sample_file_path import (
    create_sample_file_paths,
    get_vcf_samples_with_files,
    resolve_sample_file_paths,
)
from snpdb.tasks.vcf_archive_tasks import archive_vcf_task
from snpdb.variant_contents import get_sample_variant_contents, get_vcf_variant_contents
from snpdb.views.vcf_cohort_page import vcf_cohort_page_context
from upload.enums import UploadedFileTypes
from upload.models import UploadedManualVariantEntryCollection, UploadedVCF
from upload.uploaded_file_type import retry_upload_pipeline
from upload.views.views_json import get_remaining_annotation_runs


def data(request):
    return render(request, 'snpdb/data/data.html')


def _get_vcf_sample_stats(vcf, passing_filter: bool):
    """ Count is het + hom. Reads CohortGenotypeStats per-sample rows
        (sample IS NOT NULL, filter_key NULL) for the VCF's cohort. """
    try:
        cgc = vcf.cohort.cohort_genotype_collection
    except (Cohort.DoesNotExist, CohortGenotypeCollection.DoesNotExist, DataArchivedError):
        return {}, [], ()

    ss_fields = ("sample_id", "sample__name", "variant_count", "ref_count",
                 "het_count", "hom_count", "unk_count")
    ss_values_qs = (CohortGenotypeStats.objects
                    .filter(cohort_genotype_collection=cgc, sample__vcf=vcf,
                            filter_key__isnull=True, passing_filter=passing_filter)
                    .order_by("sample")
                    .values(*ss_fields))

    sample_stats_het_hom_count = {}
    sample_names = []
    sample_zygosities = defaultdict(list)
    for value_dict in ss_values_qs:
        sample_id = value_dict.pop("sample_id")
        sample_names.append(value_dict.pop("sample__name"))
        value_dict.pop("variant_count")
        sample_stats_het_hom_count[sample_id] = value_dict["het_count"] + value_dict["hom_count"]
        for k, v in value_dict.items():
            sample_zygosities[k].append(v)

    return sample_stats_het_hom_count, sample_names, tuple(sample_zygosities.items())


def _get_vcf_sample_genotype_stats(vcf: VCF) -> dict[int, CohortGenotypeStats]:
    """ Sample ID -> per-sample stats row, so the samples table can show detected sex without an N+1 """
    try:
        cgc = vcf.cohort.cohort_genotype_collection
    except (Cohort.DoesNotExist, CohortGenotypeCollection.DoesNotExist, DataArchivedError):
        return {}

    stats_qs = CohortGenotypeStats.objects.filter(cohort_genotype_collection=cgc, sample__vcf=vcf,
                                                  filter_key__isnull=True, passing_filter=False)
    return {ss.sample_id: ss for ss in stats_qs}


def _get_vcf_length_stats(vcf: VCF) -> dict:
    vcf_length_stats = {}
    try:
        for vcf_ls in vcf.vcflengthstatscollection.vcflengthstats_set.all():
            variant_class = vcf_ls.get_variant_class_display()
            bin_edges = np.array(vcf_ls.histogram_bin_edges)
            bin_centers = [edge / 2 for edge in (bin_edges[:-1] + bin_edges[1:])]
            vcf_length_stats[variant_class] = {
                "is_log": vcf_ls.is_log,
                "bin_centers": bin_centers,
                "counts": vcf_ls.histogram_counts,
                # "width": np.diff(bin_edges),
            }
    except VCFLengthStatsCollection.DoesNotExist:
        pass
    return vcf_length_stats


def _get_vcf_infos(vcf) -> list[str]:
    infos = []
    if vcf.import_status == ImportStatus.IMPORTING:
        if num_annotation_runs := get_remaining_annotation_runs(vcf.uploadedvcf, vcf.genome_build):
            infos.append(f"Variants in VCF are being annotated: {num_annotation_runs} annotation runs remaining")
    return infos


def _get_vcf_skipped_annotation_count(vcf) -> int:
    """ Number of variants VEP was unable to annotate for a VCF (latest annotation version) - see issue #1409 """
    if annotation_version := AnnotationVersion.latest_or_none(vcf.genome_build, validate=False):
        if vas := VCFAnnotationStats.objects.filter(
                vcf=vcf, variant_annotation_version=annotation_version.variant_annotation_version).first():
            return vas.vep_skipped_count
    return 0


def _skipped_annotation_message(count: int, tab_anchor: str) -> str:
    """ HTML warning message linking to the skipped-annotation tab - see issue #1409 """
    plural = pluralize(count)
    return format_html('Variant Effect Predictor (VEP) was unable to annotate {} variant{}. '
                       '<a class="activate-tab" href="#{}">View skipped variants</a>',
                       count, plural, tab_anchor)


def view_vcf(request, vcf_id):
    vcf = VCF.get_for_user(request.user, vcf_id)
    # I couldn't get prefetch_related_objects([vcf], "sample_set__samplestats") to work - so storing in a dict

    sample_stats_het_hom_count, sample_names, sample_zygosities = _get_vcf_sample_stats(vcf, passing_filter=False)
    sample_stats_pass_het_hom_count, _, _ = _get_vcf_sample_stats(vcf, passing_filter=True)
    sample_genotype_stats = _get_vcf_sample_genotype_stats(vcf)

    VCFSampleFormSet = inlineformset_factory(VCF, Sample, extra=0, can_delete=False,
                                             fields=["vcf_sample_name", "name", "patient", "extraction"],
                                             widgets=SampleForm.Meta.widgets)

    cohort = None
    try:
        # Some legacy data was too hard to fix and relies on being re-imported
        cohort = vcf.cohort
        _ = cohort.cohort_genotype_collection
    except (Cohort.DoesNotExist, CohortGenotypeCollection.DoesNotExist):
        messages.add_message(request, messages.ERROR, "This legacy VCF is missing data and needs to be reloaded.")
    except DataArchivedError:
        # Banner from _data_archived_banner.html shows the message; cohort stays set if available.
        pass

    has_write_permission = vcf.can_write(request.user)
    if request.method == 'POST' and not has_write_permission:
        raise PermissionDenied("You do not have write permission for this VCF")

    post = request.POST or None
    vcf_form = forms.VCFForm(post, instance=vcf)
    samples_form = VCFSampleFormSet(post, instance=vcf)
    for form in samples_form.forms:
        form.fields["vcf_sample_name"].disabled = True
        forms.limit_sample_patient_choices(form, request.user)
    # The VCF's automatic cohort carries the phenotype - it saves with the rest of the vcf-form POST
    cohort_phenotype_form = None
    if cohort:
        # Prefixed: the create patient dialog on this page has a 'phenotype' field of its own
        cohort_phenotype_form = forms.CohortPhenotypeForm(post, instance=cohort, user=request.user, prefix="cohort")

    requires_user_input = vcf.import_status == ImportStatus.REQUIRES_USER_INPUT
    reload_vcf = False
    if request.method == 'POST':
        page_forms = [vcf_form, samples_form]
        if cohort_phenotype_form:
            page_forms.append(cohort_phenotype_form)
        valid = all(f.is_valid() for f in page_forms)
        if valid:
            vcf = vcf_form.save()
            reload_vcf = requires_user_input and vcf.genome_build
            samples_form.save()
            if cohort_phenotype_form:
                cohort_phenotype_form.save()

        add_save_message(request, valid, "VCF")

    if reload_vcf:
        set_vcf_and_samples_import_status(vcf, ImportStatus.IMPORTING)
        retry_upload_pipeline(vcf.uploadedvcf.file_upload.uploadpipeline)
        vcf_form = forms.VCFForm(post, instance=vcf)  # Reload as import status has changed
        messages.add_message(request, messages.INFO, "Reloading VCF")

    for warning, _ in vcf.get_warnings():
        messages.add_message(request, messages.WARNING, warning, extra_tags='import-message')

    if not reload_vcf:
        for info in _get_vcf_infos(vcf):
            messages.add_message(request, messages.INFO, info, extra_tags='import-message')

    if not has_write_permission:
        set_form_read_only(vcf_form)
        for form in samples_form.forms:
            set_form_read_only(form)
        if cohort_phenotype_form:
            set_form_read_only(cohort_phenotype_form)
        messages.add_message(request, messages.WARNING, "You can view but not modify this data.")

    variant_zygosity_count_collections = {}
    for vzcc in VariantZygosityCountCollection.objects.all():
        vzc_vcf = VariantZygosityCountForVCF.objects.filter(vcf=vcf, collection=vzcc).first()
        variant_zygosity_count_collections[vzcc] = vzc_vcf

    try:
        can_view_upload_pipeline = vcf.uploadedvcf.file_upload.can_view(request.user)
    except UploadedVCF.DoesNotExist:
        can_view_upload_pipeline = False

    annotated_download_files = {}
    if not settings.VCF_DOWNLOAD_ADMIN_ONLY or request.user.is_superuser:
        if vcf.import_status == ImportStatus.SUCCESS and cohort:
            annotated_download_files = get_annotated_download_files_cgf("export_cohort_to_downloadable_file", cohort)

    vcf_length_stats = _get_vcf_length_stats(vcf)

    # VEP-skipped variants for the latest annotation version (VG only - see issue #1409)
    skipped_annotation_count = _get_vcf_skipped_annotation_count(vcf)
    if skipped_annotation_count:
        messages.add_message(request, messages.WARNING,
                             _skipped_annotation_message(skipped_annotation_count, "vcf-skipped-annotation"),
                             extra_tags='html import-message')

    can_archive = has_write_permission and vcf_can_be_archived(vcf)
    restore_source_exists = bool(vcf.data_restorable_from) and os.path.exists(vcf.data_restorable_from)
    restore_source_kind = "uploaded"
    if vcf.data_restorable_from and vcf.data_restorable_from.startswith(settings.PARTITION_ARCHIVE_DIR):
        restore_source_kind = "backend"

    context = vcf_cohort_page_context(request.user, cohort, has_write_permission, vcf=vcf)
    context.update({
        'sample_stats_het_hom_count': sample_stats_het_hom_count,
        'sample_stats_pass_het_hom_count': sample_stats_pass_het_hom_count,
        'sample_genotype_stats': sample_genotype_stats,
        'vcf_variant_contents': get_vcf_variant_contents([vcf]).get(vcf.pk),
        'sample_variant_contents': get_sample_variant_contents(vcf.sample_set.all()),
        'sample_names': sample_names,
        'sample_zygosities': sample_zygosities,
        'vcf_form': vcf_form,
        'samples_form': samples_form,
        'cohort_phenotype_form': cohort_phenotype_form,
        'patient_form': PatientForm(user=request.user),  # blank
        'can_view_upload_pipeline': can_view_upload_pipeline,
        'annotated_download_files': annotated_download_files,
        "variant_zygosity_count_collections": variant_zygosity_count_collections,
        "vcf_length_stats": vcf_length_stats,
        "can_archive": can_archive,
        "restore_source_exists": restore_source_exists,
        "restore_source_kind": restore_source_kind,
        "skipped_annotation_count": skipped_annotation_count,
    })
    return render(request, 'snpdb/data/view_vcf_cohort.html', context)


def archive_vcf_view(request, vcf_id):
    vcf = VCF.get_for_user(request.user, vcf_id)
    if not vcf.can_write(request.user):
        raise PermissionDenied("You do not have write permission for this VCF")
    if request.method != "POST":
        return HttpResponseRedirect(vcf.get_absolute_url())
    reason = request.POST.get("reason", "")
    force = request.POST.get("force") == "1"
    if vcf.data_archived:
        messages.add_message(request, messages.INFO, "VCF data is already archived.")
        return HttpResponseRedirect(vcf.get_absolute_url())
    if vcf.data_archive_in_progress:
        messages.add_message(request, messages.INFO, "VCF data archiving is already in progress.")
        return HttpResponseRedirect(vcf.get_absolute_url())
    try:
        # Validate synchronously so the user gets immediate feedback, then queue the
        # slow work (zygosity walk + dropping partition data) to avoid request timeout.
        check_vcf_archive_precondition(vcf, force=force)
    except ArchivePreconditionError as e:
        messages.add_message(request, messages.ERROR, str(e))
        return HttpResponseRedirect(vcf.get_absolute_url())

    # Mark in-progress (committed now) so a reload won't offer Archive again, then queue.
    mark_vcf_archive_started(vcf)
    archive_vcf_task.delay(vcf.pk, request.user.pk, reason=reason, force=force)
    if force:
        messages.add_message(request, messages.SUCCESS,
                             "VCF data archiving has been queued (non-recoverable — no source file to restore from).")
    else:
        messages.add_message(request, messages.SUCCESS, "VCF data archiving has been queued.")
    return HttpResponseRedirect(vcf.get_absolute_url())


def restore_vcf_view(request, vcf_id):
    vcf = VCF.get_for_user(request.user, vcf_id)
    if not vcf.can_write(request.user):
        raise PermissionDenied("You do not have write permission for this VCF")
    if request.method != "POST":
        return HttpResponseRedirect(vcf.get_absolute_url())
    try:
        restore_vcf(vcf, request.user)
        messages.add_message(request, messages.SUCCESS, "VCF restore started — re-importing data.")
    except ValueError as e:
        messages.add_message(request, messages.ERROR, str(e))
    return HttpResponseRedirect(vcf.get_absolute_url())


def get_patient_upload_csv_for_vcf(request, pk):
    vcf = VCF.get_for_user(request.user, pk)
    sample_qs = vcf.sample_set.all()
    filename = f"vcf_{pk}_patient_upload"
    return get_patient_upload_csv(filename, sample_qs)


@dataclass
class SampleStats:
    """ The three tables on the sample Stats tab, each possibly empty """
    variant_class_df: pd.DataFrame
    zygosity_df: pd.DataFrame
    annotated_df: pd.DataFrame


def _sample_stats(sample) -> Optional[SampleStats]:
    annotation_version = AnnotationVersion.latest(sample.genome_build)
    try:
        cohort = sample.vcf.cohort
        cgc = cohort.cohort_genotype_collection
    except (Cohort.DoesNotExist, CohortGenotypeCollection.DoesNotExist, DataArchivedError):
        return None

    # Each stats model contributes a variant class column and a zygosity column, which count different
    # things: the variant annotation model's classes are the dbSNP ones, but its per-zygosity fields
    # are high or moderate impact
    STATS = {
        CohortGenotypeStats: ("Total", "Total", set()),
        CohortGenotypeVariantAnnotationStats: ("dbSNP", "High/Mod impact", {"variant_annotation_version"}),
        CohortGenotypeGeneAnnotationStats: ("OMIM pheno", "OMIM pheno", {"gene_annotation_version"}),
        CohortGenotypeClinVarAnnotationStats: ("ClinVar LP/P", "ClinVar LP/P", {"clinvar_version"}),
    }

    VARIANT_CLASS = ["variant", "snp", "insertions", "deletions", "fusions"]
    ZYGOSITY = ["ref", "het", "hom", "unk"]
    # Counts that are neither a variant class nor a zygosity - the number of variants in a gene
    # (ie VEP gave them a transcript) and the number with a ClinVar record
    ANNOTATED = {"gene_count": "in gene", "clinvar_count": "in clinvar"}

    variant_class_data = {}
    zygosity_data = {}
    annotated_data = {}
    stale_stats = False
    for stats_klass, (variant_class_name, zygosity_name, shared_fields) in STATS.items():
        base_kwargs = {
            "cohort_genotype_collection": cgc,
            "sample": sample,
            "filter_key__isnull": True,
        }
        for sf in shared_fields:
            base_kwargs[sf] = getattr(annotation_version, sf)

        objs = {}
        try:
            objs[False] = stats_klass.objects.select_related("code_version").get(passing_filter=False,
                                                                                 **base_kwargs)
            # Rows from older stats code are still shown, and recomputed for the next view
            if objs[False].code_version.version < SAMPLE_STATS_CODE_VERSION:
                stale_stats = True
        except ObjectDoesNotExist:
            # Stats absent for the latest annotation version (eg it was bumped since import)
            stale_stats = True

        try:
            objs[True] = stats_klass.objects.get(passing_filter=True, **base_kwargs)
        except ObjectDoesNotExist:
            pass

        for passing_filter, o in objs.items():
            filter_suffix = " PASS filters" if passing_filter else ""
            obj_variant_class_data = {}
            for field in get_model_fields(o):
                for k in VARIANT_CLASS:
                    if field.startswith(k):
                        obj_variant_class_data[k] = getattr(o, field)
                        break
            if obj_variant_class_data:
                variant_class_data[variant_class_name + filter_suffix] = obj_variant_class_data

            obj_zygosity_data = {}
            for field in get_model_fields(o):
                for k in ZYGOSITY:
                    if field.startswith(k):
                        obj_zygosity_data[k] = getattr(o, field)
                        break
            if obj_zygosity_data:
                zygosity_data[zygosity_name + filter_suffix] = obj_zygosity_data

            # Each of these lives on a single stats model, so column by filter rather than by model
            annotated_column = "PASS filters" if passing_filter else "Total"
            for field in get_model_fields(o):
                if annotated_row := ANNOTATED.get(field):
                    annotated_data.setdefault(annotated_column, {})[annotated_row] = getattr(o, field)

    variant_class_df = pd.DataFrame.from_dict(variant_class_data).reindex(VARIANT_CLASS)
    if "Total" in variant_class_df.columns:
        total = variant_class_df["Total"]
        variant_class_df["Total %"] = 100 * total / total["variant"]
        if not total["fusions"]:  # Most samples have none, so keep the row for those that do
            variant_class_df = variant_class_df.drop("fusions")

    zygosity_df = pd.DataFrame.from_dict(zygosity_data).reindex(ZYGOSITY)
    if not sample.has_genotype:
        # Without a GT field every call is unknown zygosity, so one row of totals says it all
        zygosity_df = zygosity_df.sum().to_frame("all").T
    annotated_df = pd.DataFrame.from_dict(annotated_data).reindex(list(ANNOTATED.values()))

    if stale_stats:
        enqueue_cohort_stats_recompute(cohort, annotation_version)

    return SampleStats(variant_class_df, zygosity_df, annotated_df)


def _related_samples(sample: Sample, user) -> list[dict]:
    """ The other sample of each pair, with how its patient lines up with this one's """
    # Sample.__str__ names its VCF, so pull that in too or the table is an N+1
    pairs_qs = SomalierRelatePairs.get_for_sample(sample, user) \
        .select_related("sample_a__patient", "sample_a__vcf",
                        "sample_b__patient", "sample_b__vcf").order_by("-relatedness")
    related_samples = []
    for pair in pairs_qs:
        other = pair.sample_b if pair.sample_a_id == sample.pk else pair.sample_a
        different_patient = bool(sample.patient_id and other.patient_id and sample.patient_id != other.patient_id)
        related_samples.append({
            "pair": pair,
            "sample": other,
            "same_patient": bool(sample.patient_id) and sample.patient_id == other.patient_id,
            "different_patient": different_patient,
            "duplicate_warning": different_patient and pair.relatedness >= DUPLICATE_SAMPLE_RELATEDNESS,
        })
    return related_samples


def _somalier_sample_context(sample: Sample, user) -> dict:
    """ Each stage's status, so a failed or skipped one shows on the page instead of nothing at all """
    vcf_extract = SomalierVCFExtract.objects.filter(vcf=sample.vcf).first()
    if vcf_extract is None:
        return {}

    sample_extract = SomalierSampleExtract.objects.filter(sample=sample) \
        .select_related("vcf_extract", "somalierancestry").first()
    return {
        "somalier_vcf_extract": vcf_extract,
        "somalier_sample_extract": sample_extract,
        "somalier_stages": vcf_extract.get_stages(),
        "somalier_relatedness": settings.SOMALIER["relatedness"],
        "related_samples": _related_samples(sample, user),
    }


def view_sample(request, sample_id):
    sample = Sample.get_for_user(request.user, sample_id)
    has_write_permission = sample.can_write(request.user)

    form = forms.SampleForm(request.POST or None, user=request.user, instance=sample)
    if not has_write_permission:
        set_form_read_only(form)
        messages.add_message(request, messages.WARNING, "You can view but not modify this data.")

    if request.method == 'POST':
        if not has_write_permission:
            raise PermissionDenied("Can't modify public data")

        valid = form.is_valid()
        if valid:
            form.save()
        add_save_message(request, valid, "Sample")

    for info in _get_vcf_infos(sample.vcf):
        messages.add_message(request, messages.INFO, info, extra_tags='import-message')

    sample_locus_count = list(SampleLocusCount.objects.filter(sample=sample).order_by("locus_count"))
    igv_data = get_igv_data(request.user, genome_build=sample.genome_build)
    patient_form = PatientForm(user=request.user)  # blank
    somalier_context = {}
    if settings.SOMALIER.get("enabled"):
        somalier_context = _somalier_sample_context(sample, request.user)

    # Stats only exist (and a missing row is only worth a recompute) once the import has finished
    sample_stats = None
    if sample.import_status == ImportStatus.SUCCESS:
        sample_stats = _sample_stats(sample)
    sample_genotype_stats = sample.get_genotype_stats()

    # VEP-skipped variants for the latest annotation version (VG only - see issue #1409)
    skipped_annotation_count = _get_vcf_skipped_annotation_count(sample.vcf)
    if skipped_annotation_count:
        messages.add_message(request, messages.WARNING,
                             _skipped_annotation_message(skipped_annotation_count, "sample-skipped-annotation"),
                             extra_tags='html import-message')

    annotated_download_files = {}
    if not settings.VCF_DOWNLOAD_ADMIN_ONLY or request.user.is_superuser:
        if sample.import_status == ImportStatus.SUCCESS:
            annotated_download_files = get_annotated_download_files_cgf("export_sample_to_downloadable_file", sample)

    context = {
        'annotated_download_files': annotated_download_files,
        'sample': sample,
        'samples': [sample],
        'sample_locus_count': sample_locus_count,
        'form': form,
        'patient_form': patient_form,
        'has_write_permission': has_write_permission,
        'igv_data': igv_data,
        "alignment_file_list": sample.get_alignment_files(),
        "sample_stats": sample_stats,
        "sample_genotype_stats": sample_genotype_stats,
        "variant_contents": get_sample_variant_contents([sample]).get(sample.pk),
        "skipped_annotation_count": skipped_annotation_count,
        "patient_phenotypes": patient_phenotypes_for_samples(request.user, [sample]),
        **somalier_context,
    }
    return render(request, 'snpdb/data/view_sample.html', context)


def sample_files_tab(request, sample_id):
    sample = Sample.get_for_user(request.user, sample_id)
    if request.method == "POST":
        sample.check_can_write(request.user)
        sample_files_formset = forms.SampleFilesFormSet(request.POST, instance=sample)
        valid = sample_files_formset.is_valid()
        if valid:
            sample_files_formset.save()
        add_save_message(request, valid, "Sample Files")

    # We shouldn't re-use after POST - so generate fresh
    sample_files_formset = forms.SampleFilesFormSet(None, instance=sample)

    context = {
        "sample": sample,
        "sample_files_formset": sample_files_formset,
        'has_write_permission': sample.can_write(request.user),
    }
    return render(request, 'snpdb/data/sample_files_tab.html', context)


def vcf_sample_files_tab(request, vcf_id):
    """ Bulk add a BAM/CRAM to every sample in a VCF from a pattern (#647) - preview first, then save """
    vcf = VCF.get_for_user(request.user, vcf_id)
    has_write_permission = vcf.can_write(request.user)
    resolutions = None
    if request.method == "POST":
        vcf.check_can_write(request.user)
        form = forms.VCFSampleFilesPatternForm(request.POST)
        if form.is_valid():
            pattern = form.cleaned_data["pattern"]
            file_type = form.cleaned_data["file_type"]
            resolutions = resolve_sample_file_paths(vcf, pattern, file_type, request.user)
            if request.POST.get("action") == "save":
                with transaction.atomic():
                    created = create_sample_file_paths(resolutions, file_type, form.cleaned_data["label"])
                already_present = sum(r.already_exists for r in resolutions)
                skipped = [r.sample.name for r in resolutions if r.error]
                message = f"Added {len(created)}, {already_present} already present, {len(skipped)} skipped"
                if skipped:
                    message += f" ({', '.join(skipped)})"
                messages.add_message(request, messages.INFO, message)
                resolutions = resolve_sample_file_paths(vcf, pattern, file_type, request.user)  # show new rows as present
        else:
            add_save_message(request, False, "Sample Files")
    else:
        form = forms.VCFSampleFilesPatternForm()

    if resolutions is None:
        samples_and_resolutions = [(sample, None) for sample in get_vcf_samples_with_files(vcf)]
    else:
        samples_and_resolutions = [(r.sample, r) for r in resolutions]

    context = {
        "vcf": vcf,
        "form": form,
        "samples_and_resolutions": samples_and_resolutions,
        "has_resolutions": resolutions is not None,
        "has_write_permission": has_write_permission,
    }
    return render(request, 'snpdb/data/vcf_sample_files_tab.html', context)


def sample_variants_tab(request, sample_id):
    sample = Sample.get_for_user(request.user, sample_id)
    analysis = None
    error_message = None
    try:
        analysis_template = AnalysisTemplate.get_template_from_setting("ANALYSIS_TEMPLATES_AUTO_SAMPLE")
        analysis = get_sample_analysis(sample, analysis_template)
    except ValueError as e:
        error_message = str(e)

    if error_message:
        messages.add_message(request, messages.ERROR, error_message)

    context = {
        'sample': sample,
        "analysis": analysis,
        'output_node_form': AnalysisOutputNodeChoiceForm(analysis=analysis),
        "cache_version": settings.CACHE_VERSION,
    }
    return render(request, 'snpdb/data/sample_variants_tab.html', context)


def sample_variants_gene_detail(request, sample_id, gene_symbol):
    sample = Sample.get_for_user(request.user, sample_id)

    context = {'sample': sample,
               'sample_ids': [sample.pk],
               'gene_symbol': gene_symbol,
               "datatable_config": ClassificationColumns(request)}
    return render(request, 'snpdb/data/sample_variants_gene_detail.html', context)


def sample_graphs_tab(request, sample_id):
    sample = Sample.get_for_user(request.user, sample_id)
    # Gene-level events (fusions) have no coordinate, so there is nothing to bin along a chromosome
    has_positioned_variants = sample.get_variant_qs().exclude(Variant.get_gene_level_q()).exists()
    context = {'sample': sample,
               'has_positioned_variants': has_positioned_variants}
    return render(request, 'snpdb/data/sample_graphs_tab.html', context)


def sample_permissions_tab(request, sample_id):
    sample = Sample.get_for_user(request.user, sample_id)

    context = {'sample': sample,
               'class_name': full_class_name(Sample)}
    return render(request, 'snpdb/data/sample_permissions_tab.html', context)


def view_genomic_intervals(request, genomic_intervals_collection_id):
    gic = get_object_or_404(GenomicIntervalsCollection, pk=genomic_intervals_collection_id)
    if not request.user.has_perm('view_genomicintervalscollection', gic):
        raise PermissionDenied()

    form = forms.GenomicIntervalsCollectionForm(request.POST or None, instance=gic)
    if request.method == "POST":
        gic.check_can_write(request.user)
        valid = form.is_valid()
        if valid:
            gic = form.save()
        add_save_message(request, valid, "Genomic Intervals")

    if gic.genome_build is None:
        msg = "Unable to automatically set build, please select manually."
        messages.add_message(request, messages.WARNING, msg, extra_tags='import-message')

    context = {'gic': gic,
               'form': form,
               "has_write_permission": gic.can_write(request.user)}
    return render(request, 'snpdb/data/view_genomic_intervals.html', context)


def genomic_intervals_graphs_tab(request, genomic_intervals_collection_id):
    gic = get_object_or_404(GenomicIntervalsCollection, pk=genomic_intervals_collection_id)
    if not request.user.has_perm('view_genomicintervalscollection', gic):
        raise PermissionDenied()
    context = {'gic': gic}
    return render(request, 'snpdb/data/genomic_intervals_graphs_tab.html', context)


def vcfs(request):
    context = {
        "form": VCFChoiceForm(),
    }
    return render(request, 'snpdb/data/vcfs.html', context=context)


def samples(request):
    groups = request.user.groups.values_list("name", flat=True)
    groups_str = ', '.join(groups)
    num_groups = len(groups)
    if num_groups > 1:
        group_info = f"(or owned by one of your groups: {groups_str})"
    elif num_groups:
        group_info = f"(or owned by your group: {groups_str})"
    else:
        group_info = ''

    context = {
        "form": SampleChoiceForm(),
        "group_info": group_info,
    }
    return render(request, 'snpdb/data/samples.html', context=context)


def bed_files(request):
    return render(request, 'snpdb/data/bed_files.html')


def manual_variant_entry(request):
    if can_create_variants(request.user):
        form = forms.ManualVariantEntryForm(request.POST or None, request.FILES or None, user=request.user)
        if request.method == 'POST':
            valid = form.is_valid()
            if valid:
                variants_text = form.cleaned_data['variants_text']
                genome_build_pk = form.cleaned_data['genome_build']
                genome_build = GenomeBuild.objects.get(pk=genome_build_pk)
                sample_name = None
                if form.cleaned_data['create_as_sample']:
                    sample_name = form.cleaned_data['sample_name']
                try:
                    mvec = create_manual_variants(request.user, genome_build, variants_text,
                                                  sample_name=sample_name)
                except ValueError as ve:
                    messages.add_message(request, messages.ERROR, ve)
                    valid = False
                else:
                    if sample_name:
                        return redirect('watch_manual_variant_entry', pk=mvec.pk)
                form = forms.ManualVariantEntryForm(None, user=request.user)  # Reset form

            add_save_message(request, valid, "Manually entered variants")
    else:
        form = None
        messages.add_message(request, messages.INFO, "Manual variant entry has been disabled by an admin.")

    context = {"form": form}
    return render(request, 'snpdb/data/manual_variant_entry.html', context=context)


def manual_variant_entry_collection_detail(request: HttpRequest, pk: int):
    mvec = ManualVariantEntryCollection.get_for_user(request.user, pk)
    return render(request, 'snpdb/data/manual_variant_entry_collection_detail.html', context={'mvec': mvec})


def watch_manual_variant_entry(request, pk):
    mvec = ManualVariantEntryCollection.get_for_user(request.user, pk)
    # TODO: Quick redirect to variant if it's already ready

    as_sample = UploadedManualVariantEntryCollection.objects.filter(
        collection=mvec, file_upload__file_type=UploadedFileTypes.MANUAL_VARIANT_ENTRY_SAMPLE).exists()
    if as_sample and (sample := mvec.sample) and sample.import_status == ImportStatus.SUCCESS:
        return redirect('view_sample', sample_id=sample.pk)

    mvec_data = ManualVariantEntryCollectionSerializer(mvec).data
    context = {"mvec": mvec,
               "as_sample": as_sample,
               "initial_json": json.dumps(mvec_data)}
    return render(request, 'snpdb/data/watch_manual_variant_entry.html', context=context)
