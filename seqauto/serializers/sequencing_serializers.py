import os.path

from django.db import transaction
from django.db.models import Q
from rest_framework import serializers

from library.django_utils.change_tracking import (
    WriteOutcome,
    get_or_create_recorded,
    update_or_create_if_changed,
)
from patients.external_references import resolve_reference
from patients.models import Extraction
from patients.serializers import ExternalReferenceField
from seqauto.enums import PairedEnd
from seqauto.models import (
    Aligner,
    AlignmentFile,
    Experiment,
    Fastq,
    Flagstats,
    JointCalledVCF,
    SampleSheet,
    Sequencer,
    SequencerModel,
    SequencingRun,
    SequencingRunCurrentSampleSheet,
    SequencingSample,
    SequencingSampleData,
    SingleSampleVCF,
    UnalignedReads,
    VariantCaller,
)
from seqauto.sequencing_files.sample_sheet import current_sample_sheet_data_changed
from seqauto.serializers import EnrichmentKitSerializer, EnrichmentKitSummarySerializer
from seqauto.signals.signals_list import sequencing_run_created_signal
from snpdb.enums import SampleFileType
from snpdb.models import Manufacturer


class ManufacturerSerializer(serializers.ModelSerializer):
    class Meta:
        model = Manufacturer
        fields = ["name"]

    def to_internal_value(self, data):
        return get_or_create_recorded(Manufacturer, name=data["name"])[0]


class SequencerModelSerializer(serializers.ModelSerializer):
    manufacturer = ManufacturerSerializer()
    data_naming_convention_display = serializers.CharField(source='get_data_naming_convention_display', read_only=True)

    class Meta:
        model = SequencerModel
        extra_kwargs = {'model': {'validators': []}}  # turn off UniqueValidator
        fields = ["model", "manufacturer", "data_naming_convention", "data_naming_convention_display"]

    def create(self, validated_data):
        instance, _outcome = get_or_create_recorded(
            SequencerModel,
            model=validated_data["model"],
            defaults={
                "manufacturer": validated_data.get("manufacturer"),
                "data_naming_convention": validated_data.get("data_naming_convention"),
            }
        )
        return instance

    @staticmethod
    def get_object(validated_data):
        """ The model must already have been created (api/v1/sequencer_model) """
        model = validated_data["model"]
        try:
            return SequencerModel.objects.get(model=model)
        except SequencerModel.DoesNotExist as exc:
            raise serializers.ValidationError(
                f"SequencerModel '{model}' not found - create it at api/v1/sequencer_model first") from exc


class SequencerSerializer(serializers.ModelSerializer):
    name = serializers.CharField(validators=[])  # Disable UniqueValidator
    sequencer_model = SequencerModelSerializer()

    class Meta:
        model = Sequencer
        fields = ["name", "sequencer_model"]

    def create(self, validated_data):
        name = validated_data.get('name')
        sequencer_model_data = validated_data.get('sequencer_model')
        sequencer_model = SequencerModelSerializer.get_object(sequencer_model_data)

        instance, _outcome = get_or_create_recorded(
            Sequencer,
            name=name,
            defaults={
                "sequencer_model": sequencer_model,
            }
        )
        return instance


class ExperimentSerializer(serializers.ModelSerializer):
    # TODO: duplicated logic below in internal/create - I think we can just use SlugRelatedField
    name = serializers.CharField(validators=[])  # Remove the UniqueValidator

    class Meta:
        model = Experiment
        fields = ["name"]

    def to_internal_value(self, data):
        # When POSTing, we expect only the `name` to be passed
        name = data.get('name')
        if experiment := Experiment.objects.filter(name=name).first():
            data = self.to_representation(experiment)
        return super().to_internal_value(data)

    def create(self, validated_data):
        name = validated_data.get('name')
        instance, _outcome = get_or_create_recorded(Experiment, name=name)
        return instance


class AlignerSerializer(serializers.ModelSerializer):
    class Meta:
        model = Aligner
        fields = "__all__"

    def create(self, validated_data):
        name = validated_data.get('name')
        version = validated_data.get('version')

        instance, _outcome = get_or_create_recorded(
            Aligner,
            name=name,
            version=version
        )
        return instance


class VariantCallerSerializer(serializers.ModelSerializer):
    class Meta:
        model = VariantCaller
        fields = "__all__"

    def create(self, validated_data):
        name = validated_data.get('name')
        version = validated_data.get('version')
        run_params = validated_data.get('run_params')

        instance, _outcome = get_or_create_recorded(
            VariantCaller,
            name=name,
            version=version,
            defaults={"run_params": run_params}
        )
        return instance


class SequencingRunSerializer(serializers.ModelSerializer):
    name = serializers.CharField(validators=[])  # disable UniqueValidator
    sequencer = serializers.PrimaryKeyRelatedField(queryset=Sequencer.objects.all())
    experiment = serializers.PrimaryKeyRelatedField(queryset=Experiment.objects.all())
    enrichment_kit = EnrichmentKitSummarySerializer()
    vcf_set = serializers.SerializerMethodField(read_only=True)

    class Meta:
        model = SequencingRun
        fields = ("path", "name", "date", "sequencer", "gold_standard", "bad", "hidden", "experiment", "enrichment_kit", "has_basecalls", "has_interop", "vcf_set")

    def create(self, validated_data):
        name = validated_data.get('name')
        if ek_data := validated_data.pop('enrichment_kit', None):
            enrichment_kit = EnrichmentKitSerializer.get_from_data(ek_data)
            validated_data['enrichment_kit'] = enrichment_kit
        instance, outcome = get_or_create_recorded(
            SequencingRun,
            name=name,
            defaults=validated_data
        )
        if outcome == WriteOutcome.CREATED:
            sequencing_run_created_signal.send(sender=os.path.basename(__file__), sequencing_run=instance)
        return instance

    def get_vcf_set(self, obj) -> list[dict]:
        vcfs = []
        for vsr in obj.vcffromsequencingrun_set.all().order_by("pk"):
            vcf = vsr.vcf
            data = {
                "pk": vcf.pk,
                "name": vcf.name,
            }
            try:
                # This is set on ones sent up via API
                data["path"] = vcf.uploadedvcf.file_upload.path
            except Exception:
                pass
            vcfs.append(data)
        return vcfs


class SequencingSampleDataSerializer(serializers.ModelSerializer):
    # sequencing_run = SequencingRunSerializer()

    class Meta:
        model = SequencingSampleData
        fields = ("column", "value")


class SampleSheetLookupSerializer(serializers.Serializer):
    """ This is when we want to refer to it in related objects in a minimal way
        The samplesheet MUST have already been created """
    sequencing_run = serializers.CharField()
    hash = serializers.CharField()

    @staticmethod
    def get_object(validated_data):
        sequencing_run = validated_data['sequencing_run']
        hash = validated_data['hash']

        try:
            return SampleSheet.objects.get(
                sequencing_run__name=sequencing_run,
                hash=hash,
            )
        except SampleSheet.DoesNotExist as exc:
            raise serializers.ValidationError("SampleSheet not found.") from exc


class SequencingSampleLookupSerializer(serializers.Serializer):
    """ This is when we want to refer to it in related objects in a minimal way """
    sample_sheet = SampleSheetLookupSerializer()
    sample_name = serializers.CharField()

    @staticmethod
    def get_object(validated_data):
        sample_sheet_data = validated_data['sample_sheet']
        try:
            return SequencingSample.objects.get(
                sample_sheet__sequencing_run__name=sample_sheet_data['sequencing_run'],
                sample_sheet__hash=sample_sheet_data['hash'],
                sample_name=validated_data['sample_name'],
            )
        except SequencingSample.DoesNotExist as exc:
            raise serializers.ValidationError(f"SequencingSample not found for {validated_data}") from exc


def resolve_sequencing_sample(data):
    """ Nested serializers are passed either a lookup dict from the API, or a SequencingSample a
        parent serializer has already resolved """
    if data is None or isinstance(data, SequencingSample):
        return data
    return SequencingSampleLookupSerializer.get_object(data)


class SequencingSampleExtractionLinkSerializer(serializers.Serializer):
    """ One call per sequencing sample. All of that arm's VCFs inherit the extraction from it, since
        link_samples_and_vcfs_to_sequencing carries it down to every Sample it creates """
    sequencing_sample = SequencingSampleLookupSerializer()
    extraction = ExternalReferenceField()

    def save(self, **kwargs):
        sequencing_sample = SequencingSampleLookupSerializer.get_object(self.validated_data["sequencing_sample"])
        # Unscoped - a SequencingSample has no user, and seqauto only runs where records are global
        resolved = resolve_reference(Extraction, self.validated_data["extraction"])
        sequencing_sample.apply_extraction_match(resolved)
        return sequencing_sample



class SequencingSampleExtractionLinkItemSerializer(serializers.Serializer):
    sample_name = serializers.CharField()
    extraction = ExternalReferenceField()


class SequencingSampleExtractionLinksSerializer(serializers.Serializer):
    """ A sample sheet's links in one call, keyed on sample_name as SequencingSampleLookupSerializer is.
        The client has just created the sheet, so a sample_name not on it fails the whole batch, while
        an extraction not yet created only parks that one row """
    sample_sheet = SampleSheetLookupSerializer()
    links = SequencingSampleExtractionLinkItemSerializer(many=True, allow_empty=False)

    def validate(self, attrs):
        sample_sheet = SampleSheetLookupSerializer.get_object(attrs["sample_sheet"])
        sample_names = {link["sample_name"] for link in attrs["links"]}
        sequencing_samples_by_name = {ss.sample_name: ss for ss in
                                      sample_sheet.sequencingsample_set.filter(sample_name__in=sample_names)}
        if missing := sorted(sample_names - set(sequencing_samples_by_name)):
            raise serializers.ValidationError({"links": f"sample_name not in sample sheet: {', '.join(missing)}"})
        attrs["sample_sheet"] = sample_sheet
        attrs["sequencing_samples_by_name"] = sequencing_samples_by_name
        return attrs

    def save(self, **kwargs):
        sequencing_samples_by_name = self.validated_data["sequencing_samples_by_name"]
        sequencing_samples = []
        with transaction.atomic():
            for link in self.validated_data["links"]:
                sequencing_sample = sequencing_samples_by_name[link["sample_name"]]
                # Unscoped, as in SequencingSampleExtractionLinkSerializer
                sequencing_sample.apply_extraction_match(resolve_reference(Extraction, link["extraction"]))
                sequencing_samples.append(sequencing_sample)
        return sequencing_samples


def carry_extractions_to_new_sample_sheet(previous: SampleSheet, current: SampleSheet):
    """ A re-sent sheet builds new SequencingSample rows, and the extraction is a property of the
        library rather than of the sheet that described it """
    current_by_sample_id = {ss.sample_id: ss for ss in current.sequencingsample_set.all()}
    for old in previous.sequencingsample_set.filter(Q(extraction__isnull=False) |
                                                    Q(extraction_reference__isnull=False)):
        new = current_by_sample_id.get(old.sample_id)
        if new and not (new.extraction_id or new.extraction_reference):
            new.extraction = old.extraction
            new.extraction_reference = old.extraction_reference
            new.extraction_match_status = old.extraction_match_status
            new.extraction_match_error = old.extraction_match_error
            new.extraction_match_date = old.extraction_match_date
            new.save()


class SequencingSampleSerializer(serializers.ModelSerializer):
    """ This is when we want the whole object as a dict """
    sequencingsampledata_set = SequencingSampleDataSerializer(many=True, required=False)
    enrichment_kit = EnrichmentKitSerializer()

    class Meta:
        model = SequencingSample
        fields = ['sample_id', 'sample_name', 'sample_project', 'sample_number', 'lane', 'barcode', 'enrichment_kit', 'is_control', 'failed', 'sequencingsampledata_set']


class SampleSheetSerializer(serializers.ModelSerializer):
    sequencing_run = serializers.PrimaryKeyRelatedField(queryset=SequencingRun.objects.all())
    sequencingsample_set = SequencingSampleSerializer(many=True)

    class Meta:
        model = SampleSheet
        fields = ("path", "sequencing_run", "file_last_modified", "hash", "sequencingsample_set")

    @staticmethod
    def _create_sequencing_samples(sample_sheet, sequencing_samples_data) -> bool:
        """ Returns whether any SequencingSample or SequencingSampleData row was created or updated """
        changed = False
        for sample_data in sequencing_samples_data:
            if not sample_data.get("sample_name"):
                sample_data["sample_name"] = sample_data["sample_id"]

            ss_data = sample_data.pop('sequencingsampledata_set', [])
            if ek_data := sample_data.pop("enrichment_kit", None):
                enrichment_kit = EnrichmentKitSerializer.get_from_data(ek_data)
                sample_data["enrichment_kit"] = enrichment_kit
            sample_id = sample_data.pop("sample_id")
            sequencing_sample, outcome = update_or_create_if_changed(SequencingSample,
                                                                     sample_sheet=sample_sheet,
                                                                     sample_id=sample_id,
                                                                     defaults=sample_data)
            changed |= outcome != WriteOutcome.UNCHANGED
            for data in ss_data:
                column = data.pop("column")
                _, outcome = update_or_create_if_changed(SequencingSampleData,
                                                         sequencing_sample=sequencing_sample,
                                                         column=column,
                                                         defaults=data)
                changed |= outcome != WriteOutcome.UNCHANGED
        return changed

    def create(self, validated_data):
        sequencing_samples_data = validated_data.pop('sequencingsample_set')
        sequencing_run = validated_data["sequencing_run"]
        # Captured before set_as_current_sample_sheet moves the pointer
        previous_sheet = SampleSheet.objects.filter(
            sequencingruncurrentsamplesheet__sequencing_run=sequencing_run).first()
        sample_sheet, outcome = update_or_create_if_changed(
            SampleSheet,
            sequencing_run=sequencing_run,
            hash=validated_data["hash"],
            defaults=validated_data,
        )
        rows_changed = self._create_sequencing_samples(sample_sheet, sequencing_samples_data)
        if previous_sheet and previous_sheet != sample_sheet:
            carry_extractions_to_new_sample_sheet(previous_sheet, sample_sheet)
        # Whatever is last sent via API is the current sample sheet
        sample_sheet.set_as_current_sample_sheet(sequencing_run, outcome == WriteOutcome.CREATED)
        if rows_changed and previous_sheet == sample_sheet:
            current_sample_sheet_data_changed(sequencing_run)
        return sample_sheet

    def update(self, instance, validated_data):
        """ Rows are matched on sample_id and updated in place, so the BAMs / VCFs / QC hanging off them are kept.
            A sample_id no longer in the sheet stays as it is """
        sequencing_samples_data = validated_data.pop('sequencingsample_set')
        instance = super().update(instance, validated_data)
        rows_changed = self._create_sequencing_samples(instance, sequencing_samples_data)
        if rows_changed and SequencingRunCurrentSampleSheet.objects.filter(sample_sheet=instance).exists():
            current_sample_sheet_data_changed(instance.sequencing_run)
        return instance


class FastqSerializer(serializers.ModelSerializer):
    name = serializers.CharField(read_only=True)
    read = serializers.SerializerMethodField(read_only=True)

    class Meta:
        model = Fastq
        fields = ("path", "name", "read")

    def get_read(self, obj) -> str:
        return obj.read

    def create(self, validated_data):
        path = validated_data["path"]
        validated_data["name"] = os.path.basename(path)
        fastq, _outcome = update_or_create_if_changed(Fastq, **validated_data)
        return fastq


class UnalignedReadsSerializer(serializers.ModelSerializer):
    """ UnalignedReads is a joiner class - not represented by a file thus not SeqAutoRecord """
    sequencing_sample = SequencingSampleLookupSerializer(required=False)  # Might not be there during validation
    fastq_r1 = FastqSerializer()
    fastq_r2 = FastqSerializer(required=False)

    class Meta:
        model = UnalignedReads
        fields = "__all__"

    def create(self, validated_data):
        sequencing_sample = resolve_sequencing_sample(validated_data['sequencing_sample'])
        unaligned_reads_kwargs = {}

        fastq_serializer = FastqSerializer()
        # Always have R1
        fastq_r1_data = validated_data['fastq_r1']
        fastq_r1_data["read"] = PairedEnd.R1
        fastq_r1_data["sequencing_sample"] = sequencing_sample
        unaligned_reads_kwargs["fastq_r1"] = fastq_serializer.create(fastq_r1_data)

        if fastq_r2_data := validated_data.get("fastq_r2"):
            fastq_r2_data["read"] = PairedEnd.R2
            fastq_r2_data["sequencing_sample"] = sequencing_sample
            unaligned_reads_kwargs["fastq_r2"] = fastq_serializer.create(fastq_r2_data)
        else:
            unaligned_reads_kwargs["fastq_r2"] = None  # Be able to blank it out

        # UnalignedReads is a joiner, not a file, so it's not a SeqAutoRecord
        instance, _outcome = update_or_create_if_changed(UnalignedReads,
                                                         sequencing_sample=sequencing_sample,
                                                         defaults=unaligned_reads_kwargs)
        return instance


class FlagstatsSerializer(serializers.ModelSerializer):
    class Meta:
        model = Flagstats
        fields = ("total", "read1", "read2", "mapped", "properly_paired")


class AlignmentFilePathSerializer(serializers.ModelSerializer):
    class Meta:
        model = AlignmentFile
        fields = ("path", )


class AlignmentFileTypeField(serializers.ChoiceField):
    """ 'BAM' or 'CRAM' on the wire (any case), stored as a SampleFileType """
    FILE_TYPES = {
        "BAM": SampleFileType.BAM,
        "CRAM": SampleFileType.CRAM,
    }

    def __init__(self, **kwargs):
        super().__init__(choices=list(self.FILE_TYPES), **kwargs)

    def to_internal_value(self, data):
        return self.FILE_TYPES[super().to_internal_value(str(data).upper())]

    def to_representation(self, value):
        return SampleFileType(value).label


class AlignmentFileSerializer(serializers.ModelSerializer):
    """ A sequencing file record's 'alignment_files' entry, or its deprecated single 'bam_file'.
        file_type is inferred from a .bam / .cram extension when not sent. aligner can be left off a re-post
        of a known path, which keeps the aligner it has """
    sequencing_sample = SequencingSampleLookupSerializer(required=False)
    unaligned_reads = UnalignedReadsSerializer(required=False)
    aligner = AlignerSerializer(required=False)
    file_type = AlignmentFileTypeField(required=False)
    flagstats = FlagstatsSerializer(read_only=True, required=False)  # 1-to-1 field
    name = serializers.CharField(read_only=True)

    class Meta:
        model = AlignmentFile
        fields = ("path", "sequencing_sample", "unaligned_reads", "name", "aligner", "file_type", "flagstats")

    def create(self, validated_data):
        flagstats_data = validated_data.get('flagstats')
        path = validated_data["path"]

        sequencing_sample = resolve_sequencing_sample(validated_data.get("sequencing_sample"))
        unaligned_reads = None
        if unaligned_reads_data := validated_data.get("unaligned_reads"):
            if isinstance(unaligned_reads_data, UnalignedReads):
                unaligned_reads = unaligned_reads_data
            else:
                unaligned_reads = UnalignedReadsSerializer().create(unaligned_reads_data)
            if sequencing_sample:
                if unaligned_reads.sequencing_sample_id != sequencing_sample.pk:
                    msg = f"Alignment file '{path}' sequencing_sample '{sequencing_sample}' doesn't match " \
                          f"the one its unaligned_reads came from: '{unaligned_reads.sequencing_sample}'"
                    raise serializers.ValidationError(msg)
            else:
                sequencing_sample = unaligned_reads.sequencing_sample

        if sequencing_sample is None:
            msg = f"Alignment file '{path}' needs either 'sequencing_sample' or 'unaligned_reads' to say which sample it's from"
            raise serializers.ValidationError(msg)

        defaults = {
            "sequencing_run": sequencing_sample.sequencing_run,
            "unaligned_reads": unaligned_reads,
            "name": os.path.basename(path),
            "file_type": validated_data.get("file_type") or AlignmentFile.get_file_type_from_path(path),
        }
        if aligner_data := validated_data.get("aligner"):
            defaults["aligner"] = AlignerSerializer().create(aligner_data)
        elif not AlignmentFile.objects.filter(path=path, sequencing_sample=sequencing_sample).exists():
            raise serializers.ValidationError(f"Alignment file '{path}' is new, so needs an 'aligner'")

        # Looked up by path so a re-post with a different aligner etc updates rather than adds another file
        alignment_file, _ = update_or_create_if_changed(
            AlignmentFile,
            path=path,
            sequencing_sample=sequencing_sample,
            defaults=defaults,
        )
        alignment_file.link_to_samples()

        if flagstats_data:
            Flagstats.objects.create(alignment_file=alignment_file, **flagstats_data)

        return alignment_file

    def update(self, instance, validated_data):
        flagstats_data = validated_data.get('flagstats')
        instance = super().update(instance, validated_data)
        if flagstats_data:
            flagstats_instance = getattr(instance, 'flagstats', None)
            flagstats_serializer = FlagstatsSerializer(instance=flagstats_instance, data=flagstats_data)
            flagstats_serializer.is_valid(raise_exception=True)
            flagstats_serializer.save(alignment_file=instance)
        return instance


class SingleSampleVCFPathSerializer(serializers.ModelSerializer):
    class Meta:
        model = SingleSampleVCF
        fields = ("path", )


def validate_unique_vcf_path(klass, path, **kwargs):
    """ We need to ensure there is only 1 backend/sequencing VCF model with path
        as we need it as a unique result lookup in seqauto.upload_links.create_backend_vcf_links

        We want the API to be idempotent (can be called multiple times) so ok if the lookup is the same
        (hence exists call if passed in same class below)
    """
    for vcf_class in [SingleSampleVCF, JointCalledVCF]:
        qs = vcf_class.objects.filter(path=path)
        if klass == vcf_class:
            qs = qs.exclude(**kwargs)  # Allow for same object/lookup
        if obj := qs.first():
            if klass == vcf_class:
                diff = []
                for k, v in kwargs.items():
                    o_v = getattr(obj, k)
                    if o_v != v:
                        diff.append(f"{k} = {v}/{o_v}")
                diff_str = ", ".join(diff)
                msg = f"Cannot make record for {klass.__name__} with same path but different fields: {diff_str}"
            else:
                msg = f"Cannot make record for {klass.__name__}, when other sequencing VCF file type {vcf_class.__name__} with {path=} exists"

            raise serializers.ValidationError({
                "path": f"Existing {vcf_class.__name__}(pk={obj.pk}) with {path=} exists: {msg}",
            })


def merge_deprecated_bam_file(attrs: dict) -> dict:
    """ 'bam_file' is the single alignment file of the API before 'alignment_files', and still accepted -
        an old client's bam_file is [bam_file]. Sent together, bam_file is added to alignment_files """
    alignment_files = attrs.get("alignment_files") or []
    if bam_file := attrs.pop("bam_file", None):
        alignment_files = [bam_file, *alignment_files]
    attrs["alignment_files"] = alignment_files
    return attrs


def add_deprecated_bam_file(data: dict) -> dict:
    """ Older clients read 'bam_file', which only means something for a record with 1 alignment file """
    alignment_files = data.get("alignment_files") or []
    data["bam_file"] = alignment_files[0] if len(alignment_files) == 1 else None
    return data


class SingleSampleVCFSerializer(serializers.ModelSerializer):
    """ Keyed on (sequencing sample, variant caller): a re-post replaces the path and alignment files """
    bam_file = AlignmentFileSerializer(write_only=True, required=False)
    alignment_files = AlignmentFileSerializer(many=True, required=False)
    variant_caller = VariantCallerSerializer()

    class Meta:
        model = SingleSampleVCF
        fields = ("path", "bam_file", "alignment_files", "variant_caller")

    def validate(self, attrs):
        return merge_deprecated_bam_file(attrs)

    def to_representation(self, instance):
        return add_deprecated_bam_file(super().to_representation(instance))

    def create(self, validated_data):
        """ alignment_files are validated data, or AlignmentFiles a parent serializer has already created """
        path = validated_data["path"]
        alignment_files = [af if isinstance(af, AlignmentFile) else AlignmentFileSerializer().create(af)
                           for af in validated_data.get("alignment_files", [])]
        if not alignment_files:
            raise serializers.ValidationError({"alignment_files": f"VCF '{path}' needs at least one alignment file"})
        sequencing_samples = {af.sequencing_sample for af in alignment_files}
        if len(sequencing_samples) != 1:
            names = ", ".join(sorted(str(ss) for ss in sequencing_samples))
            raise serializers.ValidationError({"alignment_files": f"VCF '{path}' alignment files are from more "
                                                                  f"than one sequencing sample: {names}"})
        sequencing_sample = sequencing_samples.pop()
        variant_caller = VariantCallerSerializer().create(validated_data['variant_caller'])
        kwargs = {
            "sequencing_run": sequencing_sample.sequencing_run,
            "sequencing_sample": sequencing_sample,
            "variant_caller": variant_caller,
        }
        validate_unique_vcf_path(SingleSampleVCF, path, **kwargs)
        single_sample_vcf, _ = update_or_create_if_changed(
            SingleSampleVCF,
            **kwargs,
            defaults={"path": path},
        )
        single_sample_vcf.alignment_files.set(alignment_files)
        return single_sample_vcf


class SequencingFilesSerializer(serializers.Serializer):
    """ One sample's FastQs, alignment files and a VCF called from them """
    sample_name = serializers.CharField()
    unaligned_reads = UnalignedReadsSerializer(required=False)
    bam_file = AlignmentFileSerializer(required=False)
    alignment_files = AlignmentFileSerializer(many=True, required=False)
    vcf_file = SingleSampleVCFSerializer()

    def __init__(self, *args, **kwargs):
        self.sequencing_sample = kwargs.pop("sequencing_sample", None)
        super().__init__(*args, **kwargs)

    def validate(self, attrs):
        attrs = merge_deprecated_bam_file(attrs)
        if not attrs["alignment_files"]:
            raise serializers.ValidationError({"alignment_files": "Needs at least one alignment file"})
        return attrs

    def create(self, validated_data):
        unaligned_reads_data = validated_data.pop('unaligned_reads', None)
        alignment_files_data = validated_data.pop('alignment_files')
        vcf_file_data = validated_data.pop('vcf_file')

        if self.sequencing_sample is None:
            raise ValueError("SequencingSample is required for create()")

        unaligned_reads = None
        if unaligned_reads_data:
            unaligned_reads_data["sequencing_sample"] = self.sequencing_sample
            unaligned_reads = UnalignedReadsSerializer().create(unaligned_reads_data)

        alignment_files = []
        for alignment_file_data in alignment_files_data:
            # An explicit sequencing_sample on the alignment file is kept, so it can be checked against the FastQs
            alignment_file_data.setdefault('sequencing_sample', self.sequencing_sample)
            if unaligned_reads:
                alignment_file_data['unaligned_reads'] = unaligned_reads
            alignment_files.append(AlignmentFileSerializer().create(alignment_file_data))

        vcf_file_data['alignment_files'] = alignment_files
        vcf_file = SingleSampleVCFSerializer().create(vcf_file_data)

        return {
            'sample_name': validated_data['sample_name'],
            'unaligned_reads': unaligned_reads,
            'alignment_files': alignment_files,
            'vcf_file': vcf_file
        }


class SequencingFilesBulkCreateSerializer(serializers.Serializer):
    sample_sheet = SampleSheetLookupSerializer()
    records = SequencingFilesSerializer(many=True)

    def create(self, validated_data):
        sample_sheet = SampleSheetLookupSerializer.get_object(validated_data.pop('sample_sheet'))
        records_data = validated_data['records']

        ss_by_name = sample_sheet.get_sequencing_samples_by_name()
        sequencing_files = []
        for record in records_data:
            ss_name = record["sample_name"]
            sequencing_sample = ss_by_name[ss_name]
            sf = SequencingFilesSerializer(sequencing_sample=sequencing_sample).create(record)
            sequencing_files.append(sf)

        return {
            "sample_sheet": sample_sheet,
            "records": sequencing_files
        }


class JointCalledVCFSerializer(serializers.ModelSerializer):
    sample_sheet = SampleSheetLookupSerializer()
    variant_caller = VariantCallerSerializer()
    # Set for joint calls drawing samples from more than one sequencing run, eg a family trio
    sequencing_samples = SequencingSampleLookupSerializer(many=True, required=False)

    class Meta:
        model = JointCalledVCF
        fields = ("path", "sample_sheet", "variant_caller", "sequencing_samples")

    def create(self, validated_data):
        sequencing_sample_lookups = validated_data.pop("sequencing_samples", None)
        sample_sheet = SampleSheetLookupSerializer.get_object(validated_data.pop('sample_sheet'))
        variant_caller = VariantCallerSerializer().create(validated_data.pop('variant_caller'))
        path = validated_data["path"]
        kwargs = {
            "sequencing_run": sample_sheet.sequencing_run,
            "sample_sheet": sample_sheet,
            "variant_caller": variant_caller,
        }
        validate_unique_vcf_path(JointCalledVCF, path, **kwargs)
        joint_called_vcf, _ = update_or_create_if_changed(
            JointCalledVCF,
            path=path,
            defaults={**kwargs},
        )
        if sequencing_sample_lookups is not None:
            sequencing_samples = [SequencingSampleLookupSerializer.get_object(d)
                                  for d in sequencing_sample_lookups]
            joint_called_vcf.sequencing_samples.set(sequencing_samples)
        return joint_called_vcf
