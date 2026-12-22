"""
The imported VCF and its samples: `VCF` (header, which FORMAT/INFO fields carried depths, genotype, copy number,
import status, archive state, the VCF that replaced it when a pipeline re-sent the file), `Sample`, the header's `VCFInfo` / `VCFFormat` / `VCFFilter`, `SampleFilePath`
(BAM/CRAM), `SamplePloidy` (a ploidy caller's sex karyotype, which `Sample.detected_sex` prefers),
per-sample stats and locus counts, and `VCFSourceSettings` (import tweaks keyed on the `source`
header). The `has_*` properties say which genotype data the file actually had, so callers can hide filters that
would mean nothing. Permission can be granted on a whole VCF or a single sample, so use `Sample.filter_for_user`,
never a VCF lookup alone; both hide VCFs in a deletion state.
"""
import logging
import operator
import re
from collections import namedtuple
from dataclasses import dataclass
from functools import cached_property, reduce
from typing import Optional, Union

from django.conf import settings
from django.contrib.auth.models import Group, User
from django.contrib.postgres.fields.array import ArrayField
from django.core.exceptions import ObjectDoesNotExist, PermissionDenied, ValidationError
from django.db import models
from django.db.models import Case, Field, Lookup, When
from django.db.models.deletion import CASCADE, SET_NULL
from django.db.models.functions import Substr
from django.db.models.query_utils import Q
from django.db.models.signals import pre_delete
from django.dispatch.dispatcher import receiver
from django.shortcuts import get_object_or_404
from django.urls.base import reverse
from guardian.shortcuts import get_objects_for_user
from model_utils import FieldTracker
from model_utils.models import TimeStampedModel

from library.django_utils import SortByPKMixin
from library.django_utils.data_archive_mixin import DataArchiveMixin
from library.django_utils.guardian_permissions_mixin import GuardianPermissionsMixin
from library.genomics.vcf_enums import VariantClass, VCFConstant
from library.guardian_utils import DjangoPermission
from library.preview_request import PreviewKeyValue, PreviewModelMixin, SvgSymbolPreviewIconMixin
from patients.enums import Sex
from patients.models.models_patient import ExtractionMatchMixin, FakeData, Patient, Specimen
from snpdb.enums import ImportStatus, SampleFileType, VariantOrigin, VCFInfoTypes
from snpdb.models.models import CodeVersionMixin, LabProject
from snpdb.models.models_genome import GenomeBuild
from snpdb.models.models_variant import AlleleSource, Variant

# One or more X then any Ys - the X0 of monosomy X is matched separately
SEX_KARYOTYPE_PATTERN = re.compile(r"(X+)(Y*)")


@Field.register_lookup
class NotEqual(Lookup):
    """ From https://docs.djangoproject.com/en/4.0/howto/custom-lookups/#a-lookup-example """
    lookup_name = 'ne'

    def as_sql(self, compiler, connection):
        lhs, lhs_params = self.process_lhs(compiler, connection)
        rhs, rhs_params = self.process_rhs(compiler, connection)
        params = lhs_params + rhs_params
        return f'{lhs} <> {rhs}', params


class Project(models.Model):
    """ A way to group VCFs together """
    name = models.TextField(primary_key=True)
    description = models.TextField(null=True, blank=True)

    def __str__(self):
        name = self.name
        if self.description:
            name += f" ({self.description})"
        return name


class VCF(GuardianPermissionsMixin, DataArchiveMixin, PreviewModelMixin):
    name = models.TextField(null=True)
    date = models.DateTimeField()
    # genome_build will be set if imported successfully
    genome_build = models.ForeignKey(GenomeBuild, null=True, blank=True, on_delete=CASCADE)
    project = models.ForeignKey(Project, null=True, blank=True, on_delete=SET_NULL)
    user = models.ForeignKey(User, on_delete=CASCADE)
    genotype_samples = models.IntegerField()
    import_status = models.CharField(max_length=1, choices=ImportStatus.choices, default=ImportStatus.CREATED)
    fake_data = models.ForeignKey(FakeData, null=True, blank=True, on_delete=CASCADE)
    header = models.TextField(null=True)
    source = models.TextField(blank=True)
    # Most callers put allele depths in AD e.g. AD=[10,12] but some can split into separate ref/alt fields
    allele_depth_field = models.TextField(null=True)
    # If AF is provided, we use it, otherwise if it is null we calculate it ourselves (post normalization w/bcftools)
    # which can sometimes cause issues with splitting multi-alts
    allele_frequency_field = models.TextField(null=True)
    ref_depth_field = models.TextField(null=True)
    alt_depth_field = models.TextField(null=True)
    read_depth_field = models.TextField(null=True)
    genotype_field = models.TextField(null=True)
    genotype_quality_field = models.TextField(null=True)
    phred_likelihood_field = models.TextField(null=True)
    sample_filters_field = models.TextField(null=True)
    # The FORMAT (or, for a single-sample VCF, INFO) key carrying the sample's copy number or copy
    # ratio - CN, SM, FC. There is no packed column for it: the grid reads it out of the stored
    # CohortGenotype JSON at query time, labelled with this name (@see VCFConstant.COPY_NUMBER_FIELDS)
    copy_number_field = models.TextField(null=True)
    # The INFO key whose value named the gene each record is about, for a VCF whose records are
    # gene-level copy number events rather than coordinates (@see snpdb.gene_level_variants). Set at
    # import from settings.VCF_GENE_LEVEL_SEGMENT_FIELDS - what claimed the file in the first place
    gene_level_segment_field = models.TextField(null=True)
    allele_frequency_percent = models.BooleanField(default=False)  # Legacy data used AF as percent
    # We don't want some VCFs to add to variant zygosity count (see VCFSourceSettings)
    variant_zygosity_count = models.BooleanField(default=True)
    # Set when an async archive (snpdb.tasks.vcf_archive_tasks) is queued/running. Cleared
    # in both terminal states: on success data_archived_date is stamped, on failure
    # data_archive_error is stamped (so a failed archive stays visible instead of the page
    # silently reverting to looking un-archived).
    data_archive_started_date = models.DateTimeField(null=True, blank=True)
    # Set if the async archive task raised; holds the error message. Cleared when a fresh
    # archive is queued (mark_vcf_archive_started) or once successfully archived.
    data_archive_error = models.TextField(null=True, blank=True)
    # A pipeline re-sent this VCF's file (#2929). This VCF stays a successful import, as the record of what
    # existing analyses and classifications read, so the replacement is a field beside the status, as
    # data_archived_date is. Set where the re-send unlinks this VCF from its sequencing run
    # (seqauto/upload_links.py:link_samples_and_vcfs_to_sequencing)
    replaced_by = models.ForeignKey('self', null=True, blank=True, on_delete=SET_NULL, related_name="replaced_vcfs")
    replaced_date = models.DateTimeField(null=True, blank=True)

    class Meta:
        verbose_name = 'VCF'
        verbose_name_plural = 'VCFs'

    @cached_property
    def copy_number_description(self) -> Optional[str]:
        """ The header's own description of copy_number_field - what the grid cell says on hover """
        if not self.copy_number_field:
            return None
        for klass in (VCFFormat, VCFInfo):
            if field := klass.objects.filter(vcf=self, identifier=self.copy_number_field).first():
                # Header descriptions are stored as the file quoted them
                return field.description.strip('"')
        return None

    @property
    def data_archive_in_progress(self) -> bool:
        """ True between queueing the archive task and it reaching a terminal state. """
        return self.data_archive_started_date is not None and not self.data_archived

    @property
    def data_archive_failed(self) -> bool:
        """ True when the last archive attempt errored and the VCF is still un-archived. """
        return bool(self.data_archive_error) and not self.data_archived

    @cached_property
    def latest_replacement(self) -> Optional['VCF']:
        """ The VCF at the end of the replaced_by chain - a file re-sent twice names the latest """
        latest = None
        vcf = self
        seen = {self.pk}
        while (vcf := vcf.replaced_by) and vcf.pk not in seen:
            seen.add(vcf.pk)
            latest = vcf
        return latest

    @staticmethod
    def get_earlier_vcfs(vcf_ids) -> dict[int, list['VCF']]:
        """ {vcf_id: every VCF it replaced, directly or through a chain of re-sends, newest first} - one
            query per re-send rather than one per VCF (#2929) """
        earlier_vcfs = {vcf_id: [] for vcf_id in vcf_ids}
        chain_end = {vcf_id: vcf_id for vcf_id in vcf_ids}  # a replaced VCF's id -> the VCF it is listed under
        while chain_end:
            # replaced_by is one FK, so a chain can only loop back to a VCF it started from
            replaced_qs = VCF.objects.filter(replaced_by__in=chain_end).exclude(pk__in=earlier_vcfs)
            next_chain_end = {}
            for replaced_vcf in replaced_qs.order_by("-pk"):
                listed_under = chain_end[replaced_vcf.replaced_by_id]
                earlier_vcfs[listed_under].append(replaced_vcf)
                next_chain_end[replaced_vcf.pk] = listed_under
            chain_end = next_chain_end
        return earlier_vcfs

    @classmethod
    def preview_icon(cls) -> str:
        return "fa-regular fa-file-lines"

    @classmethod
    def preview_if_url_visible(cls) -> bool:
        return 'data'

    @cached_property
    def has_filters(self):
        return self.vcffilter_set.exists()

    def get_filter_dict(self):
        filter_dict = dict(self.vcffilter_set.all().values_list("filter_id", "filter_code"))
        # Don't need this for CyVCF as it returns PASS as None but need for sample filters
        filter_dict["PASS"] = ""
        return filter_dict

    @staticmethod
    def filter_for_user(user, group_data=True, has_write_permission=False, include_archived=True, queryset=None):
        """ queryset: only check these VCFs - keeps the permission lookups to them rather than every VCF """
        if has_write_permission:
            perm = DjangoPermission.perm(VCF, DjangoPermission.WRITE)
        else:
            perm = DjangoPermission.perm(VCF, DjangoPermission.READ)

        if queryset is None:
            queryset = VCF.objects.all()
        if group_data:
            queryset = get_objects_for_user(user, perm, klass=queryset, accept_global_perms=True)
        else:
            queryset = queryset.filter(user=user)

        queryset = queryset.exclude(import_status__in=ImportStatus.DELETION_STATES)
        if not include_archived:
            queryset = queryset.filter(data_archived_date__isnull=True)
        return queryset

    @staticmethod
    def get_for_user(user, vcf_id, write=False):
        """ Hides VCFs being deleted, as filter_for_user does """
        vcf = get_object_or_404(VCF.objects.exclude(import_status__in=ImportStatus.DELETION_STATES), pk=vcf_id)
        vcf.check_permission(user, write)
        return vcf

    def save(self, *args, **kwargs):
        super().save(*args, **kwargs)
        try:
            if self.cohort.name != self.name:
                self.cohort.name = self.name
                self.cohort.save()
        except ObjectDoesNotExist:
            pass

    def __str__(self):
        return f"{self.name}"

    def get_absolute_url(self):
        return reverse('view_vcf', kwargs={"vcf_id": self.pk})

    def get_warnings(self) -> list:
        VCFImportWarning = namedtuple('VCFImportWarning', ['message', 'has_more_details'])
        warnings = []
        if self.import_status == ImportStatus.REQUIRES_USER_INPUT and self.genome_build is None:
            warnings.append(VCFImportWarning("Unable to detect build, please select manually and save VCF.", False))
        return warnings

    @classmethod
    def get_listing_url(cls):
        return reverse('data')

    @property
    def has_sample_columns(self) -> bool:
        """ FORMAT plus sample columns - a variant-only (sites) VCF has none. What decides whether the
            genotype importer ran and whether there is anything per sample to show in a grid """
        return self.genotype_samples > 0

    @property
    def has_genotype(self) -> bool:
        """ A GT field, so zygosity means something. A caller that reports only depths (eg TSO 500
            splice variants) has sample columns but every zygosity is unknown """
        return self.has_sample_columns and self.genotype_field is not None

    @property
    def has_depth(self) -> bool:
        """ Allele or read depths, so the AD/DP/GQ/PL thresholds mean something """
        depth_fields = (self.allele_depth_field, self.alt_depth_field, self.read_depth_field)
        return self.has_sample_columns and any(depth_fields)

    @property
    def has_allele_depth(self) -> bool:
        """ AD was declared, or built from ref+alt depths on import (@see BulkGenotypeVCFProcessor) """
        allele_depths = self.allele_depth_field or (self.ref_depth_field and self.alt_depth_field)
        return self.has_sample_columns and bool(allele_depths)

    @property
    def has_read_depth(self) -> bool:
        return self.has_sample_columns and self.read_depth_field is not None

    @property
    def has_genotype_quality(self) -> bool:
        return self.has_sample_columns and self.genotype_quality_field is not None

    @property
    def has_phred_likelihood(self) -> bool:
        return self.has_sample_columns and self.phred_likelihood_field is not None

    @property
    def has_allele_frequency(self) -> bool:
        """ AF was read from the VCF, or derived from allele depths on import. A VCF with only DP has
            depth but nothing to make a frequency from (@see BulkGenotypeVCFProcessor) """
        allele_depths = self.allele_depth_field or (self.ref_depth_field and self.alt_depth_field)
        return self.has_sample_columns and bool(self.allele_frequency_field or allele_depths)

    @property
    def has_copy_ratio(self) -> bool:
        """ The copy number field is a ratio against the normal (SM, FC) rather than an absolute count """
        return VCFConstant.COPY_NUMBER_FIELD_IS_RATIO.get(self.copy_number_field, False)

    @cached_property
    def samples_by_vcf_name(self) -> dict[str, 'Sample']:
        return {s.vcf_sample_name: s for s in self.sample_set.all()}

    def get_sample_ids(self):
        """ Often we just want this not all the objects """
        return self.sample_set.all().values_list("pk", flat=True)

    def get_variant_qs(self, qs=None):
        cgc = self.cohort.cohort_genotype_collection
        if qs is None:
            qs = Variant.objects.all()
        qs = qs.annotate(**cgc.get_annotation_kwargs())
        return qs.filter(**{f"{cgc.cohortgenotype_alias}__isnull": False})  # Inner join to CohortGenotype

    def delete_internal_data(self, recreate_partitions: bool = True):
        """ Remove internal data but keep VCF and samples for reloading in place.

            recreate_partitions=False is used by archive (snpdb/archive.py) — we want
            the partitions dropped, not replaced with empty ones.
        """

        # Remove VCF filters - some old ones had diff symbol/filter combos that cause errors trying to re-use
        self.vcffilter_set.all().delete()

        for sample in self.sample_set.all():
            sample.delete_internal_data()

        try:
            self.uploadedvcf.uploadedvcfpendingannotation.delete()
        except ObjectDoesNotExist:
            pass

        self.variantzygositycountforvcf_set.all().delete()

        partitions = []
        try:
            partitions += list(self.cohort.cohortgenotypecollection_set.all())
        except ObjectDoesNotExist:
            pass

        if recreate_partitions:
            # Delete and recreate rather than truncate as we may have had a schema change since
            logging.warning("*** Deleting then recreating partitions ***")
            for p in partitions:
                p.delete_related_objects()
                p.create_partition()
        else:
            logging.warning("*** Deleting partitions and CohortGenotypeCollection rows ***")
            for p in partitions:
                p.delete_related_objects()
                p.delete()


@receiver(pre_delete, sender=VCF)
def vcf_pre_delete_handler(sender, instance, **kwargs):  # pylint: disable=unused-argument
    vcf = instance
    # logging.info("vcf_pre_delete_handler: %s", vcf.pk)
    try:
        cohort = vcf.cohort
        # logging.info("Deleting cohort for vcf %s", vcf.pk)
        cohort.delete()
    except ObjectDoesNotExist:
        pass


class AbstractVCFField(models.Model):
    """ Base class of INFO/FORMAT read from VCF Header """
    vcf = models.ForeignKey(VCF, on_delete=CASCADE)
    identifier = models.TextField()  # ID
    number = models.TextField()  # not int so as to allow values like "." or "A"
    data_type = models.CharField(max_length=1, choices=VCFInfoTypes.choices)
    description = models.TextField()

    class Meta:
        abstract = True
        unique_together = ('vcf', 'identifier')


class VCFInfo(AbstractVCFField):
    COHORT_GENOTYPE_FIELD = "info"

class VCFFormat(AbstractVCFField):
    COHORT_GENOTYPE_FIELD = "format"


# These are VCF Filters (which are per-row - hence per-locus)
# We read them from the VCF header, and assign each filter to a character code.
# This is then stored (in alphabetical order) for each locus with filters.
class VCFFilter(models.Model):
    BASE_RECORDS_TABLE_NAME = "snpdb_vcflocusfilter"
    ASCII_MIN = 32
    ASCII_MAX = 126
    vcf = models.ForeignKey(VCF, on_delete=CASCADE)
    filter_code = models.CharField(max_length=1)  # ASCII printable characters
    filter_id = models.TextField()
    description = models.TextField(null=True)

    class Meta:
        unique_together = (('vcf', 'filter_code'), ('vcf', 'filter_id'))

    @staticmethod
    def get_code_lookup(vcf: VCF) -> dict[str, str]:
        """ Filter codes are assigned per-VCF, so this can only decode that VCF's records """
        return {vf.filter_code: vf.filter_id for vf in vcf.vcffilter_set.all()}

    @staticmethod
    def format_filter_codes(lookup: dict[str, str], filter_string: Optional[str]) -> str:
        """ Empty/null means the record passed all of the VCF's filters """
        if filter_string:
            return ','.join(lookup.get(f, f) for f in filter_string)
        return "PASS"

    @staticmethod
    def get_formatter(vcf: VCF):
        """ A grid column renderer (@see snpdb.views.datatable_view.RichColumn) - the VCF's filter
            codes expanded to their descriptions. Per VCF, so the lookup happens once not per row """
        lookup = VCFFilter.get_code_lookup(vcf)

        def filter_string_renderer(cell):
            return VCFFilter.format_filter_codes(lookup, cell.value)

        return filter_string_renderer


@dataclass
class SampleDetectedSex:
    sample: 'Sample'
    sex: Sex
    source: str  # What it was detected from - "sex karyotype XY" / "chrX genotypes"
    sex_karyotype: Optional[str] = None  # Set when it isn't XX or XY

    @property
    def somatic(self) -> bool:
        return self.sample.is_somatic


class Sample(GuardianPermissionsMixin, SortByPKMixin, SvgSymbolPreviewIconMixin, PreviewModelMixin,
             ExtractionMatchMixin, models.Model):
    """ A VCF sample storing genotype information
        Sample data is stored as packed fields in CohortGenotype (via vcf.cohort.cohortgenotypecollection) """
    vcf = models.ForeignKey(VCF, on_delete=CASCADE)
    vcf_sample_name = models.TextField()  # Original - can't be modified
    name = models.TextField()  # Initially set from vcf_sample_name
    no_dna_control = models.BooleanField(default=False)
    research_consent = models.BooleanField(null=True, blank=True)
    patient = models.ForeignKey(Patient, null=True, blank=True, on_delete=SET_NULL)
    import_status = models.CharField(max_length=1, choices=ImportStatus.choices, default=ImportStatus.CREATED)
    variants_type = models.CharField(max_length=1, choices=VariantOrigin.choices, default=VariantOrigin.UNKNOWN)
    # A link made after import can complete a group auto-launch (analysis.signals.signal_handlers.handle_sample_saved)
    group_link_tracker = FieldTracker(fields=["extraction", "patient"])

    preview_icon_symbol = "node-icon-sample"  # SampleNode wears this too - see get_node_class_icon

    @classmethod
    def preview_icon(cls) -> str:
        return "fa-solid fa-microscope"

    def get_preview_icon_symbol(self) -> str:
        """ Pedigree notation - square/circle for sex, struck through if deceased """
        patient = self.patient
        if patient is None:
            return self.preview_icon_symbol
        sex = "female" if patient.sex == Sex.FEMALE else "male"
        deceased = "-deceased" if patient.deceased else ""
        return f"node-icon-sample-{sex}{deceased}"

    @classmethod
    def preview_if_url_visible(cls) -> Optional[str]:
        return 'patients'

    @property
    def preview(self) -> 'PreviewData':
        return self.preview_with(
            identifier=self.name,
            genome_builds={self.vcf.genome_build},
            summary_extra=[PreviewKeyValue("VCF", str(self.vcf))]
        )

    @property
    def specimen(self) -> Optional[Specimen]:
        if self.extraction:
            return self.extraction.specimen
        return None

    @property
    def genome_build(self):
        return self.vcf.genome_build

    @property
    def has_sample_columns(self) -> bool:
        return self.vcf.has_sample_columns

    @property
    def has_genotype(self) -> bool:
        return self.vcf.has_genotype

    @property
    def has_depth(self) -> bool:
        return self.vcf.has_depth

    @property
    def has_allele_depth(self) -> bool:
        return self.vcf.has_allele_depth

    @property
    def has_read_depth(self) -> bool:
        return self.vcf.has_read_depth

    @property
    def has_genotype_quality(self) -> bool:
        return self.vcf.has_genotype_quality

    @property
    def has_phred_likelihood(self) -> bool:
        return self.vcf.has_phred_likelihood

    @property
    def has_allele_frequency(self) -> bool:
        return self.vcf.has_allele_frequency

    @property
    def has_copy_ratio(self) -> bool:
        return self.vcf.has_copy_ratio

    @property
    def data_archived(self) -> bool:
        return self.vcf.data_archived

    def get_genotype_stats(self) -> Optional['CohortGenotypeStats']:
        """ Per-sample CohortGenotypeStats row (passing_filter=False, no filter_key).
            None if missing (legacy data, archived, or stats not yet calculated) """
        if self.data_archived:
            return None
        try:
            cgc = self.vcf.cohort.cohort_genotype_collection
        except ObjectDoesNotExist:
            return None
        return self.cohortgenotypestats_set.filter(cohort_genotype_collection=cgc,
                                                   filter_key__isnull=True, passing_filter=False).first()

    @cached_property
    def ploidy(self) -> Optional['SamplePloidy']:
        """ A ploidy caller's result for this sample's DNA: its own, else the latest from another sample of the
            same extraction or SeqAuto sequencing sample - a DRAGEN ploidy VCF is a separate upload from the small
            variant VCF, and a pipeline that links no extractions (WGS) still registers both off the one sequencing
            sample. Not from the patient's other samples, whose specimens can differ (mosaicism, a tumour that has
            lost chrY) """
        same_dna = Q(sample=self)
        if self.extraction_id:
            same_dna |= Q(sample__extraction_id=self.extraction_id)
        same_dna |= Q(sample__samplefromsequencingsample__sequencing_sample__samplefromsequencingsample__sample=self)
        ploidy_qs = SamplePloidy.objects.select_related("sample").filter(same_dna).distinct()
        own_first = Case(When(sample=self, then=0), default=1)
        return ploidy_qs.order_by(own_first, "-sample_id").first()

    def get_detected_sex(self, genotype_stats: Optional['CohortGenotypeStats'] = None) -> tuple[Sex, str]:
        """ (sex, what it was detected from): the ploidy caller's sex karyotype (@see ploidy), else the chrX
            hom/het guess. Pass genotype_stats already fetched for a table of samples to save the lookup """
        if (ploidy := self.ploidy) and (sex := ploidy.sex) != Sex.UNKNOWN:
            return sex, ploidy.get_sex_detail(self)
        if stats := genotype_stats or self.get_genotype_stats():
            return stats.chrx_sex_guess, stats.chrx_sex_detail
        return Sex.UNKNOWN, "No sex karyotype or chrX genotype counts for this sample"

    def get_own_detected_sex(self) -> SampleDetectedSex:
        """ This sample's own ploidy result, else its own chrX hom/het guess - unlike get_detected_sex, never a
            ploidy result from another sample of the same DNA, so the two can be compared (#3064).
            select_related("sampleploidy") for a list of samples """
        try:
            ploidy = self.sampleploidy
        except ObjectDoesNotExist:
            ploidy = None
        if ploidy and ploidy.sex != Sex.UNKNOWN:
            sex_karyotype = ploidy.sex_karyotype if ploidy.is_sex_chromosome_aneuploidy else None
            return SampleDetectedSex(self, ploidy.sex, f"sex karyotype {ploidy.sex_karyotype}", sex_karyotype)
        if stats := self.get_genotype_stats():
            return SampleDetectedSex(self, stats.chrx_sex_guess, "chrX genotypes")
        return SampleDetectedSex(self, Sex.UNKNOWN, "")

    @cached_property
    def detected_sex(self) -> Sex:
        """ Sex we detect from the sample's DNA - UNKNOWN if we have too little data (@see get_detected_sex).
            Compare against patient.sex (which comes from the patient record system) """
        return self.get_detected_sex()[0]

    @property
    def patient_sex(self) -> Sex:
        return Sex(self.patient.sex) if self.patient else Sex.UNKNOWN

    @property
    def is_somatic(self):
        return self.variants_type in VariantOrigin.SOMATIC_TYPES

    @cached_property
    def enrichment_kit(self):
        try:
            return self.samplefromsequencingsample.sequencing_sample.enrichment_kit
        except ObjectDoesNotExist:
            return None

    def get_minimum_coverage_required(self) -> int:
        if self.enrichment_kit:
            if self.enrichment_kit.min_coverage is not None:
                return self.enrichment_kit.min_coverage
        return settings.SEQAUTO_MIN_COVERAGE

    def can_view(self, user_or_group: Union[User, Group]) -> bool:
        read_perm = DjangoPermission.perm(self, DjangoPermission.READ)
        return self.vcf.can_view(user_or_group) or user_or_group.has_perm(read_perm, self)

    def check_can_view(self, user_or_group: Union[User, Group]):
        if not self.can_view(user_or_group):
            msg = f"You do not have permission to access sample {self.pk} (vcf {self.vcf.pk})"
            raise PermissionDenied(msg)

    def can_write(self, user_or_group: Union[User, Group]) -> bool:
        write_perm = DjangoPermission.perm(self, DjangoPermission.WRITE)
        return self.vcf.can_write(user_or_group) or user_or_group.has_perm(write_perm, self)

    @classmethod
    def filter_writable_for_user(cls, user, pks=None):
        """ Batch can_write - permission may be on the whole VCF or just this sample """
        own = super().filter_writable_for_user(user, pks=pks)
        return cls._objects_for_pks(pks).filter(Q(vcf__in=VCF.filter_writable_for_user(user)) | Q(pk__in=own))

    def check_can_write(self, user_or_group: Union[User, Group]):
        if not self.can_write(user_or_group):
            msg = f"You do not have permission to modify sample {self.pk} (vcf {self.vcf.pk})"
            raise PermissionDenied(msg)

    @classmethod
    def allow_group_permission_delete(cls) -> bool:
        return True  # User data; deletable via the group_permissions delete view

    def delete_internal_data(self):
        """ for reloading in place """
        # Only the per-sample (sample IS NOT NULL) CohortGenotype*Stats rows belong to this Sample -
        # aggregate / filter-keyed rows are owned by the CGC and die when it's deleted
        related_objects = [
            self.samplelocuscount_set,
            self.cohortgenotypestats_set,
            self.cohortgenotypevariantannotationstats_set,
            self.cohortgenotypegeneannotationstats_set,
            self.cohortgenotypeclinvarannotationstats_set,
        ]

        for o in related_objects:
            o.all().delete()

    @cached_property
    def cohort_genotype_collection(self):
        return self.vcf.cohort.cohort_genotype_collection

    def get_genotype(self, variant: Variant) -> 'SampleGenotype':
        return self.cohort_genotype_collection.get_sample_genotype(self, variant)

    def __str__(self):
        return f"{self.name} ({self.vcf})"

    def save(self, *args, **kwargs):
        """ An extraction names its patient, so every route that links one (import, seqauto, CVO,
            reconcile) fills an empty patient here. A different patient already set is left for
            SampleForm.clean to report rather than silently replaced """
        if self.extraction_id and not self.patient_id:  # pylint: disable=access-member-before-definition
            self.patient_id = self.extraction.specimen.patient_id
        super().save(*args, **kwargs)

    def get_absolute_url(self):
        return reverse('view_sample', kwargs={"sample_id": self.pk})

    @property
    def zygosity_alias(self):
        return f"sample_{self.pk}"

    def get_annotation_kwargs(self, **kwargs) -> dict:
        """ For annotating Variant queries.

        SUBSTRING+IN beats regex for small numbers of constrained samples (single sample
        here, ~6.5x faster). The cohort path keeps regex because regex wins for wider
        cohorts — see CohortGenotypeCollection.get_zygosity_q and #1494.
        """
        cgc = self.cohort_genotype_collection
        i = cgc.get_sql_index_for_sample_id(self.pk)
        sample_zygosity = Substr(f"{cgc.cohortgenotype_alias}__samples_zygosity", i, length=1)
        return {self.zygosity_alias: sample_zygosity}

    def get_cohort_genotype_alias_and_field(self, field_name) -> tuple[str, str]:
        if not field_name.startswith("samples_"):
            field_name = f"samples_{field_name}"

        # samples_zygosity is a string not array, and should be added to w/get_annotation_kwargs
        if field_name == "samples_zygosity":
            alias = self.zygosity_alias
            field = self.zygosity_alias
        else:
            cgc = self.cohort_genotype_collection
            i = cgc.get_array_index_for_sample_id(self.pk)
            alias = cgc.cohortgenotype_alias
            field = f"{alias}__{field_name}__{i}"
        return alias, field

    def get_variant_qs(self, qs=None):
        """ Returns a Variant queryset inner joined to CohortGenotype with annotation aliases
            CohortGenotypeCollection.cohortgenotype_alias and Sample.zygosity_alias """
        if qs is None:
            qs = Variant.objects.all()
        annotation_kwargs = self.cohort_genotype_collection.get_annotation_kwargs()
        annotation_kwargs.update(self.get_annotation_kwargs())
        qs = qs.annotate(**annotation_kwargs)
        filter_kwargs = {
            f"{self.cohort_genotype_collection.cohortgenotype_alias}__isnull": False,  # Inner join to CohortGenotype
        }
        return qs.filter(**filter_kwargs)

    @classmethod
    def get_listing_url(cls):
        return reverse('data')

    @staticmethod
    def filter_for_user(user, group_data=True, has_write_permission=False, include_archived=True, queryset=None):
        """ May be given permission for whole VCF or just a sample.
            queryset: only check these samples - keeps the permission lookups to them rather than every sample """
        if queryset is None:
            queryset = Sample.objects.all()
            vcf_qs = None
        else:
            vcf_qs = VCF.objects.filter(pk__in=queryset.values("vcf"))
        vcfs = VCF.filter_for_user(user, group_data, has_write_permission=has_write_permission,
                                   include_archived=include_archived, queryset=vcf_qs)
        q_filters = [Q(vcf__in=vcfs)]
        if group_data:
            if has_write_permission:
                perm = DjangoPermission.perm(Sample, DjangoPermission.WRITE)
            else:
                perm = DjangoPermission.perm(Sample, DjangoPermission.READ)
            permitted_samples = get_objects_for_user(user, perm, klass=queryset, accept_global_perms=True)
            sample_q = Q(pk__in=permitted_samples.values_list("pk", flat=True))
            if not include_archived:
                sample_q &= Q(vcf__data_archived_date__isnull=True)
            q_filters.append(sample_q)

        ored_q_filters = reduce(operator.or_, q_filters)
        return queryset.filter(ored_q_filters).exclude(import_status__in=ImportStatus.DELETION_STATES)

    @staticmethod
    def visible_to_user(user, samples) -> list['Sample']:
        """ samples: a list or queryset. A queryset is filtered in the one query that evaluates it; a list
            keeps its instances, so whatever they have cached (VCF, gene list) isn't fetched again """
        if isinstance(samples, models.QuerySet):
            return list(Sample.filter_for_user(user, queryset=samples))
        sample_qs = Sample.objects.filter(pk__in=[s.pk for s in samples])
        visible_ids = set(Sample.filter_for_user(user, queryset=sample_qs).values_list("pk", flat=True))
        return [s for s in samples if s.pk in visible_ids]

    @staticmethod
    def get_for_user(user, sample_id):
        sample = get_object_or_404(Sample.objects.select_related("vcf"), pk=sample_id)
        sample.check_can_view(user)
        return sample

    @cached_property
    def sequencing_run(self):
        try:
            return self.samplefromsequencingsample.sequencing_run
        except Exception:
            return None

    @staticmethod
    def soft_delete_samples_with_deleted_vcfs():
        vcfs_marked_for_deletion = Q(vcf__import_status=ImportStatus.MARKED_FOR_DELETION)
        not_already_deleting = ~Q(import_status=ImportStatus.DELETING)
        sample_mask = vcfs_marked_for_deletion & not_already_deleting
        return Sample.objects.filter(sample_mask).update(import_status=ImportStatus.MARKED_FOR_DELETION)

    def get_alignment_files(self) -> list[str]:
        """ BAMs and CRAMs """
        sfp_qs = SampleFilePath.objects.filter(sample=self, file_type__in=SampleFileType.ALIGNMENT_TYPES)
        return list(sfp_qs.values_list("file_path", flat=True))

    def _get_sample_formatter_params(self) -> dict[str, str]:
        params = {
            "sample_id": self.pk,
            "sample": self.name,
            "vcf_sample_name": self.vcf_sample_name,
        }
        if patient := self.patient:
            params["patient_id"] = patient.pk
            params["patient_code"] = patient.patient_code or ""
            params["patient"] = str(patient)

        if specimen := self.specimen:
            params["specimen_id"] = specimen.pk
            params["specimen"] = str(specimen)
        return params

    @staticmethod
    def _get_sample_formatter_func(sample_label_template, fallback=True):
        """ This is for rendering sample names on analysis grids """
        def _sample_formatter_func(sample):
            if sample_label_template:
                params = sample._get_sample_formatter_params()
                for t in sample_label_template.split("||"):
                    try:
                        return t % params
                    except (ValueError, KeyError):
                        pass
            # In theory this should be valid due to form validator, but just in case
            return sample.name
        return _sample_formatter_func


class SampleFilePath(models.Model):
    """ Objects like a BAM/CRAM that can be associated with a sample """
    sample = models.ForeignKey(Sample, on_delete=CASCADE)
    file_type = models.CharField(max_length=1, null=True, blank=True, choices=SampleFileType.choices)
    label = models.TextField(null=True, blank=True)
    file_path = models.TextField()

    def __str__(self):
        if self.label:
            label = f" ({self.label}) "
        else:
            label = ''
        return f"{self.sample}: {label}{self.file_path}"


class SamplePloidy(models.Model):
    """ A ploidy caller's whole-sample result, read from its VCF's header on import (@see
        library.genomics.ploidy_vcf_header). The sex karyotype is estimated from depth, so unlike the chrX
        hom/het guess it works on any sample and can say XXY or X0 """
    sample = models.OneToOneField(Sample, on_delete=CASCADE, primary_key=True)
    sex_karyotype = models.TextField()
    # The karyotype the caller normalised depth against, so a sex chromosome's NDC is relative to its copies here
    reference_sex_karyotype = models.TextField(null=True, blank=True)
    autosome_depth_of_coverage = models.FloatField(null=True, blank=True)

    def __str__(self):
        return f"{self.sample}: {self.sex_karyotype}"

    @property
    def sex(self) -> Sex:
        """ Any Y is male (XY, XXY, XYY), X alone female (XX, XXX, X0) """
        karyotype = self.sex_karyotype.upper()
        if karyotype in ("X0", "XO"):
            return Sex.FEMALE
        if m := SEX_KARYOTYPE_PATTERN.fullmatch(karyotype):
            return Sex.MALE if m.group(2) else Sex.FEMALE
        return Sex.UNKNOWN

    @property
    def is_sex_chromosome_aneuploidy(self) -> bool:
        """ A karyotype we can read (@see sex) that isn't XX or XY - XXY, X0, XYY, XXX """
        return self.sex != Sex.UNKNOWN and self.sex_karyotype.upper() not in ("XX", "XY")

    def get_sex_detail(self, for_sample: Sample) -> str:
        detail = f"Sex karyotype {self.sex_karyotype}, estimated from depth by the ploidy caller (VCF header)"
        if self.sample_id != for_sample.pk:
            if for_sample.extraction_id and self.sample.extraction_id == for_sample.extraction_id:
                shared = "extraction"
            else:
                shared = "sequencing sample"
            detail += f" of sample {self.sample.name}, which shares this sample's {shared}"
        return detail


class VCFAlleleSource(AlleleSource):
    """ Used to link a VCF's variants to alleleles and liftover to other builds """
    vcf = models.ForeignKey(VCF, null=True, on_delete=SET_NULL)

    def get_genome_build(self):
        if self.vcf:
            genome_build = self.vcf.genome_build
        else:
            genome_build = None
        return genome_build

    def get_variant_qs(self):
        if self.vcf and not self.vcf.data_archived:
            qs = self.vcf.get_variant_qs()
        else:
            qs = Variant.objects.none()
        return qs


class SampleStatsCodeVersion(CodeVersionMixin, TimeStampedModel):
    """ Track the version and code used to calculate sample stats, in case there are bugs/changes needed """
    name = models.TextField()
    version = models.IntegerField()

    class Meta:
        unique_together = ("name", "version", "code_version")

    def __str__(self):
        return f"{self.name} v{self.version}, git: {self.code_version.git_hash}, {self.created}"


class VCFLengthStatsCollection(TimeStampedModel):
    vcf = models.OneToOneField(VCF, on_delete=CASCADE)
    code_version = models.ForeignKey(SampleStatsCodeVersion, on_delete=CASCADE)


class VCFLengthStats(TimeStampedModel):
    collection = models.ForeignKey(VCFLengthStatsCollection, on_delete=CASCADE)
    variant_class = models.CharField(max_length=2, choices=VariantClass.choices, null=True)  # Null = unknown type
    is_log = models.BooleanField(default=False)
    histogram_counts = ArrayField(models.IntegerField())
    histogram_bin_edges = ArrayField(models.FloatField())

    class Meta:
        unique_together = ("collection", "variant_class")


class SampleLocusCount(models.Model):
    """ Count of variants at a locus for a sample """
    sample = models.ForeignKey(Sample, on_delete=CASCADE)
    locus_count = models.IntegerField()
    count = models.IntegerField()

    class Meta:
        unique_together = ("sample", "locus_count")


class SampleLabProject(models.Model):
    sample = models.OneToOneField(Sample, on_delete=CASCADE)
    lab_project = models.ForeignKey(LabProject, on_delete=CASCADE)


class VCFSourceSettings(models.Model):
    """ Modifies VCF based on 'source' header field - applied in upload.vcf.vcf_import.handle_vcf_source """

    # VCF sample-field columns a source may override. configure_vcf_from_header binds these by name, which
    # is wrong for callers that reuse a standard ID for something else (e.g. SpliceGirl's DP is *reference*
    # reads, not total depth) - so a source says what its fields actually mean
    OVERRIDABLE_SAMPLE_FIELDS = frozenset({
        "allele_depth_field",
        "allele_frequency_field",
        "ref_depth_field",
        "alt_depth_field",
        "read_depth_field",
        "genotype_field",
        "genotype_quality_field",
        "phred_likelihood_field",
        "sample_filters_field",
        "copy_number_field",
    })

    source_regex = models.TextField()
    sample_variants_type = models.CharField(max_length=1, choices=VariantOrigin.choices, default=VariantOrigin.UNKNOWN)
    variant_zygosity_count = models.BooleanField(default=True)
    # The build a source's files are called against - used when nothing else resolves one, ie the header
    # has no contigs/reference to detect from and the submitter declared none (@see resolve_genome_build)
    genome_build = models.ForeignKey(GenomeBuild, null=True, blank=True, on_delete=CASCADE)
    # A key present sets that field, including to null - which is how you clear a by-name default. A JSON
    # blob rather than nullable columns because null can't tell "no override" from "clear this field"
    sample_field_overrides = models.JSONField(default=dict, blank=True)

    @staticmethod
    def get_for_source(source: str) -> list['VCFSourceSettings']:
        """ Every setting whose regex matches the VCF's source, in the order they'll be applied """
        if not source:
            return []
        return [vss for vss in VCFSourceSettings.objects.all() if re.match(vss.source_regex, source)]

    def clean(self):
        super().clean()
        if unknown_fields := set(self.sample_field_overrides or {}) - self.OVERRIDABLE_SAMPLE_FIELDS:
            unknown = ", ".join(sorted(unknown_fields))
            valid = ", ".join(sorted(self.OVERRIDABLE_SAMPLE_FIELDS))
            raise ValidationError({"sample_field_overrides": f"Unknown VCF field(s): {unknown}. Valid: {valid}"})

    def apply_sample_field_overrides(self, vcf):
        """ Applied after the by-name defaults, so overrides land on top """
        for field, value in (self.sample_field_overrides or {}).items():
            if field not in self.OVERRIDABLE_SAMPLE_FIELDS:
                raise ValueError(f"{self}: '{field}' is not an overridable VCF sample field")
            setattr(vcf, field, value)

    def __str__(self):
        return f"{self.source_regex} sample_variants_type={self.get_sample_variants_type_display()}, " \
               f"variant_zygosity_count={self.variant_zygosity_count}"

