import operator
from collections import Counter
from functools import cached_property, reduce
from typing import Optional

from auditlog.registry import auditlog
from cache_memoize import cache_memoize
from django.conf import settings
from django.db import models
from django.db.models import CASCADE, SET_NULL, FloatField
from django.db.models.functions import Cast
from django.db.models.lookups import (
    GreaterThan,
    GreaterThanOrEqual,
    IsNull,
    LessThan,
    LessThanOrEqual,
)
from django.db.models.query_utils import Q

from analysis.models.nodes.analysis_node import AnalysisNode
from analysis.models.nodes.cohort_mixin import (
    SampleMixin,
    get_sample_annotation_kwargs,
    get_samples_pk_q,
)
from analysis.models.nodes.gene_coverage_mixin import GeneCoverageMixin
from analysis.models.nodes.node_allele_frequency import NodeAlleleFrequencyFilter
from analysis.models.nodes.node_audit_log_mixin import NodeAuditLogMixin
from analysis.models.nodes.node_display import NodeChip, NodeIcon
from analysis.models.nodes.node_vcf_filter import NodeVCFFilter
from analysis.models.nodes.node_version import NodeVersion
from analysis.models.nodes.stats_cache import (
    get_cached_label_count_for_cohort,
)
from analysis.models.nodes.vcf_chip import get_vcf_contents, vcf_chip
from annotation.models.models import VariantTranscriptAnnotation
from genes.models import SampleGeneList
from library.constants import DAY_SECS
from library.utils import remove_duplicates_from_list
from patients.enums import NucleicAcid, SampleSourceLevel, Sex, Zygosity
from patients.models import Extraction, Patient, Specimen
from patients.sample_grouping import (
    SampleGroup,
    get_extraction_label,
    get_patient_for_source,
    get_sample_group,
    get_specimen_label,
)
from snpdb.grid_columns.grid_sample_columns import get_copy_number_annotation
from snpdb.models import Sample


class SampleNode(SampleMixin, GeneCoverageMixin, AnalysisNode):
    """ One entry point for a single VCF sample, or every sample belonging to a grouping object
        (an Extraction - the DNA arm's small variant, CNV and exon CNV calls in one node).

        Group levels resolve their samples when the node loads and OR a per-sample subquery. The
        samples resolved are kept on the NodeVersion, so a sample linked or VCF re-sent afterwards
        changes nothing until the node reloads (#2929) - the warnings name it meanwhile.

        Use restrict_to_qc_gene_list to keep track of that as sample_gene_list is cleared when a sample
        changes including in an AnalysisTemplates """
    source_level = models.CharField(max_length=1, choices=SampleSourceLevel.choices,
                                    default=SampleSourceLevel.SAMPLE)
    sample = models.ForeignKey(Sample, null=True, on_delete=SET_NULL)
    extraction = models.ForeignKey(Extraction, null=True, blank=True, on_delete=SET_NULL)
    specimen = models.ForeignKey(Specimen, null=True, blank=True, on_delete=SET_NULL)
    patient = models.ForeignKey(Patient, null=True, blank=True, on_delete=SET_NULL)
    # When setting sample, if restrict_to_qc_gene_list = True, sample_gene_list is set to active sample gene list
    sample_gene_list = models.ForeignKey(SampleGeneList, null=True, blank=True, on_delete=SET_NULL)
    has_gene_coverage = models.BooleanField(null=True)
    min_ad = models.IntegerField(default=0)
    min_dp = models.IntegerField(default=0)
    min_gq = models.IntegerField(default=0)
    max_pl = models.IntegerField(null=True, blank=True)
    zygosity_ref = models.BooleanField(default=False)
    zygosity_het = models.BooleanField(default=True)
    zygosity_hom = models.BooleanField(default=True)
    zygosity_unk = models.BooleanField(default=False)
    restrict_to_qc_gene_list = models.BooleanField(default=False)
    # Copy number calls from a VCF whose copy number field is a ratio against the normal (SM, FC) - other
    # samples pass. Node only: a per sample override would only matter for two ratio callers needing
    # different thresholds in one node
    min_copy_gain_ratio = models.FloatField(null=True, blank=True)  # A gain (ratio > 1) passes at or above this
    max_copy_loss_ratio = models.FloatField(null=True, blank=True)  # A loss (ratio < 1) passes at or below this

    THRESHOLD_FIELDS = ("min_ad", "min_dp", "min_gq", "max_pl")
    # What each threshold filters on - the CohortGenotype column, the lookup and how it reads in a
    # method summary. A VCF that doesn't carry the column has nothing to filter @see get_applied_thresholds
    THRESHOLD_SAMPLE_FIELDS = {"min_ad": ("allele_depth", "gte", "AD>="),
                               "min_dp": ("read_depth", "gte", "DP>="),
                               "min_gq": ("genotype_quality", "gte", "GQ>="),
                               "max_pl": ("phred_likelihood", "lte", "PL<=")}
    # The node's zygosity checkboxes, and the code each stands for - a sample's override stores the
    # whole set as one string of these
    ZYGOSITY_FIELD_CODES = [("zygosity_ref", Zygosity.HOM_REF),
                            ("zygosity_het", Zygosity.HET),
                            ("zygosity_hom", Zygosity.HOM_ALT),
                            ("zygosity_unk", Zygosity.UNKNOWN_ZYGOSITY)]
    # Levels that resolve to a set of samples. Specimen/Patient join here with their own resolvers
    SOURCE_LEVEL_FIELDS = {
        SampleSourceLevel.SAMPLE: "sample",
        SampleSourceLevel.EXTRACTION: "extraction",
        SampleSourceLevel.SPECIMEN: "specimen",
        SampleSourceLevel.PATIENT: "patient",
    }
    # Chip icons follow the models' own preview_icon()s, so chips, hover cards and search agree
    SOURCE_LEVEL_ICONS = {
        SampleSourceLevel.SAMPLE: NodeIcon(symbol="node-icon-sample"),
        SampleSourceLevel.EXTRACTION: NodeIcon(fa=Extraction.preview_icon()),
        SampleSourceLevel.SPECIMEN: NodeIcon(fa=Specimen.preview_icon()),
        SampleSourceLevel.PATIENT: NodeIcon(fa=Patient.preview_icon()),
    }
    # Above this many siblings in one chip group the card runs out of room, so they collapse to a count
    MAX_GROUP_CHIPS = 3
    min_inputs = 0
    max_inputs = 0

    @classmethod
    def implemented_source_levels(cls) -> list[str]:
        """ A deployment with no patient data can trim the levels it offers """
        return [level for level in cls.SOURCE_LEVEL_FIELDS if level in settings.ANALYSIS_SAMPLE_NODE_LEVELS]

    @classmethod
    def get_reading_sources_q(cls, source_ids: dict[str, set[int]], prefix: str = "") -> Q:
        """ SampleNodes on one of the objects in source_ids (patients.sample_grouping.get_source_ids_for_samples)
            at its own level - a group level node leaves sample null and resolves its samples when it loads.
            prefix is the path to the SampleNode, eg "samplenode__" from AnalysisNode """
        return reduce(operator.or_, [Q(**{f"{prefix}source_level": level, f"{prefix}{field}__in": source_ids[level]})
                                     for level, field in cls.SOURCE_LEVEL_FIELDS.items()])

    # ── What samples this node reads ──────────────────────────────────────────

    @property
    def is_group_level(self) -> bool:
        return self.source_level != SampleSourceLevel.SAMPLE

    @property
    def source_field(self) -> str:
        return self.SOURCE_LEVEL_FIELDS[self.source_level]

    def get_source_object(self):
        """ The object this node groups on (a Sample at sample level) """
        return getattr(self, self.source_field)

    def _get_source_key(self) -> str:
        source = self.get_source_object()
        return f"{self.source_level}:{source and source.pk}"

    def _get_loaded_sample_ids(self) -> Optional[list[int]]:
        """ The group's samples as this version loaded them - None before it has loaded, or once the
            editor has picked another source for it """
        if self.pk is None:
            return None
        try:
            loaded = self.node_version.load_data.get("source_samples")
        except NodeVersion.DoesNotExist:
            return None
        if loaded and loaded["source"] == self._get_source_key():
            return loaded["sample_ids"]
        return None

    @cached_property
    def _sample_group(self) -> SampleGroup:
        if self.source_level == SampleSourceLevel.SAMPLE:
            # A hand picked sample is read as chosen - an archived or other build one is a
            # configuration error rather than a group silently narrowing
            return SampleGroup(samples=[self.sample] if self.sample else [])
        return get_sample_group(self.analysis.user, self.source_level, self.get_source_object(),
                                self.analysis.genome_build, loaded_sample_ids=self._get_loaded_sample_ids())

    def get_sample_group(self) -> SampleGroup:
        """ The one place samples are resolved - query, warnings, badge and chips all come from here.

            Cached per instance: the editor alone asks four times (errors, warnings, context, form
            kwargs) and the query build asks once per sample """
        return self._sample_group

    def get_source_samples(self) -> list[Sample]:
        return self.get_sample_group().samples

    def get_patient(self) -> Optional[Patient]:
        """ Every level resolves to one - it's what the pedigree badge has always drawn """
        return get_patient_for_source(self.source_level, self.get_source_object())

    def _get_sample(self) -> Optional[Sample]:
        # Overrides SampleMixin - a group node's genotype joins are per resolved sample
        if self.is_group_level:
            return None
        return self.sample

    def _get_proband_sample_for_node(self) -> Optional[Sample]:
        """ The study's sample where that is unambiguous - it's what lets downstream AncestorSampleMixin
            nodes (Zygosity, MOI, GeneList, AlleleFrequency) auto-populate rather than give up """
        samples = self.get_source_samples()
        if len(samples) == 1:
            return samples[0]
        dna_samples = [s for s in samples
                       if s.extraction and s.extraction.nucleic_acid_source == NucleicAcid.DNA]
        if len(dna_samples) == 1:
            return dna_samples[0]
        return None

    def _get_proband_patient_for_node(self) -> Optional[Patient]:
        """ Every source level resolves to one, so a node whose callers make the sample ambiguous still
            says who it is about - it's what the pedigree badge draws """
        return self.get_patient()

    def _get_cohorts_and_sample_visibility_for_node(self):
        if not self.is_group_level:
            return super()._get_cohorts_and_sample_visibility_for_node()

        cohorts = []
        visibility = {}
        for sample in self.get_source_samples():
            cohort = sample.vcf.cohort
            if cohort not in cohorts:
                cohorts.append(cohort)
            visibility[sample] = sample.has_sample_columns
        return cohorts, visibility

    def _get_annotation_kwargs_for_node(self, **kwargs) -> dict:
        annotation_kwargs = super()._get_annotation_kwargs_for_node(**kwargs)
        if self.is_group_level:
            kwargs["override"] = False
            for sample in self.get_source_samples():
                annotation_kwargs.update(get_sample_annotation_kwargs(sample, **kwargs))
        return annotation_kwargs

    def _get_cache_key(self) -> str:
        """ CohortMixin folds in a single CGC pk so a reloaded VCF invalidates the cached query.
            A group spans collections, so every sample's CGC and cohort version has to be in there """
        cache_key = super()._get_cache_key()
        if self.is_group_level:
            parts = [cache_key]
            for sample in self.get_source_samples():
                cohort = sample.vcf.cohort
                parts.extend([str(sample.pk), str(cohort.version), str(sample.cohort_genotype_collection.pk)])
            cache_key = "_".join(parts)
        return cache_key

    # ── Filters, per sample ───────────────────────────────────────────────────

    @cached_property
    def _sample_filters(self) -> dict[int, "SampleNodeSampleFilter"]:
        """ Overrides by sample pk - the query build asks once per sample, and so does the editor.
            A node being built in an analysis template has no pk to hang rows off yet """
        if not self.pk:
            return {}
        return {sf.sample_id: sf for sf in self.samplenodesamplefilter_set.all()}

    def get_sample_filter(self, sample: Sample) -> Optional["SampleNodeSampleFilter"]:
        return self._sample_filters.get(sample.pk)

    def get_sample_thresholds(self, sample: Sample) -> dict:
        """ The node's own values, overridden where the sample's row sets one. A sample attached to
            the extraction after the node was configured gets the node defaults """
        thresholds = {f: getattr(self, f) for f in self.THRESHOLD_FIELDS}
        if override := self.get_sample_filter(sample):
            thresholds.update({f: value for f in thresholds
                               if (value := getattr(override, f)) is not None})
        return thresholds

    def get_applied_thresholds(self, sample: Sample) -> dict[str, int]:
        """ The thresholds that actually filter this sample - a column the sample's VCF doesn't carry
            is null on every row, so filtering on it would empty the node rather than leave it alone
            (a fusion caller reports supporting reads and no PL, so PL<=0 dropped every variant) """
        applied = {}
        for field, value in self.get_sample_thresholds(sample).items():
            if value is None:
                continue
            if field.startswith("min_") and value == 0:
                continue  # A minimum of 0 passes everything - it's how "no filter" is stored
            sample_field = self.THRESHOLD_SAMPLE_FIELDS[field][0]
            if getattr(sample, f"has_{sample_field}"):
                applied[field] = value
        return applied

    def get_applied_copy_ratio_thresholds(self, sample: Sample) -> dict[str, float]:
        """ Only a VCF whose copy number field is a ratio has anything to compare these to - an
            absolute count (CN) or no copy number at all passes untouched """
        if not sample.has_copy_ratio:
            return {}
        return {field: value for field in ("min_copy_gain_ratio", "max_copy_loss_ratio")
                if (value := getattr(self, field)) is not None}

    def _get_sample_copy_ratio_arg_q_dict(self, sample: Sample) -> dict[Optional[str], dict[str, Q]]:
        """ A record passes with no ratio (a small variant), or as a gain or loss past its threshold.
            Leaving one threshold blank lets every gain (or loss) through """
        thresholds = self.get_applied_copy_ratio_thresholds(sample)
        if not thresholds:
            return {}

        cgc = sample.cohort_genotype_collection
        ratio = Cast(get_copy_number_annotation(cgc, sample), FloatField())
        gain_q = Q(GreaterThan(ratio, 1))
        if (min_gain := thresholds.get("min_copy_gain_ratio")) is not None:
            gain_q &= Q(GreaterThanOrEqual(ratio, min_gain))
        loss_q = Q(LessThan(ratio, 1))
        if (max_loss := thresholds.get("max_copy_loss_ratio")) is not None:
            loss_q &= Q(LessThanOrEqual(ratio, max_loss))
        q = Q(IsNull(ratio, True)) | gain_q | loss_q
        q_hash = f"copy_ratio_{sample.pk}_{min_gain}_{max_loss}"
        return {cgc.cohortgenotype_alias: {q_hash: q}}

    def _get_copy_ratio_description(self, sample: Sample) -> str:
        thresholds = self.get_applied_copy_ratio_thresholds(sample)
        field = sample.vcf.copy_number_field
        parts = []
        if (min_gain := thresholds.get("min_copy_gain_ratio")) is not None:
            parts.append(f"gain {field}>={min_gain}")
        if (max_loss := thresholds.get("max_copy_loss_ratio")) is not None:
            parts.append(f"loss {field}<={max_loss}")
        return " ".join(parts)

    @cached_property
    def _node_pass_only(self) -> bool:
        return NodeVCFFilter.has_pass(self)

    def get_sample_pass_only(self, sample: Sample) -> bool:
        """ PASS is the one FILTER value that means the same thing in every VCF, so it is the one a
            sample can override - the rest are picked against the VCF that declared them """
        if (override := self.get_sample_filter(sample)) and override.pass_only is not None:
            return override.pass_only
        return self._node_pass_only

    def get_node_zygosity(self) -> str:
        """ The node's own selection, in the code string form a sample's override holds """
        return ''.join(code for field, code in self.ZYGOSITY_FIELD_CODES if getattr(self, field))

    # ── Query ─────────────────────────────────────────────────────────────────

    def _get_zygosities(self, sample: Optional[Sample] = None) -> list[str]:
        """ The zygosity codes kept - empty means no zygosity filter.

            A VCF without GT has no het or hom (@see _get_possible_zygosities), so ref is the one choice that
            applies to it: everything but its reference genotypes is kept, and those when ref is ticked """
        if sample and (override := self.get_sample_filter(sample)) and override.zygosity is not None:
            zygosities = list(override.zygosity)
        else:
            zygosities = list(self.get_node_zygosity())
        if sample and not sample.has_genotype:
            return [code for _, code in self.ZYGOSITY_FIELD_CODES
                    if code != Zygosity.HOM_REF or code in zygosities]
        return zygosities

    @classmethod
    def _get_possible_zygosities(cls, sample: Optional[Sample] = None) -> list[str]:
        """ What a sample's calls can be stored as. Without GT the importer writes unknown zygosity, or
            HOM_REF for a reference genotype (ALT '.') """
        if sample and not sample.has_genotype:
            return [Zygosity.HOM_REF, Zygosity.UNKNOWN_ZYGOSITY]
        return [code for _, code in cls.ZYGOSITY_FIELD_CODES]

    def _get_kept_zygosities(self, sample: Optional[Sample] = None) -> list[str]:
        """ The codes the query keeps, in checkbox order - no filter keeps them all """
        zygosities = self._get_zygosities(sample)
        return [code for _, code in self.ZYGOSITY_FIELD_CODES if not zygosities or code in zygosities]

    def _get_shown_zygosities(self, sample: Optional[Sample] = None) -> list[str]:
        """ The codes kept that the sample's calls can be - what the zygosity chip draws """
        possible = self._get_possible_zygosities(sample)
        return [code for code in self._get_kept_zygosities(sample) if code in possible]

    def _get_filtered_zygosities(self, sample: Optional[Sample] = None) -> list[str]:
        """ The codes shown, or empty when that is everything the sample's calls can be """
        shown = self._get_shown_zygosities(sample)
        return [] if len(shown) == len(self._get_possible_zygosities(sample)) else shown

    def get_zygosity_description(self, sample: Optional[Sample] = None):
        zygosities = self._get_zygosities(sample or self.sample)
        if len(zygosities) != len(Zygosity.CHOICES):  # Subset
            zyg_dict = dict(Zygosity.CHOICES)
            zyg = ','.join([zyg_dict[z] for z in zygosities])
        else:
            zyg = ''  # Any
        return zyg

    def _get_sample_allele_frequency_arg_q_dict(self, sample: Sample) -> dict[Optional[str], dict[str, Q]]:
        """ The node's ranges, unless the sample's row sets its own - a caller that reports allele
            frequency differently is what that override is for """
        if (override := self.get_sample_filter(sample)) and override.has_allele_frequency:
            alias, allele_frequency_path = sample.get_cohort_genotype_alias_and_field("allele_frequency")
            if q := override.get_allele_frequency_q(allele_frequency_path, sample.vcf.allele_frequency_percent):
                return {alias: {str(q): q}}
            return {}
        return NodeAlleleFrequencyFilter.get_sample_arg_q_dict(self, sample)

    def _get_sample_arg_q_dict(self, sample: Sample) -> dict[Optional[str], dict[str, Q]]:
        """ The genotype filters for one sample - zygosity, thresholds and allele frequency """
        arg_q_dict = {}
        # The zygosity IN is also what restricts the outer join to this sample's rows, so with nothing
        # to filter on it becomes "any zygosity" rather than being left out
        zygosity = self._get_kept_zygosities(sample)
        alias, field = sample.get_cohort_genotype_alias_and_field("zygosity")
        q = Q(**{f"{field}__in": zygosity})
        arg_q_dict[alias] = {str(q): q}

        for field, value in self.get_applied_thresholds(sample).items():
            sample_field, lookup, _ = self.THRESHOLD_SAMPLE_FIELDS[field]
            alias, ov_path = sample.get_cohort_genotype_alias_and_field(sample_field)
            q = Q(**{f"{ov_path}__{lookup}": value})
            self.merge_arg_q_dicts(arg_q_dict, {alias: {str(q): q}})

        self.merge_arg_q_dicts(arg_q_dict, self._get_sample_copy_ratio_arg_q_dict(sample))
        if sample.has_allele_frequency:
            if sample_arg_q_dict := self._get_sample_allele_frequency_arg_q_dict(sample):
                self.merge_arg_q_dicts(arg_q_dict, sample_arg_q_dict)

        self.merge_arg_q_dicts(arg_q_dict, self.get_vcf_locus_filters_arg_q_dict_for_sample(sample))
        return arg_q_dict

    def _get_qc_gene_list_arg_q_dict(self) -> dict[Optional[str], dict[str, Q]]:
        """ Sample level only - a QC gene list has no meaning over a set of samples """
        if not self.restrict_to_qc_gene_list:
            return {}
        if self.sample_gene_list:
            q_hash = f"gene_list_{self.sample_gene_list.gene_list_id}"
            vav = self.analysis.annotation_version.variant_annotation_version
            genes_qs = self.sample_gene_list.gene_list.get_genes(vav.gene_annotation_release)
            q = VariantTranscriptAnnotation.get_overlapping_genes_q(vav, genes_qs)
        else:
            q = self.q_none()  # Safety - don't show anything if missing
            q_hash = str(q)
        return {None: {q_hash: q}}

    def _get_node_arg_q_dict(self) -> dict[Optional[str], dict[str, Q]]:
        samples = self.get_source_samples()
        if not samples:
            q_none = self.q_none()
            return {None: {str(q_none): q_none}}

        if len(samples) == 1:
            # A single sample degenerates to the alias path - byte for byte the query a sample level
            # node produces today
            arg_q_dict = self._get_sample_arg_q_dict(samples[0])
            self.merge_arg_q_dicts(arg_q_dict, self._get_qc_gene_list_arg_q_dict())
            return arg_q_dict

        # A subquery doesn't fan out rows the way a join does, and UNION dedupes a variant called in
        # more than one VCF, so no distinct() is needed
        q = get_samples_pk_q(self, [(sample, self._get_sample_arg_q_dict(sample)) for sample in samples])
        return {None: {self._get_node_q_hash(): q}}

    # ── VCF FILTER - one node level selection, resolved per VCF ───────────────

    def get_vcf_locus_filters_arg_q_dict_for_sample(self, sample: Sample) -> dict[Optional[str], dict[str, Q]]:
        if not self.has_filters:
            return {}
        alias = sample.cohort_genotype_collection.cohortgenotype_alias
        return self._get_vcf_locus_filters_arg_q_dict(sample.vcf, alias,
                                                      pass_only=self.get_sample_pass_only(sample))

    def get_vcf_locus_filters_arg_q_dict(self) -> dict[Optional[str], dict[str, Q]]:
        # Group levels apply these per sample inside each subquery
        if self.is_group_level:
            return {}
        return super().get_vcf_locus_filters_arg_q_dict()

    def get_vcf_locus_filter_vcfs(self) -> list:
        if self.is_group_level:
            return self.get_sample_group().vcfs
        return super().get_vcf_locus_filter_vcfs()

    def _get_filters_cohort_genotype_collections(self) -> list:
        if self.is_group_level:
            if not self.has_filters:
                return []
            cgcs = []
            for sample in self.get_source_samples():
                cgc = sample.cohort_genotype_collection
                if cgc not in cgcs:
                    cgcs.append(cgc)
            return cgcs
        return super()._get_filters_cohort_genotype_collections()

    # ── Node display ──────────────────────────────────────────────────────────

    def _get_sample_method_summary(self, sample: Sample) -> str:
        sample_description = f"Sample {sample.name}"
        for field, value in self.get_applied_thresholds(sample).items():
            label = self.THRESHOLD_SAMPLE_FIELDS[field][2]
            sample_description += f" {label}{value}"
        if copy_ratio_description := self._get_copy_ratio_description(sample):
            sample_description += f" {copy_ratio_description}"
        if self.has_filters and self.get_sample_pass_only(sample):
            sample_description += " PASS"
        if (override := self.get_sample_filter(sample)) and override.has_allele_frequency:
            sample_description += f" AF {override.get_allele_frequency_description()}"

        if sample.has_genotype:
            if zyg := self.get_zygosity_description(sample):
                sample_description += f" ({zyg})"
        return f"{sample_description}, from VCF {sample.vcf}"

    def _get_method_summary(self):
        samples = self.get_source_samples()
        if not samples:
            return 'No sample selected'

        summaries = [self._get_sample_method_summary(sample) for sample in samples]
        if self.is_group_level:
            header = f"{self.get_source_level_display()} {self.get_source_object()} - {len(samples)} sample(s):"
            return "<br>".join([header] + summaries)
        return summaries[0]

    def get_node_name(self):
        name_parts = []
        if self.is_group_level:
            if source_object := self.get_source_object():
                name_parts.append(str(source_object))
                if not self.get_source_samples():  # Otherwise the chips show what the group holds
                    name_parts.append("(no samples)")
        elif self.sample:
            name_parts.append(self.sample.name)
            if self.sample.has_genotype:
                if zyg := self.get_zygosity_description():
                    name_parts.append(f"({zyg})")

        if name_parts:
            if filter_description := self.get_filter_description():
                name_parts.append(f"({filter_description})")

        return "\n".join(name_parts)

    @staticmethod
    def get_help_text() -> str:
        return "Variants from a VCF sample, or every sample of a patient, specimen or extraction " \
               "(so one node reads every caller's VCF)"

    def get_gene_lists(self) -> list:
        """ Used for gene coverage """
        gene_lists = []
        if self.sample_gene_list and self.restrict_to_qc_gene_list:
            gene_lists.append(self.sample_gene_list.gene_list)
        return gene_lists

    def _has_filters_that_affect_label_counts(self):
        # A sample filtered differently to the node is off the cached stats no matter what it sets
        if self._sample_filters:
            return True

        # This returns None if no filters to apply
        if NodeAlleleFrequencyFilter.get_sample_arg_q_dict(self, self.sample):
            return True

        if self.restrict_to_qc_gene_list:
            return True

        if self.get_applied_copy_ratio_thresholds(self.sample):
            return True

        # Only the thresholds the query actually applies - one the VCF has no column for isn't in
        # the query, so it can't move the count away from the cached stats
        return bool(self.get_applied_thresholds(self.sample))

    def _get_cached_label_count(self, label):
        """ Input counts can be static, so use cached CohortGenotype*Stats if we can. """
        if self.sample is None:
            return None
        if self.is_group_level:
            return None  # Spans genotype collections, so there's no single cohort's stats row to read
        if self._has_filters_that_affect_label_counts():
            return None  # Have to do counts

        filter_code = self.get_filter_code()
        if filter_code not in (0, 1):
            return None  # Custom filters defeat the cache

        kept = self._get_kept_zygosities(self.sample)
        zygosities = [code in kept for _, code in self.ZYGOSITY_FIELD_CODES]

        return get_cached_label_count_for_cohort(
            cohort=self.sample.vcf.cohort,
            sample=self.sample,
            filter_key=None,
            annotation_version=self.analysis.annotation_version,
            passing_filter=bool(filter_code),
            zygosities=zygosities,
            label=label,
        )

    @staticmethod
    def get_node_class_label():
        return "Sample"

    @classmethod
    def get_node_class_icon(cls) -> NodeIcon:
        return NodeIcon(symbol="node-icon-sample")

    def get_node_icon(self) -> NodeIcon:
        """ Pedigree notation on the badge - square/circle for sex, struck through if deceased.

            The badge has always drawn the patient, and every level resolves to one, so what the
            node actually is goes on the class strip instead """
        if self.get_source_object() is None:
            return self.get_node_class_icon()
        if not (badge := self._get_card_data()["patient_badge"]):
            return self.get_node_class_icon()
        return NodeIcon(symbol=badge)

    def get_node_strip_label(self) -> str:
        return SampleSourceLevel(self.source_level).label

    def _get_patient_badge(self) -> Optional[str]:
        """ The sprite symbol for the patient's pedigree shape, or None where there is no patient """
        patient = self.get_patient()
        if patient is None:
            return None
        sex = "female" if patient.sex == Sex.FEMALE else "male"
        deceased = "-deceased" if patient.deceased else ""
        return f"node-icon-sample-{sex}{deceased}"

    # The prefix names the shape stored, so a deploy that changes it doesn't read a day old one
    @cache_memoize(DAY_SECS, prefix="SampleNode._get_card_data.zygosities",
                   args_rewrite=lambda s: (s.pk, s.version))
    def _get_card_data(self) -> dict:
        """ Everything the canvas card draws that needs the database - the pedigree badge, the
            specimen -> extraction -> VCF tree of what the node actually reads, each VCF as (pk, name),
            and the zygosities kept: the node's, and each sample's that differs (an override, a VCF without GT).

            Memoized together because get_rendering_dict runs for every node on every analysis
            render, and walking to the patient is up to three FK hops """
        group = self.get_sample_group()
        specimens = {}
        unlinked_vcfs = []
        for sample in group.samples:
            vcf = (sample.vcf_id, str(sample.vcf))
            if extraction := sample.extraction:
                specimen = extraction.specimen
                specimen_data = specimens.setdefault(specimen.pk, {
                    "label": get_specimen_label(specimen), "title": str(specimen), "extractions": {}})
                extraction_data = specimen_data["extractions"].setdefault(extraction.pk, {
                    "label": get_extraction_label(extraction), "title": str(extraction), "vcfs": []})
                if vcf not in extraction_data["vcfs"]:  # A caller can have several samples
                    extraction_data["vcfs"].append(vcf)
            else:
                unlinked_vcfs.append(vcf)

        if self.source_level == SampleSourceLevel.SAMPLE:
            zygosities = self._get_filtered_zygosities(self.sample)
            sample_zygosities = []
        else:
            zygosities = self._get_filtered_zygosities()
            node_kept = self._get_kept_zygosities()
            sample_zygosities = []
            for sample in group.samples:
                possible = self._get_possible_zygosities(sample)
                if (shown := self._get_shown_zygosities(sample)) != [z for z in node_kept if z in possible]:
                    sample_zygosities.append((sample.name, shown))

        return {
            "patient_badge": self._get_patient_badge(),
            "sample_vcf": (self.sample.vcf_id, str(self.sample.vcf)) if self.sample else None,
            "specimens": [dict(sp, extractions=list(sp["extractions"].values())) for sp in specimens.values()],
            "unlinked_vcfs": remove_duplicates_from_list(unlinked_vcfs),
            "warnings": group.warnings,
            "zygosities": zygosities,
            "sample_zygosities": sample_zygosities,
        }

    @cached_property
    def _vcf_contents(self) -> dict[int, Counter]:
        return get_vcf_contents(self.get_source_samples())

    def _vcf_chip(self, vcfs: list[tuple[int, str]]) -> NodeChip:
        return vcf_chip(vcfs, self._vcf_contents)

    @classmethod
    def _group_chips(cls, items: list[dict], level: str, chip_func) -> tuple[NodeChip, ...]:
        """ Past MAX_GROUP_CHIPS siblings the card can't show them individually, so they become a count """
        if len(items) > cls.MAX_GROUP_CHIPS:
            return (NodeChip(text=SampleSourceLevel(level).label, icon=cls.SOURCE_LEVEL_ICONS[level].fa,
                             count=len(items), title="\n".join(i["title"] for i in items)),)
        return tuple(chip_func(item) for item in items)

    def _extraction_chip(self, extraction_data: dict) -> NodeChip:
        return NodeChip(text=extraction_data["label"], icon=self.SOURCE_LEVEL_ICONS[SampleSourceLevel.EXTRACTION].fa,
                        title=extraction_data["title"], children=(self._vcf_chip(extraction_data["vcfs"]),))

    def _specimen_chip(self, specimen_data: dict) -> NodeChip:
        children = self._group_chips(specimen_data["extractions"], SampleSourceLevel.EXTRACTION, self._extraction_chip)
        return NodeChip(text=specimen_data["label"], icon=self.SOURCE_LEVEL_ICONS[SampleSourceLevel.SPECIMEN].fa,
                        title=specimen_data["title"], children=children)

    def _get_qc_gene_list_chip(self) -> Optional[NodeChip]:
        if not self.restrict_to_qc_gene_list:
            return None
        if self.sample_gene_list is None:
            return NodeChip(text="QC gene list", icon="fa-solid fa-lock", css_class="node-chip-warning",
                            title="Restricted to Sample Gene List, but none specified!")
        return NodeChip(text="QC gene list", icon="fa-solid fa-lock",
                        title=f"Restricted to sample gene list: {self.sample_gene_list.gene_list.name}")

    def get_node_chips(self) -> list[NodeChip]:
        """ The hierarchy from the picked object down, nested the way the relations are, then the
            zygosities kept. Why a group node returns fewer rows than it used to - a VCF was archived -
            is a question only the canvas can answer, so what was left out gets an amber chip """
        chips = super().get_node_chips()
        if qc_gene_list_chip := self._get_qc_gene_list_chip():
            chips.append(qc_gene_list_chip)
        if self.get_source_object() is None:
            return chips

        data = self._get_card_data()
        specimens = data["specimens"]
        if self.source_level == SampleSourceLevel.SAMPLE:
            # A hand picked sample leaves nothing out, so there's no tree to walk
            chips.append(self._vcf_chip([data["sample_vcf"]]))
        elif self.source_level == SampleSourceLevel.EXTRACTION:
            extractions = specimens[0]["extractions"] if specimens else []
            chips.extend(self._extraction_chip(e) for e in extractions)
        elif self.source_level == SampleSourceLevel.SPECIMEN:
            chips.extend(self._specimen_chip(sp) for sp in specimens)
        elif self.source_level == SampleSourceLevel.PATIENT:
            chips.extend(self._group_chips(specimens, SampleSourceLevel.SPECIMEN, self._specimen_chip))
            if unlinked_vcfs := data["unlinked_vcfs"]:
                chips.append(self._vcf_chip(unlinked_vcfs))

        if zygosity_chip := self._zygosity_chip(data["zygosities"], data["sample_zygosities"]):
            chips.append(zygosity_chip)
        if warnings := data["warnings"]:
            chips.append(NodeChip(text="", icon="fa-solid fa-triangle-exclamation", count=len(warnings),
                                  css_class="node-chip-warning", title="\n".join(warnings)))
        return chips

    @classmethod
    def _zygosity_chip(cls, zygosities: list[str], sample_zygosities: list) -> Optional[NodeChip]:
        """ The zygosities kept, as glyphs - keeping every one isn't filtering, so it says nothing """
        if not (zygosities or sample_zygosities):
            return None
        labels = dict(Zygosity.CHOICES)
        lines = ["Zygosity " + (", ".join(labels[z] for z in zygosities) or "any")]
        lines.extend(f"{name}: " + ", ".join(labels[z] for z in kept) for name, kept in sample_zygosities)
        return NodeChip(text="", zygosities=tuple(labels[z] for z in zygosities), title="\n".join(lines))

    def _get_configuration_check_cohorts(self) -> list:
        if self.is_group_level:
            cohorts, _ = self._get_cohorts_and_sample_visibility_for_node()
            return cohorts
        return super()._get_configuration_check_cohorts()

    def _get_configuration_errors(self) -> list:
        errors = super()._get_configuration_errors()
        if self.get_source_object() is None:
            errors.append(f"No {self.get_source_level_display().lower()} selected.")
        elif self.is_group_level:
            if not self.get_source_samples():
                errors.append(f"{self.get_source_object()} has no samples in this analysis' genome build.")
        else:
            errors.extend(self._get_genome_build_errors("sample", self.sample.genome_build))
        if self.restrict_to_qc_gene_list and self.sample_gene_list is None:
            errors.append("Restricted to Sample Gene List, but none specified!")
        return errors

    def get_warnings(self) -> list[str]:
        """ A sample the group silently drops - archived VCF, wrong build - is the failure mode that
            bites here, since the user didn't hand pick the samples """
        return super().get_warnings() + self.get_sample_group().warnings

    def _get_load_data(self) -> dict:
        load_data = super()._get_load_data()
        if self.is_group_level:
            load_data["source_samples"] = {"source": self._get_source_key(),
                                           "sample_ids": [sample.pk for sample in self.get_source_samples()]}
        return load_data

    def save_clone(self):
        sample_filters = list(self.samplenodesamplefilter_set.all())

        copy = super().save_clone()
        for sample_filter in sample_filters:
            sample_filter.pk = None
            sample_filter.node = copy
            sample_filter.save()
        return copy



class SampleNodeSampleFilter(NodeAuditLogMixin, models.Model):
    """ Per sample overrides of the node's genotype filters, so an extraction can apply a different
        min_ad per caller (sapath#301). Null is inherit: the node's own value is what any sample
        without a row gets, including one a reconcile attaches after the node was configured.

        Zygosity is the whole set in one column rather than a boolean each - it is one choice, and a
        row overriding HET while silently inheriting HOM is not a thing worth being able to store """
    node = models.ForeignKey(SampleNode, on_delete=CASCADE)
    sample = models.ForeignKey(Sample, on_delete=CASCADE)
    min_ad = models.IntegerField(null=True, blank=True)
    min_dp = models.IntegerField(null=True, blank=True)
    min_gq = models.IntegerField(null=True, blank=True)
    max_pl = models.IntegerField(null=True, blank=True)
    zygosity = models.CharField(max_length=4, null=True, blank=True)  # Zygosity codes to keep
    pass_only = models.BooleanField(null=True)
    # One range, where the node holds a list of them - a caller that reports allele frequency
    # differently is what this is for, not a different group operation
    af_min = models.FloatField(null=True, blank=True)
    af_max = models.FloatField(null=True, blank=True)

    class Meta:
        unique_together = ("node", "sample")

    def _get_node(self):
        return self.node

    @property
    def has_allele_frequency(self) -> bool:
        return self.af_min is not None or self.af_max is not None

    def get_allele_frequency_q(self, allele_frequency_path: str, allele_frequency_percent: bool) -> Optional[Q]:
        """ A full 0-1 range is no filter, the same as the node's own ranges """
        af_min = self.af_min if self.af_min is not None else 0
        af_max = self.af_max if self.af_max is not None else 1
        and_filters = []
        if af_min > 0:
            min_value = af_min * 100.0 if allele_frequency_percent else af_min
            and_filters.append(Q(**{f"{allele_frequency_path}__gte": min_value}))
        if af_max < 1:
            max_value = af_max * 100.0 if allele_frequency_percent else af_max
            and_filters.append(Q(**{f"{allele_frequency_path}__lte": max_value}))
        if and_filters:
            return reduce(operator.and_, and_filters)
        return None

    def get_allele_frequency_description(self) -> str:
        af_min = self.af_min if self.af_min is not None else 0
        af_max = self.af_max if self.af_max is not None else 1
        return f"{af_min}-{af_max}"

    def __str__(self):
        thresholds = {"AD>=": self.min_ad, "DP>=": self.min_dp, "GQ>=": self.min_gq, "PL<=": self.max_pl}
        parts = [f"{label}{value}" for label, value in thresholds.items() if value is not None]
        if self.zygosity is not None:
            parts.append(f"zygosity={self.zygosity}")
        if self.pass_only is not None:
            parts.append(f"pass_only={self.pass_only}")
        if self.has_allele_frequency:
            parts.append(f"AF {self.get_allele_frequency_description()}")
        return f"{self.sample}: {' '.join(parts) or 'no overrides'}"


auditlog.register(SampleNode)
auditlog.register(SampleNodeSampleFilter)
