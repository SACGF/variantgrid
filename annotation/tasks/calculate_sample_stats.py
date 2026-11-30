import logging
import time
from collections import defaultdict
from functools import cache
from typing import NamedTuple, Optional

import celery
import numpy as np
from django.conf import settings
from django.db import connection, transaction
from django.db.models import BooleanField, ExpressionWrapper, F, Q, Value

from annotation.annotation_version_querysets import get_variant_queryset_for_annotation_version
from annotation.enums import ClinVarOncogenicity, Pathogenicity, PathogenicityImpact
from annotation.enums.annotation_enums import VEPSkippedReason
from annotation.models import (
    AnnotationVersion,
    CohortGenotypeClinVarAnnotationStats,
    CohortGenotypeGeneAnnotationStats,
    CohortGenotypeVariantAnnotationStats,
)
from annotation.models.models_annotation_run import VCFAnnotationStats
from eventlog.models import create_event
from library.django_utils.database_utils import pg_settings
from library.enums.log_level import LogLevel
from library.genomics.vcf_enums import (
    WHOLE_CHROMOSOME_ALTS,
    GeneLevelSymbolicAlt,
    VariantClass,
    VCFSymbolicAllele,
)
from library.log_utils import get_traceback
from snpdb.enums import ImportStatus, SequenceRole, SomaticClinicalSignificance
from snpdb.models import (
    VCF,
    Cohort,
    CohortGenotypeCollection,
    CohortGenotypeStats,
    SampleStatsCodeVersion,
    Sequence,
    Variant,
    VCFLengthStats,
    VCFLengthStatsCollection,
    Zygosity,
)
from snpdb.models.models import CodeVersion
from snpdb.models.models_genome import CHRX_PSEUDOAUTOSOMAL_REGIONS

# Bump when a change alters what the stats count - readers treat rows from older versions as stale
# and enqueue a recompute (@see snpdb/views/views_data.py:_sample_stats)
SAMPLE_STATS_CODE_VERSION = 9


@celery.shared_task
def calculate_vcf_stats(vcf_id, annotation_version_id, force=False):
    vcf: VCF = VCF.objects.get(pk=vcf_id)
    try:
        annotation_version = AnnotationVersion.objects.get(pk=annotation_version_id)
        msg = f"Build for annotation: {annotation_version.genome_build} and VCF: {vcf.genome_build} match"
        assert annotation_version.genome_build == vcf.genome_build, msg
        vcf_stats_counts = calculate_cohort_stats(vcf.cohort, annotation_version, with_vcf_stats=True, force=force)
        _compute_vcf_specific_stats(vcf, annotation_version, vcf_stats_counts)
    except:
        tb = get_traceback()
        create_event(None, 'calculate_vcf_stats', details=tb, severity=LogLevel.ERROR)
        raise


def get_sample_stats_code_version() -> SampleStatsCodeVersion:
    """
        Version | Notes on sample stats code changes
        0 - Set for historical versions created before code_version added
        1 - Existing code when code_version added
        2 - Added VCFLengthStats
        3 - Optimisations
        4 - fusions_count, and gene-level variants left out of VCFLengthStats
        5 - Per-sample totals and chrX hom only count the sample's own variant calls (#2087)
        6 - ClinVar pathogenic counts ClinVar's somatic tier and oncogenicity as well (#2662)
        7 - chrX hom/het (the sex guess) leaves out structural variants
        8 - structural_count, gene_copy_number_count and gene_splice_count (#2759)
        9 - chrX hom/het leaves out the pseudoautosomal regions (#2745)
    """
    code_version, _ = SampleStatsCodeVersion.objects.get_or_create(name="SampleStats",
                                                                   version=SAMPLE_STATS_CODE_VERSION,
                                                                   code_version=CodeVersion.current())
    return code_version


def _filter_keys_q(filter_keys: list[Optional[str]]) -> Q:
    q = Q(filter_key__in=[k for k in filter_keys if k is not None])
    if None in filter_keys:
        q |= Q(filter_key__isnull=True)
    return q


def cohort_stats_are_fresh(cgc, annotation_version, code_version: SampleStatsCodeVersion,
                           filter_keys: list[Optional[str]], sample_ids: list[int]) -> bool:
    """ True when this CGC already has an aggregate row for every filter key and a per-sample row for every
        sample_id, in each of the four families at code_version's stats version and the annotation versions,
        i.e. a recompute would reproduce what is already stored. Rows written by another deploy (git hash) of
        the same SAMPLE_STATS_CODE_VERSION count as fresh (#2372). Checking every key and sample, not any row, is what
        recomputes a bucket whose key changed (trio affected flags), a sub cohort's buckets on its parent's
        CGC, and a parent left with only its sub cohort's per-sample rows by an earlier recompute (#2311) """
    version_kwargs = {
        CohortGenotypeStats: {},
        CohortGenotypeVariantAnnotationStats: {"variant_annotation_version": annotation_version.variant_annotation_version},
        CohortGenotypeGeneAnnotationStats: {"gene_annotation_version": annotation_version.gene_annotation_version},
        CohortGenotypeClinVarAnnotationStats: {"clinvar_version": annotation_version.clinvar_version},
    }
    key_q = _filter_keys_q(filter_keys)
    for model, kwargs in version_kwargs.items():
        qs = model.objects.filter(cohort_genotype_collection=cgc, code_version__name=code_version.name,
                                  code_version__version=code_version.version, **kwargs)
        stored_keys = set(qs.filter(key_q, sample__isnull=True).values_list("filter_key", flat=True).distinct())
        if stored_keys != set(filter_keys):
            return False
        if sample_ids:
            stored_sample_ids = set(qs.filter(sample__in=sample_ids, filter_key__isnull=True)
                                    .values_list("sample", flat=True).distinct())
            if stored_sample_ids != set(sample_ids):
                return False
    return True


class VCFStatsCounts(NamedTuple):
    vep_skipped_count: int
    variant_class_lengths: dict[Optional[VariantClass], dict[int, int]]  # variant class → length → variant count


def _compute_vcf_specific_stats(vcf: VCF, annotation_version: AnnotationVersion,
                                vcf_stats_counts: Optional[VCFStatsCounts] = None):
    """ VCF-keyed stats — VEP-skipped count and variant-class length histograms. The counts come from
        the cohort stats pass when it ran (@see _count_cohort_stats), else from a pass of their own.
        Per-sample / cohort-aggregate stats are written by calculate_cohort_stats. """
    start = time.time()
    if vcf_stats_counts is None:
        vcf_stats_counts = _count_vcf_stats(vcf, annotation_version)
    vep_skipped_count, variant_class_lengths = vcf_stats_counts

    if vep_skipped_count:
        stats, created = VCFAnnotationStats.objects.get_or_create(
            vcf=vcf, variant_annotation_version=annotation_version.variant_annotation_version,
            defaults={"vep_skipped_count": vep_skipped_count})
        if not created and vep_skipped_count > stats.vep_skipped_count:
            stats.vep_skipped_count = vep_skipped_count
            stats.save()

    if variant_class_lengths:
        code_version = get_sample_stats_code_version()
        collection, created = VCFLengthStatsCollection.objects.update_or_create(
            vcf=vcf, defaults={"code_version": code_version})
        if not created:
            collection.vcflengthstats_set.all().delete()

        vcf_length_stats = []
        for variant_class, length_counts in variant_class_lengths.items():
            lengths = np.array(list(length_counts.keys()))
            counts = np.array(list(length_counts.values()))
            is_log = False
            abs_lengths = np.abs(lengths)
            max_min_ratio = abs_lengths.max() / (abs_lengths.min() + 1)
            logging.info(f"Variant class {variant_class} has {abs_lengths.max()=} / {abs_lengths.min()=} = {max_min_ratio=}")
            if max_min_ratio > 1000:  # Spans 3 orders of magnitude
                is_log = True
                lengths = np.log10(lengths)

            # Bin edges come from the min and max alone, so binning each distinct length once, weighted by
            # its count, is the histogram of every variant
            histogram_counts, histogram_bin_edges = np.histogram(lengths, bins=50, weights=counts)
            vcf_length_stats.append(VCFLengthStats(
                collection=collection, variant_class=variant_class, is_log=is_log,
                histogram_counts=histogram_counts.astype(int).tolist(),
                histogram_bin_edges=histogram_bin_edges.tolist()))
        if vcf_length_stats:
            VCFLengthStats.objects.bulk_create(vcf_length_stats)

    end = time.time()
    logging.info("VCF-specific stats for %s took %.2f seconds", vcf, end - start)


@celery.shared_task
def calculate_cohort_stats_task(cohort_id, annotation_version_id):
    cohort = Cohort.objects.get(pk=cohort_id)
    annotation_version = AnnotationVersion.objects.get(pk=annotation_version_id)
    calculate_cohort_stats(cohort, annotation_version)


# Field indexes for the per-bucket counter arrays. Keep in lock-step with
# _COUNTER_FIELDS below — index N in the array is the field named at position N.
_COUNTER_FIELDS = (
    "variant_count",
    "snp_count",
    "insertions_count",
    "deletions_count",
    "fusions_count",
    "structural_count",
    "gene_copy_number_count",
    "gene_splice_count",
    "whole_chromosome_count",
    "ref_count",
    "het_count",
    "hom_count",
    "unk_count",
    "x_hom_count",
    "x_het_count",
    "x_unk_count",
    "variant_dbsnp_count",
    "snp_dbsnp_count",
    "insertions_dbsnp_count",
    "deletions_dbsnp_count",
    "ref_high_or_moderate_count",
    "het_high_or_moderate_count",
    "hom_high_or_moderate_count",
    "unk_high_or_moderate_count",
    "gene_count",
    "ref_omim_phenotype_count",
    "het_omim_phenotype_count",
    "hom_omim_phenotype_count",
    "unk_omim_phenotype_count",
    "clinvar_count",
    "ref_clinvar_pathogenic_count",
    "het_clinvar_pathogenic_count",
    "hom_clinvar_pathogenic_count",
    "unk_clinvar_pathogenic_count",
)
_FIELD_INDEX = {name: i for i, name in enumerate(_COUNTER_FIELDS)}
_NUM_FIELDS = len(_COUNTER_FIELDS)


def new_counter():
    return [0] * _NUM_FIELDS


def calculate_cohort_stats(cohort: Cohort, annotation_version: AnnotationVersion,
                           with_vcf_stats: bool = False, force: bool = False) -> Optional[VCFStatsCounts]:
    """ Count the cohort's rows once (@see _count_cohort_stats) and populate the four
        CohortGenotype*Stats classes for:
          - per-sample rows (sample IS NOT NULL, filter_key NULL) — every cohort member
          - aggregate row (sample IS NULL, filter_key NULL, or the sub cohort's key)
        All rows are FK'd to cohort.cohort_genotype_collection (the current CGC).
        Idempotent: any existing rows for this CGC + the four annotation versions
        are deleted and rewritten.

        A sub cohort reads its parent's CGC, and a sample's per-sample row is the same whichever
        cohort it's read through, so per-sample rows only come from the base cohort - a sub cohort
        brings its parent up to date first, then writes only its own aggregate rows, under keys
        scoped to its samples (@see Cohort.get_stats_filter_key, #2311).

        Serialized per CGC: the CohortGenotypeCollection row is locked with
        select_for_update() inside a transaction so two concurrent recomputes for
        the same CGC can't race the delete/bulk_create (issue #1576). A task that
        acquires the lock after another has just finished early-exits via
        cohort_stats_are_fresh instead of redoing the work. Unrelated cohorts
        lock different rows and still run concurrently.

        with_vcf_stats also counts the VCF stats on the base cohort's pass and returns them - None when
        that pass was skipped as fresh.

        force recounts stats that look fresh, for a change the stats version can't see: what counts as a call
        depends on the VCF's genotype_field (@see _count_per_sample). """
    code_version = get_sample_stats_code_version()
    vcf_stats_counts = None
    with transaction.atomic():
        cgc = CohortGenotypeCollection.objects.select_for_update().get(
            pk=cohort.cohort_genotype_collection.pk)
        stats_cohorts = [cohort.get_base_cohort()]
        if cohort.is_sub_cohort:
            stats_cohorts.append(cohort)
        for stats_cohort in stats_cohorts:
            filter_key = stats_cohort.get_stats_filter_key()
            # Per-sample rows only come from the base cohort
            sample_ids = [] if stats_cohort.is_sub_cohort else list(stats_cohort.get_samples().values_list("pk", flat=True))
            if not force and cohort_stats_are_fresh(cgc, annotation_version, code_version, [filter_key], sample_ids):
                logging.info("Cohort stats already fresh for %s on %s; skipping recompute", stats_cohort, cgc)
                continue
            counts = _compute_and_persist_cohort_stats(stats_cohort, cgc, annotation_version, code_version, filter_key,
                                                       with_vcf_stats=with_vcf_stats and not stats_cohort.is_sub_cohort)
            if counts is not None:
                vcf_stats_counts = counts
    return vcf_stats_counts


def _compute_and_persist_cohort_stats(cohort: Cohort, cgc: CohortGenotypeCollection,
                                      annotation_version: AnnotationVersion,
                                      code_version: SampleStatsCodeVersion, filter_key: Optional[str],
                                      with_vcf_stats: bool = False) -> Optional[VCFStatsCounts]:
    """ Count the four CohortGenotype*Stats families for the cohort and persist
        them via persist_cohort_stats. Must run inside the per-CGC locked
        transaction opened by calculate_cohort_stats, using the locked cgc. """
    has_filters = cohort_has_filters(cohort)
    sample_counters, aggregate_counters, vcf_stats_counts = _count_cohort_stats(cohort, cgc, annotation_version,
                                                                                has_filters, with_vcf_stats)
    samples = [] if cohort.is_sub_cohort else [cs.sample for cs in cohort.get_cohort_samples()]
    persist_cohort_stats(cgc, annotation_version, code_version, has_filters,
                         sample_counters, aggregate_counters, [filter_key], samples,
                         replace_all=not cohort.is_sub_cohort)
    return vcf_stats_counts


class VariantFlags(NamedTuple):
    """ What the counters need to know about a cohort row, besides its zygosities. Rows sharing a
        samples_zygosity string and these flags are counted once in SQL and folded in together """
    symbolic_alt: Optional[str]
    ref_alt_length_sign: int  # sign(len(ref) - len(alt))
    is_snp: bool
    dbsnp: bool
    high_or_moderate: bool
    has_transcript: bool
    omim: bool
    clinvar: bool
    clinvar_pathogenic: bool
    is_x: bool
    is_pseudoautosomal: bool
    is_structural: bool
    passing_filter: bool


# SQL for each boolean VariantFlags field over the columns of get_cohort_rows_queryset, written to match
# Python truthiness: an empty dbsnp/transcript/OMIM string or a highest_pathogenicity of 0 is False
_BOOLEAN_FLAGS_SQL = {
    "is_snp": "length(v.ref_seq) = 1 AND length(v.alt_seq) = 1",
    "dbsnp": "coalesce(v.dbsnp_rs_id, '') <> ''",
    "high_or_moderate": "coalesce(v.impact IN (%s, %s), false)",
    "has_transcript": "coalesce(v.transcript_id, '') <> ''",
    "omim": "coalesce(v.omim_terms, '') <> ''",
    "clinvar": "coalesce(v.clinvar_highest_pathogenicity, 0) <> 0",
    # Any of ClinVar's 3 axes, as the ClinVar count badge's node (@see ClinVarNode.COUNT_LABEL_FIELDS)
    "clinvar_pathogenic": "coalesce(v.clinvar_highest_pathogenicity, 0) >= %s "
                          "OR coalesce(v.clinvar_somatic_tier IN (%s, %s, %s), false) "
                          "OR coalesce(v.clinvar_highest_oncogenicity, 0) >= %s",
    "is_x": "v.contig = %s",
    "is_pseudoautosomal": "v.pseudoautosomal",
    # Symbolic, or a sequence-resolved allele as long as the ones we'd store symbolically
    "is_structural": "v.alt_seq LIKE '<%%>' OR abs(length(v.ref_seq) - length(v.alt_seq)) >= %s",
    "passing_filter": "coalesce(v.cohort_filters, '') = ''",
}
BOOLEAN_FLAGS_PARAMS = [PathogenicityImpact.HIGH, PathogenicityImpact.MODERATE,
                        Pathogenicity.LIKELY_PATHOGENIC, *SomaticClinicalSignificance.TIER_1_AND_2_VALUES,
                        ClinVarOncogenicity.LIKELY_ONCOGENIC, "X", settings.VARIANT_SYMBOLIC_ALT_SIZE]
assert tuple(_BOOLEAN_FLAGS_SQL) == VariantFlags._fields[2:]

# Grouping on one integer is much cheaper than on each flag. Bit i is boolean flag i, the bits above
# them are ref_alt_length_sign + 1
_LENGTH_SIGN_SHIFT = len(_BOOLEAN_FLAGS_SQL)
FLAG_BITS_SQL = " | ".join([f"CASE WHEN {sql} THEN {1 << i} ELSE 0 END" for i, sql in enumerate(_BOOLEAN_FLAGS_SQL.values())]
                            + [f"((sign(length(v.ref_seq) - length(v.alt_seq))::integer + 1) << {_LENGTH_SIGN_SHIFT})"])
SYMBOLIC_ALT_SQL = "CASE WHEN v.alt_seq LIKE '<%%>' THEN v.alt_seq END"


@cache
def decode_flags(symbolic_alt: Optional[str], flag_bits: int) -> VariantFlags:
    booleans = [bool(flag_bits & (1 << i)) for i in range(_LENGTH_SIGN_SHIFT)]
    return VariantFlags(symbolic_alt, (flag_bits >> _LENGTH_SIGN_SHIFT) - 1, *booleans)


# Fields a zygosity counts into: total, high/moderate impact, OMIM, ClinVar pathogenic, chrX.
# chrX hom/het is the sex guess (@see CohortGenotypeStats.chrx_sex_guess). A hom ref call says nothing
# about hemizygosity, and in a joint-called VCF it's another sample's variant, so it has no chrX field.
# Structural variants are left out of it (SV callers genotype chrX as diploid whatever the sex), as are
# the pseudoautosomal regions, where males are diploid
_ZYGOSITY_FIELDS = {
    Zygosity.HOM_ALT: ("hom_count", "hom_high_or_moderate_count", "hom_omim_phenotype_count",
                       "hom_clinvar_pathogenic_count", "x_hom_count"),
    Zygosity.HET: ("het_count", "het_high_or_moderate_count", "het_omim_phenotype_count",
                   "het_clinvar_pathogenic_count", "x_het_count"),
    Zygosity.HOM_REF: ("ref_count", "ref_high_or_moderate_count", "ref_omim_phenotype_count",
                       "ref_clinvar_pathogenic_count", None),
    Zygosity.UNKNOWN_ZYGOSITY: ("unk_count", "unk_high_or_moderate_count", "unk_omim_phenotype_count",
                                "unk_clinvar_pathogenic_count", "x_unk_count"),
}
_ZYGOSITY_FIELD_INDEXES = {
    zygosity: tuple(None if f is None else _FIELD_INDEX[f] for f in fields)
    for zygosity, fields in _ZYGOSITY_FIELDS.items()
}

# The aggregate classifies a row by the first of these in its zygosity string, else unknown
_AGGREGATE_ZYGOSITY_PRIORITY = (Zygosity.HOM_ALT, Zygosity.HET, Zygosity.HOM_REF)

_SYMBOLIC_INSERTIONS = {VCFSymbolicAllele.DUP, VCFSymbolicAllele.DUP_CHROM, VCFSymbolicAllele.INS}
_SYMBOLIC_DELETIONS = {VCFSymbolicAllele.DEL, VCFSymbolicAllele.DEL_CHROM}
_FUSION_KINDS = {GeneLevelSymbolicAlt.FUSION, GeneLevelSymbolicAlt.FUSION_UNORDERED}


def _variant_class_field(flags: VariantFlags) -> str:
    if flags.is_snp:
        return "snp_count"
    if alt := flags.symbolic_alt:
        if alt in _SYMBOLIC_INSERTIONS:
            return "insertions_count"
        if alt in _SYMBOLIC_DELETIONS:
            return "deletions_count"
        if (gene_level := GeneLevelSymbolicAlt.parse(alt)) and gene_level[0] in _FUSION_KINDS:
            return "fusions_count"
        return "snp_count"  # fallback
    if flags.ref_alt_length_sign > 0:
        return "deletions_count"
    return "insertions_count"


_GENE_LEVEL_KIND_FIELDS = {
    GeneLevelSymbolicAlt.GAIN: "gene_copy_number_count",
    GeneLevelSymbolicAlt.LOSS: "gene_copy_number_count",
    GeneLevelSymbolicAlt.SPLICE: "gene_splice_count",
}


def _symbolic_kind_field(flags: VariantFlags) -> Optional[str]:
    """ The count a symbolic alt adds to on top of its class count - fusions already have one of their own """
    if not (alt := flags.symbolic_alt):
        return None
    if gene_level := GeneLevelSymbolicAlt.parse(alt):
        return _GENE_LEVEL_KIND_FIELDS.get(gene_level[0])
    if alt in WHOLE_CHROMOSOME_ALTS:
        return "whole_chromosome_count"
    return "structural_count"


def _dbsnp_class_field(flags: VariantFlags) -> Optional[str]:
    if flags.is_snp:
        return "snp_dbsnp_count"
    if flags.ref_alt_length_sign > 0:
        return "deletions_dbsnp_count"
    if flags.ref_alt_length_sign < 0:
        return "insertions_dbsnp_count"
    return None


@cache
def _flag_field_indexes(flags: VariantFlags) -> tuple[list[int], list[int]]:
    """ (fields a row with a call adds to, impact/OMIM/ClinVar slots of _ZYGOSITY_FIELDS it adds to) """
    totals = [_FIELD_INDEX["variant_count"], _FIELD_INDEX[_variant_class_field(flags)]]
    if symbolic_kind_field := _symbolic_kind_field(flags):
        totals.append(_FIELD_INDEX[symbolic_kind_field])
    if flags.dbsnp:
        totals.append(_FIELD_INDEX["variant_dbsnp_count"])
        if dbsnp_class_field := _dbsnp_class_field(flags):
            totals.append(_FIELD_INDEX[dbsnp_class_field])
    if flags.has_transcript:
        totals.append(_FIELD_INDEX["gene_count"])
    if flags.clinvar:
        totals.append(_FIELD_INDEX["clinvar_count"])
    zygosity_slots = [0]
    if flags.high_or_moderate:
        zygosity_slots.append(1)
    if flags.omim:
        zygosity_slots.append(2)
    if flags.clinvar_pathogenic:
        zygosity_slots.append(3)
    return totals, zygosity_slots


def add_count(counter: list[int], flags: VariantFlags, zygosity: str, n: int,
               has_call: bool = True, count_chrx: bool = True):
    """ Add n rows with these flags, classified under zygosity, to a counter array. Rows without a
        call still count in the per-zygosity tallies - SampleNode reads them as cached counts for its
        zygosity checkboxes (@see stats_cache.get_cached_label_count_for_cohort) """
    totals, zygosity_slots = _flag_field_indexes(flags)
    if has_call:
        for i in totals:
            counter[i] += n
    zygosity_fields = _ZYGOSITY_FIELD_INDEXES.get(zygosity, _ZYGOSITY_FIELD_INDEXES[Zygosity.UNKNOWN_ZYGOSITY])
    for slot in zygosity_slots:
        counter[zygosity_fields[slot]] += n
    is_sex_signal = flags.is_x and not (flags.is_pseudoautosomal or flags.is_structural)
    if count_chrx and is_sex_signal and (x_field := zygosity_fields[4]) is not None:
        counter[x_field] += n


def get_cohort_rows_queryset(cgc: CohortGenotypeCollection, annotation_version: AnnotationVersion,
                             with_gene: bool = False, with_vcf_stats: bool = False):
    """ One row per cohort variant with the columns _BOOLEAN_FLAGS_SQL reads (and its gene, with_gene,
        and the columns VCF_STATS_SQL reads, with_vcf_stats),
        through the annotation version's partitions and every collection the CGC reads (a sub-cohort
        reads its parent's) """
    qs = get_variant_queryset_for_annotation_version(annotation_version)
    qs = qs.filter(Variant.get_no_reference_q())
    qs = qs.annotate(**cgc.get_annotation_kwargs())
    qs = qs.filter(**{f"{cgc.cohortgenotype_alias}__isnull": False})
    columns = {
        "contig": "locus__contig__name",
        "ref_seq": "locus__ref__seq",
        "alt_seq": "alt__seq",
        "samples_zygosity": f"{cgc.cohortgenotype_alias}__samples_zygosity",
        "dbsnp_rs_id": "variantannotation__dbsnp_rs_id",
        "impact": "variantannotation__impact",
        "transcript_id": "variantannotation__transcript_id",
        "omim_terms": "variantannotation__gene__geneannotation__omim_terms",
        "clinvar_highest_pathogenicity": "clinvar__highest_pathogenicity",
        "clinvar_somatic_tier": "clinvar__somatic_tier",
        "clinvar_highest_oncogenicity": "clinvar__highest_oncogenicity",
        "cohort_filters": f"{cgc.cohortgenotype_alias}__filters",
    }
    expressions = {"pseudoautosomal": _pseudoautosomal_expression(cgc.cohort.genome_build)}
    if with_gene:
        columns["gene"] = "variantannotation__gene_id"
    if with_vcf_stats:
        columns.update({
            "contig_role": "locus__contig__role",
            "svlen_value": "svlen",
            "hgvs_g": "variantannotation__hgvs_g",
            "vep_skipped_reason": "variantannotation__vep_skipped_reason",
        })
    return qs.values(**{alias: F(path) for alias, path in columns.items()}, **expressions)


def _pseudoautosomal_expression(genome_build):
    regions = CHRX_PSEUDOAUTOSOMAL_REGIONS.get(genome_build.name)
    if not regions:
        return Value(False)
    in_region_q = Q()
    for start, end in regions:
        in_region_q |= Q(locus__position__range=(start, end))
    return ExpressionWrapper(Q(locus__contig__name="X") & in_region_q, output_field=BooleanField())


def _count_cohort_stats(cohort: Cohort, cgc: CohortGenotypeCollection, annotation_version: AnnotationVersion,
                        has_filters: bool, with_vcf_stats: bool = False):
    """ Returns (sample_counters, aggregate_counters, vcf_stats_counts) - the counters for persist_cohort_stats:
            sample_counters: (sample_pk, passing_filter) → counter array
            aggregate_counters: (filter_key, passing_filter) → counter array

        Postgres counts: the cohort rows are grouped by (samples_zygosity, VariantFlags) into a temp
        table - many rows share a zygosity string - then grouped two ways: per packed sample index,
        and by the aggregate's priority zygosity. Python folds the small results onto the counter
        arrays (#2283).
        A sub cohort's rows are its parent's: it has no per-sample counts (those are the parent's), and
        its aggregate only reads its own samples' characters (#2311).
        with_vcf_stats also groups by the VCF stats columns, which adds few rows, and counts them from the
        same temp table rather than scanning the VCF's rows again (#2331), else vcf_stats_counts is None.
        Must run inside a transaction - the temp table is ON COMMIT DROP """
    cohort_samples = list(cohort.get_cohort_samples())
    sample_counters: dict[tuple[int, bool], list[int]] = defaultdict(new_counter)
    aggregate_counters: dict[tuple[Optional[str], bool], list[int]] = defaultdict(new_counter)

    def passing_filter_buckets(flags: VariantFlags):
        return (False, True) if has_filters and flags.passing_filter else (False,)

    rows_sql, rows_params = get_cohort_rows_queryset(cgc, annotation_version,
                                                     with_vcf_stats=with_vcf_stats).query.sql_with_params()
    table = f"pg_temp.cohort_stats_cgc_{cgc.pk}"
    vcf_stats_columns = f", {VCF_STATS_SQL}" if with_vcf_stats else ""
    vcf_stats_group_by = ", 5, 6, 7" if with_vcf_stats else ""

    # The temp table's GROUP BY spills to disk at the default work_mem on wide cohorts, where almost every
    # zygosity string is distinct
    with (pg_settings(local=True, jit="off", work_mem=settings.ANNOTATION_COHORT_STATS_WORK_MEM),
          connection.cursor() as cursor):
        cursor.execute(f"CREATE TEMPORARY TABLE {table} ON COMMIT DROP AS "
                       f"SELECT v.samples_zygosity, {SYMBOLIC_ALT_SQL} AS symbolic_alt, "
                       f"{FLAG_BITS_SQL} AS flag_bits, count(*) AS n{vcf_stats_columns} "
                       f"FROM ({rows_sql}) v GROUP BY 1, 2, 3{vcf_stats_group_by}",
                       [*BOOLEAN_FLAGS_PARAMS, *rows_params])

        if not cohort.is_sub_cohort:
            _count_per_sample(cursor, table, cohort_samples, sample_counters, passing_filter_buckets)

        # Aggregate: every row a CohortNode with no zygosity filter returns, classified by the highest-priority
        # zygosity present across the cohort's samples - hom > het > ref > unk. This makes ref+het+hom+unk_count
        # sum to variant_count, the invariant CohortGenotypeStats relies on. A sub cohort node returns the rows
        # where one of its samples has a call (@see CohortMixin.get_cohort_and_arg_q_dict), so a row with
        # none of its letters has no class, and is skipped. A VCF cohort that has had a sample deleted keeps
        # that sample's letters in the arrays (num_samples), so it also only reads its members' letters
        if cohort.is_sub_cohort or len(cohort_samples) < cgc.num_samples:
            member_letters = ", ".join(f"substr(g.samples_zygosity, {cs.cohort_genotype_sql_index}, 1)"
                                       for cs in cohort_samples)
            zygosity_sql = f"concat({member_letters})"
        else:
            zygosity_sql = "g.samples_zygosity"
        unclassified = None if cohort.is_sub_cohort else Zygosity.UNKNOWN_ZYGOSITY
        priority_sql = " ".join(f"WHEN strpos({zygosity_sql}, %s) > 0 THEN %s" for _ in _AGGREGATE_ZYGOSITY_PRIORITY)
        priority_params = [z for zygosity in _AGGREGATE_ZYGOSITY_PRIORITY for z in (zygosity, zygosity)]
        cursor.execute(f"SELECT CASE {priority_sql} ELSE %s END, g.symbolic_alt, g.flag_bits, sum(g.n)::bigint "
                       f"FROM {table} g GROUP BY 1, 2, 3",
                       [*priority_params, unclassified])
        aggregate_key = cohort.get_stats_filter_key()
        for zygosity, symbolic_alt, flag_bits, n in cursor.fetchall():
            if zygosity is None:
                continue
            flags = decode_flags(symbolic_alt, flag_bits)
            for pf_pass in passing_filter_buckets(flags):
                add_count(aggregate_counters[(aggregate_key, pf_pass)], flags, zygosity, n)

        vcf_stats_counts = None
        if with_vcf_stats:
            cursor.execute(f"SELECT g.vep_skipped, g.symbolic_alt, g.hgvs_tokens, g.length, sum(g.n)::bigint "
                           f"FROM {table} g GROUP BY 1, 2, 3, 4")
            vcf_stats_counts = _fold_vcf_stats(cursor.fetchall())

        cursor.execute(f"DROP TABLE {table}")
    return sample_counters, aggregate_counters, vcf_stats_counts


def _count_per_sample(cursor, table: str, cohort_samples, sample_counters, passing_filter_buckets):
    """ Folds the temp table's rows onto each sample's counters, by that sample's zygosity """
    # string_to_table(.., NULL) splits into characters - substr per index would walk the string from the
    # start each time, O(samples²) per row
    cursor.execute(f"SELECT s.packed_index - 1, s.zygosity, g.symbolic_alt, g.flag_bits, sum(g.n)::bigint "
                   f"FROM {table} g CROSS JOIN LATERAL "
                   f"string_to_table(g.samples_zygosity, NULL) WITH ORDINALITY AS s(zygosity, packed_index) "
                   f"GROUP BY 1, 2, 3, 4")
    # A sample's totals count the rows it has a variant call on - in a multi-sample VCF the other rows
    # are the other samples' variants. Without a GT field every call is unknown zygosity, so count them all.
    sample_by_packed_index = {}
    for cs in cohort_samples:
        call_zygosities = {Zygosity.HET, Zygosity.HOM_ALT}
        if not cs.sample.has_genotype:
            call_zygosities.add(Zygosity.UNKNOWN_ZYGOSITY)
        sample_by_packed_index[cs.cohort_genotype_packed_field_index] = (cs.sample.pk, call_zygosities)
    for packed_index, zygosity, symbolic_alt, flag_bits, n in cursor.fetchall():
        if sample_and_calls := sample_by_packed_index.get(packed_index):
            sample_pk, call_zygosities = sample_and_calls
            flags = decode_flags(symbolic_alt, flag_bits)
            for pf_pass in passing_filter_buckets(flags):
                add_count(sample_counters[(sample_pk, pf_pass)], flags, zygosity, n,
                          has_call=zygosity in call_zygosities)


def cohort_has_filters(cohort: Cohort) -> bool:
    """ A cohort has 'filters' iff its underlying VCF (if any) does. Custom
        multi-VCF cohorts inherit filtering from their member VCFs but, for
        passing-filter stats purposes, we mirror the per-VCF flag of the
        cohort's base VCF if any. """
    vcf = cohort.get_vcf()
    return bool(vcf and vcf.has_filters)


def persist_cohort_stats(cgc, annotation_version, code_version, has_filters,
                         sample_counters, aggregate_counters, precompute_keys, samples, replace_all: bool):
    """ Replace any existing rows for this CGC + annotation versions on the
        new models with the computed counters. replace_all (a base cohort) clears the CGC, every filter-keyed
        bucket on it included, which its writer recomputes on the next read; otherwise only precompute_keys'
        aggregate rows are replaced. """
    vav = annotation_version.variant_annotation_version
    gav = annotation_version.gene_annotation_version
    cv = annotation_version.clinvar_version

    # Wipe existing rows for this CGC scoped by annotation version where applicable
    replaced_q = Q(cohort_genotype_collection=cgc)
    if not replace_all:
        replaced_q &= Q(sample__isnull=True) & _filter_keys_q(precompute_keys)
    CohortGenotypeStats.objects.filter(replaced_q).delete()
    CohortGenotypeVariantAnnotationStats.objects.filter(replaced_q, variant_annotation_version=vav).delete()
    CohortGenotypeGeneAnnotationStats.objects.filter(replaced_q, gene_annotation_version=gav).delete()
    CohortGenotypeClinVarAnnotationStats.objects.filter(replaced_q, clinvar_version=cv).delete()

    rows_genotype = []
    rows_variant = []
    rows_gene = []
    rows_clinvar = []

    def _populate(target, counter, fields):
        for f in fields:
            setattr(target, f, counter[_FIELD_INDEX[f]])

    GENOTYPE_FIELDS = (
        "variant_count", "snp_count", "insertions_count", "deletions_count", "fusions_count",
        "structural_count", "gene_copy_number_count", "gene_splice_count", "whole_chromosome_count",
        "ref_count", "het_count", "hom_count", "unk_count",
        "x_hom_count", "x_het_count", "x_unk_count",
    )
    VARIANT_ANN_FIELDS = (
        "variant_dbsnp_count", "snp_dbsnp_count", "insertions_dbsnp_count", "deletions_dbsnp_count",
        "ref_high_or_moderate_count", "het_high_or_moderate_count",
        "hom_high_or_moderate_count", "unk_high_or_moderate_count",
    )
    GENE_ANN_FIELDS = (
        "gene_count",
        "ref_omim_phenotype_count", "het_omim_phenotype_count",
        "hom_omim_phenotype_count", "unk_omim_phenotype_count",
    )
    CLINVAR_ANN_FIELDS = (
        "clinvar_count",
        "ref_clinvar_pathogenic_count", "het_clinvar_pathogenic_count",
        "hom_clinvar_pathogenic_count", "unk_clinvar_pathogenic_count",
    )

    sample_by_pk = {s.pk: s for s in samples}

    # Per-sample rows (filter_key NULL)
    for (sample_pk, pf_pass), counter in sample_counters.items():
        if pf_pass and not has_filters:
            continue
        sample = sample_by_pk[sample_pk]
        gs = CohortGenotypeStats(
            cohort_genotype_collection=cgc, sample=sample, filter_key=None,
            passing_filter=pf_pass, code_version=code_version, import_status=ImportStatus.SUCCESS,
        )
        _populate(gs, counter, GENOTYPE_FIELDS)
        rows_genotype.append(gs)
        va = CohortGenotypeVariantAnnotationStats(
            cohort_genotype_collection=cgc, sample=sample, filter_key=None,
            passing_filter=pf_pass, code_version=code_version, variant_annotation_version=vav,
        )
        _populate(va, counter, VARIANT_ANN_FIELDS)
        rows_variant.append(va)
        ga = CohortGenotypeGeneAnnotationStats(
            cohort_genotype_collection=cgc, sample=sample, filter_key=None,
            passing_filter=pf_pass, code_version=code_version, gene_annotation_version=gav,
        )
        _populate(ga, counter, GENE_ANN_FIELDS)
        rows_gene.append(ga)
        ca = CohortGenotypeClinVarAnnotationStats(
            cohort_genotype_collection=cgc, sample=sample, filter_key=None,
            passing_filter=pf_pass, code_version=code_version, clinvar_version=cv,
        )
        _populate(ca, counter, CLINVAR_ANN_FIELDS)
        rows_clinvar.append(ca)

    # Aggregate / filter-keyed rows (sample NULL)
    for (filter_key, pf_pass), counter in aggregate_counters.items():
        if pf_pass and not has_filters:
            continue
        gs = CohortGenotypeStats(
            cohort_genotype_collection=cgc, sample=None, filter_key=filter_key,
            passing_filter=pf_pass, code_version=code_version, import_status=ImportStatus.SUCCESS,
        )
        _populate(gs, counter, GENOTYPE_FIELDS)
        rows_genotype.append(gs)
        va = CohortGenotypeVariantAnnotationStats(
            cohort_genotype_collection=cgc, sample=None, filter_key=filter_key,
            passing_filter=pf_pass, code_version=code_version, variant_annotation_version=vav,
        )
        _populate(va, counter, VARIANT_ANN_FIELDS)
        rows_variant.append(va)
        ga = CohortGenotypeGeneAnnotationStats(
            cohort_genotype_collection=cgc, sample=None, filter_key=filter_key,
            passing_filter=pf_pass, code_version=code_version, gene_annotation_version=gav,
        )
        _populate(ga, counter, GENE_ANN_FIELDS)
        rows_gene.append(ga)
        ca = CohortGenotypeClinVarAnnotationStats(
            cohort_genotype_collection=cgc, sample=None, filter_key=filter_key,
            passing_filter=pf_pass, code_version=code_version, clinvar_version=cv,
        )
        _populate(ca, counter, CLINVAR_ANN_FIELDS)
        rows_clinvar.append(ca)

    passing_filter_values = (False, True) if has_filters else (False,)

    # Ensure every sample has a row even if it had no variants, otherwise readers
    # treat the absence as stale and re-enqueue a recompute on every view.
    for sample in samples:
        for pf_pass in passing_filter_values:
            if (sample.pk, pf_pass) in sample_counters:
                continue
            rows_genotype.append(CohortGenotypeStats(
                cohort_genotype_collection=cgc, sample=sample, filter_key=None,
                passing_filter=pf_pass, code_version=code_version, import_status=ImportStatus.SUCCESS,
            ))
            rows_variant.append(CohortGenotypeVariantAnnotationStats(
                cohort_genotype_collection=cgc, sample=sample, filter_key=None,
                passing_filter=pf_pass, code_version=code_version, variant_annotation_version=vav,
            ))
            rows_gene.append(CohortGenotypeGeneAnnotationStats(
                cohort_genotype_collection=cgc, sample=sample, filter_key=None,
                passing_filter=pf_pass, code_version=code_version, gene_annotation_version=gav,
            ))
            rows_clinvar.append(CohortGenotypeClinVarAnnotationStats(
                cohort_genotype_collection=cgc, sample=sample, filter_key=None,
                passing_filter=pf_pass, code_version=code_version, clinvar_version=cv,
            ))

    # Ensure every precomputed (key, pf_pass) bucket has a row even if no
    # variants matched it (so reads hit instead of falling back to live count).
    existing_agg_keys = {(fk, pf) for fk, pf in aggregate_counters.keys()}
    for fk in precompute_keys:
        for pf_pass in passing_filter_values:
            if (fk, pf_pass) in existing_agg_keys:
                continue
            rows_genotype.append(CohortGenotypeStats(
                cohort_genotype_collection=cgc, sample=None, filter_key=fk,
                passing_filter=pf_pass, code_version=code_version, import_status=ImportStatus.SUCCESS,
            ))
            rows_variant.append(CohortGenotypeVariantAnnotationStats(
                cohort_genotype_collection=cgc, sample=None, filter_key=fk,
                passing_filter=pf_pass, code_version=code_version, variant_annotation_version=vav,
            ))
            rows_gene.append(CohortGenotypeGeneAnnotationStats(
                cohort_genotype_collection=cgc, sample=None, filter_key=fk,
                passing_filter=pf_pass, code_version=code_version, gene_annotation_version=gav,
            ))
            rows_clinvar.append(CohortGenotypeClinVarAnnotationStats(
                cohort_genotype_collection=cgc, sample=None, filter_key=fk,
                passing_filter=pf_pass, code_version=code_version, clinvar_version=cv,
            ))

    CohortGenotypeStats.objects.bulk_create(rows_genotype, batch_size=2000)
    CohortGenotypeVariantAnnotationStats.objects.bulk_create(rows_variant, batch_size=2000)
    CohortGenotypeGeneAnnotationStats.objects.bulk_create(rows_gene, batch_size=2000)
    CohortGenotypeClinVarAnnotationStats.objects.bulk_create(rows_clinvar, batch_size=2000)


def _get_variant_class(alt: str, hgvs_g: str) -> Optional[VariantClass]:
    """ The VEP VariantClass is not always accurate so basically DIY here """

    variant_type = None
    if Sequence.allele_is_symbolic(alt):
        if alt == VCFSymbolicAllele.INV:
            variant_type = VariantClass.INVERSION
        elif alt == VCFSymbolicAllele.DEL:
            variant_type = VariantClass.DELETION
        elif alt == VCFSymbolicAllele.DUP:
            variant_type = VariantClass.DUPLICATION
        elif alt == VCFSymbolicAllele.DUP_CHROM:
            variant_type = VariantClass.COPY_NUMBER_GAIN
        elif alt == VCFSymbolicAllele.DEL_CHROM:
            variant_type = VariantClass.COPY_NUMBER_LOSS
    elif hgvs_g:
        if "delins" in hgvs_g:
            variant_type = VariantClass.INDEL
        elif "inv" in hgvs_g:
            variant_type = VariantClass.INVERSION
        elif "ins" in hgvs_g:
            variant_type = VariantClass.INSERTION
        elif "del" in hgvs_g:
            variant_type = VariantClass.DELETION
        elif "dup" in hgvs_g:
            variant_type = VariantClass.DUPLICATION
    return variant_type


# _get_variant_class reads hgvs_g only for which of these substrings it holds
_HGVS_CLASS_TOKENS = ("delins", "inv", "ins", "del", "dup")
_HGVS_TOKEN_BITS_SQL = " | ".join(f"CASE WHEN strpos(v.hgvs_g, '{token}') > 0 THEN {1 << i} ELSE 0 END"
                                  for i, token in enumerate(_HGVS_CLASS_TOKENS))
# Gene-level variants have no coordinate and SNVs no length histogram
_NOT_GENE_LEVEL_SQL = f"v.contig_role <> '{SequenceRole.VG_GENE_LEVEL_FAKE_CONTIG}'"
_HAS_LENGTH_SQL = f"{_NOT_GENE_LEVEL_SQL} AND NOT ({_BOOLEAN_FLAGS_SQL['is_snp']})"
# Columns 5-7 of the cohort stats temp table, over the with_vcf_stats columns of get_cohort_rows_queryset
# A variant VEP is never given (VEPSkippedReason.ALWAYS_TOO_LONG) isn't one it was unable to annotate
VCF_STATS_SQL = (f"{_NOT_GENE_LEVEL_SQL} AND coalesce(v.vep_skipped_reason, '') "
                 f"NOT IN ('', '{VEPSkippedReason.ALWAYS_TOO_LONG}') AS vep_skipped, "
                 f"CASE WHEN {_HAS_LENGTH_SQL} THEN ({_HGVS_TOKEN_BITS_SQL}) END AS hgvs_tokens, "
                 f"CASE WHEN {_HAS_LENGTH_SQL} THEN coalesce(nullif(abs(v.svlen_value), 0), "
                 "greatest(length(v.ref_seq), length(v.alt_seq))) END AS length")


def _count_vcf_stats(vcf: VCF, annotation_version: AnnotationVersion) -> VCFStatsCounts:
    """ VCF stats counted on their own, when the cohort stats pass didn't run """
    cgc = vcf.cohort.cohort_genotype_collection
    rows_sql, rows_params = get_cohort_rows_queryset(cgc, annotation_version,
                                                     with_vcf_stats=True).query.sql_with_params()
    with connection.cursor() as cursor:
        cursor.execute("SELECT s.vep_skipped, s.symbolic_alt, s.hgvs_tokens, s.length, count(*) "
                       f"FROM (SELECT {SYMBOLIC_ALT_SQL} AS symbolic_alt, {VCF_STATS_SQL} FROM ({rows_sql}) v) s "
                       "GROUP BY 1, 2, 3, 4", rows_params)
        return _fold_vcf_stats(cursor.fetchall())


def _fold_vcf_stats(groups) -> VCFStatsCounts:
    """ groups: (vep_skipped, symbolic_alt, hgvs_tokens, length, n). Postgres groups the rows by the inputs of
        _get_variant_class and the length, so only a few thousand come back, and Python keeps the class rule,
        reading a stand-in hgvs_g of the tokens present """
    vep_skipped_count = 0
    variant_class_lengths = defaultdict(lambda: defaultdict(int))
    for vep_skipped, symbolic_alt, hgvs_tokens, length, n in groups:
        if vep_skipped:
            vep_skipped_count += n
        if length is not None:
            hgvs_g = " ".join(token for i, token in enumerate(_HGVS_CLASS_TOKENS) if hgvs_tokens & (1 << i))
            variant_class_lengths[_get_variant_class(symbolic_alt or "", hgvs_g)][length] += n
    return VCFStatsCounts(vep_skipped_count, variant_class_lengths)


def enqueue_cohort_stats_recompute(cohort: Cohort, annotation_version: AnnotationVersion) -> None:
    """ Fire-and-forget recompute for readers that missed the cache. Idempotent —
        calculate_cohort_stats early-exits if the rows are already fresh. """
    calculate_cohort_stats_task.apply_async(
        args=[cohort.pk, annotation_version.pk],
        queue="annotation_workers",
    )
