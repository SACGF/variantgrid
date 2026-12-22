"""
Which 'common' variants have to stay out of the common CohortGenotypeCollection partition, as rare-only analysis
queries never read it (@see CohortGenotypeCommonFilterVersion).

Each function in UNCOMMON_VARIANT_SOURCES returns the high frequency variants one source exempts. To add a source, add
its function there and call launch_move_to_uncommon_tasks with it whenever that source's data changes.
CommonVariantClassified records the exempt variants that have been moved. One stays exempt after its source drops it,
so later imports can't put genotypes back in a partition that has already been swept.
"""
import logging
from typing import Optional

from celery.canvas import Signature
from django.conf import settings
from django.db import transaction
from django.db.models import Q, QuerySet

from annotation.annotation_version_querysets import get_variant_queryset_for_annotation_version
from annotation.enums import Pathogenicity
from annotation.models.models_clinvar import ClinVarVersion
from annotation.models.models_version import VariantAnnotationVersion
from classification.models import Classification
from library.django_utils.django_queryset_sql_transformer import get_queryset_with_transformer_hook
from snpdb.enums import ClinicalSignificance
from snpdb.models import Allele, CohortGenotypeCommonFilterVersion, CommonVariantClassified, Variant


def get_common_filter(genome_build) -> Optional[CohortGenotypeCommonFilterVersion]:
    common_filter = None
    if cf_data := settings.VCF_IMPORT_COMMON_FILTERS.get(genome_build.name):
        kwargs = {
            "gnomad_version": cf_data["gnomad_version"],
            "gnomad_af_min": cf_data["gnomad_af_min"],
            "clinical_significance_max": cf_data["clinical_significance_max"],
            "genome_build": genome_build,
        }
        additional_gnomad_versions = cf_data.get("additional_gnomad_versions", [])
        common_filter = CohortGenotypeCommonFilterVersion.objects.filter(**kwargs).first()
        if common_filter is None:
            common_filter = _create_common_filter(additional_gnomad_versions=additional_gnomad_versions, **kwargs)
        if common_filter.additional_gnomad_versions != additional_gnomad_versions:
            common_filter.additional_gnomad_versions = additional_gnomad_versions
            CohortGenotypeCommonFilterVersion.objects.filter(pk=common_filter.pk).update(
                additional_gnomad_versions=additional_gnomad_versions)

    return common_filter


def _create_common_filter(additional_gnomad_versions: list[str], **kwargs) -> CohortGenotypeCommonFilterVersion:
    """ No VCFs have been imported with it, and all future ones keep its exempt variants out of common, so they can all
        be marked as handled. They're found before the filter is saved, as that can take minutes and another import
        would take an incomplete list from a filter it can already see """
    unsaved_filter = CohortGenotypeCommonFilterVersion(additional_gnomad_versions=additional_gnomad_versions, **kwargs)
    variant_ids = set()
    for get_variants_qs in UNCOMMON_VARIANT_SOURCES:
        variant_ids.update(get_variants_qs(unsaved_filter).values_list("pk", flat=True))

    with transaction.atomic():
        common_filter, created = CohortGenotypeCommonFilterVersion.objects.get_or_create(
            defaults={"additional_gnomad_versions": additional_gnomad_versions}, **kwargs)
        if created:
            CommonVariantClassified.objects.bulk_create([
                CommonVariantClassified(variant_id=variant_id, common_filter=common_filter)
                for variant_id in variant_ids])
    return common_filter


def _get_af_annotation_version(cgcfv: CohortGenotypeCommonFilterVersion) -> Optional[VariantAnnotationVersion]:
    """ The VariantAnnotationVersion to read gnomAD AF from. A variant in the common partition is above the AF in all
        of the filter's gnomAD versions, so any one of them finds it. A NEW version is still being annotated """
    vav_qs = VariantAnnotationVersion.objects.filter(genome_build=cgcfv.genome_build,
                                                     gnomad__in=cgcfv.gnomad_versions,
                                                     data_archived_date__isnull=True)
    return vav_qs.exclude(status=VariantAnnotationVersion.Status.NEW).order_by("pk").last()


def get_excluded_clinical_significances(cgcfv: CohortGenotypeCommonFilterVersion):
    clinical_significances = [cs[0] for cs in ClinicalSignificance.CHOICES]
    i = clinical_significances.index(cgcfv.clinical_significance_max)
    return clinical_significances[i + 1:]


def get_classified_high_frequency_variants_qs(cgcfv: CohortGenotypeCommonFilterVersion,
                                              alleles: Optional[QuerySet[Allele]] = None) -> QuerySet[Variant]:
    """ These are 'common' variants that have classifications against them, thus can't be store in common """
    vav = _get_af_annotation_version(cgcfv)
    clinical_significances = get_excluded_clinical_significances(cgcfv)
    classification_kwargs = {
        "clinical_significance__in": clinical_significances,
    }
    if alleles is not None:
        classification_kwargs["allele__in"] = alleles
    vc_qs = Classification.objects.filter(**classification_kwargs)
    q_classification = vc_qs.variant_q(cgcfv.genome_build)
    if vav is None:
        # Without AF for this gnomAD version we can't tell which classified variants sit in the common partition.
        # Moving a variant to uncommon is always safe (common is only a skip optimisation), so treat every
        # classified variant as potentially common. Typically a stale filter left behind after re-annotation.
        logging.warning("No VariantAnnotationVersion for gnomAD %s / %s - treating all classified variants as "
                        "common for %s", cgcfv.gnomad_version, cgcfv.genome_build, cgcfv)
        return Variant.objects.filter(q_classification)
    av = vav.get_any_annotation_version()
    qs = get_variant_queryset_for_annotation_version(av)
    q_gnomad_af = Q(variantannotation__gnomad_af__gt=cgcfv.gnomad_af_min)
    return qs.filter(q_classification & q_gnomad_af)


def get_clinvar_pathogenic_high_frequency_variants_qs(cgcfv: CohortGenotypeCommonFilterVersion,
                                                      clinvar_version: Optional[ClinVarVersion] = None) -> QuerySet[Variant]:
    """ 'common' variants that are P/LP in ClinVar, whatever the review status. clinvar_version defaults to the latest.
        Takes minutes when the tables aren't cached, so run it once per ClinVar version rather than per import """
    if clinvar_version is None:
        clinvar_version = ClinVarVersion.objects.filter(genome_build=cgcfv.genome_build,
                                                        import_finished__isnull=False,
                                                        data_archived_date__isnull=True).order_by("annotation_date").last()
    vav = _get_af_annotation_version(cgcfv)
    if clinvar_version is None or vav is None:
        # Analyses only skip the common partition when their gnomAD version is one of the filter's, so with none of
        # those annotated nothing can be missed. @see variant_annotation_version_promoted_signal for when one is
        return Variant.objects.none()
    # Not an AnnotationVersion, as the filter's gnomAD version may only be in ones with an older ClinVar
    qs = get_queryset_with_transformer_hook(Variant)
    qs.add_sql_transformer(vav.sql_partition_transformer)
    qs.add_sql_transformer(clinvar_version.sql_partition_transformer)
    return qs.filter(clinvar__highest_pathogenicity__gte=Pathogenicity.LIKELY_PATHOGENIC,
                     variantannotation__gnomad_af__gt=cgcfv.gnomad_af_min)


UNCOMMON_VARIANT_SOURCES = (
    get_classified_high_frequency_variants_qs,
    get_clinvar_pathogenic_high_frequency_variants_qs,
)


def get_uncommon_variant_ids(cgcfv: CohortGenotypeCommonFilterVersion) -> set[int]:
    """ Variants a VCF import must keep out of the common partition. Called for each chunk of a VCF, so only
        classifications (cheap, and they change at any time) are looked up again """
    variant_ids = set(cgcfv.commonvariantclassified_set.values_list("variant_id", flat=True))
    variant_ids.update(get_classified_high_frequency_variants_qs(cgcfv).values_list("pk", flat=True))
    return variant_ids


def launch_move_to_uncommon_tasks(cgcfv: CohortGenotypeCommonFilterVersion, variant_qs: QuerySet[Variant]) -> int:
    """ common_variant_classified_task creates the CommonVariantClassified, so only call it for variants that
        don't have one yet. Returns the number of tasks launched """
    # By name, as the task's module imports this one
    task_name = "snpdb.tasks.cohort_genotype_tasks.common_variant_classified_task"
    handled = set(cgcfv.commonvariantclassified_set.values_list("variant_id", flat=True))
    variant_ids = set(variant_qs.values_list("pk", flat=True)) - handled
    for variant_id in sorted(variant_ids):
        Signature(task_name, args=(variant_id, cgcfv.pk), immutable=True).apply_async()
    return len(variant_ids)


def launch_move_clinvar_pathogenic_to_uncommon(genome_build) -> int:
    """ Includes filters no collection uses yet, as an import that starts using one relies on what's recorded """
    num_launched = 0
    for cgcfv in CohortGenotypeCommonFilterVersion.objects.filter(genome_build=genome_build):
        num_launched += launch_move_to_uncommon_tasks(cgcfv, get_clinvar_pathogenic_high_frequency_variants_qs(cgcfv))
    return num_launched


def get_common_filters_in_use(genome_build=None) -> QuerySet[CohortGenotypeCommonFilterVersion]:
    # distinct as the join gives a row per collection - hundreds of a deployment's few filters
    qs = CohortGenotypeCommonFilterVersion.objects.filter(cohortgenotypecollection__isnull=False).distinct()
    if genome_build:
        qs = qs.filter(genome_build=genome_build)
    return qs
