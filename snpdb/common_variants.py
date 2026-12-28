"""
Which 'common' variants have to stay out of the common CohortGenotypeCollection partition, as rare-only analysis
queries never read it (@see CohortGenotypeCommonFilterVersion).

Each UncommonVariantSource finds the high frequency variants one source exempts. The app that owns the source's data
registers it in AppConfig.ready (register_uncommon_variant_source) and calls launch_move_to_uncommon_tasks with it
whenever that data changes.
CommonVariantClassified records the exempt variants that have been moved. One stays exempt after its source drops it,
so later imports can't put genotypes back in a partition that has already been swept.
"""
from collections.abc import Callable
from dataclasses import dataclass
from typing import Optional

from celery.canvas import Signature
from django.conf import settings
from django.db import transaction
from django.db.models import QuerySet

from snpdb.models import CohortGenotypeCommonFilterVersion, CommonVariantClassified, Variant


@dataclass(frozen=True)
class UncommonVariantSource:
    get_variants_qs: Callable[[CohortGenotypeCommonFilterVersion], QuerySet[Variant]]
    # Looked up again for each chunk of a VCF being imported, so only for a query that's cheap
    every_import: bool


_uncommon_variant_sources: list[UncommonVariantSource] = []


def register_uncommon_variant_source(source: UncommonVariantSource):
    _uncommon_variant_sources.append(source)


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
    for source in _uncommon_variant_sources:
        variant_ids.update(source.get_variants_qs(unsaved_filter).values_list("pk", flat=True))

    with transaction.atomic():
        common_filter, created = CohortGenotypeCommonFilterVersion.objects.get_or_create(
            defaults={"additional_gnomad_versions": additional_gnomad_versions}, **kwargs)
        if created:
            CommonVariantClassified.objects.bulk_create([
                CommonVariantClassified(variant_id=variant_id, common_filter=common_filter)
                for variant_id in variant_ids])
    return common_filter


def get_uncommon_variant_ids(cgcfv: CohortGenotypeCommonFilterVersion) -> set[int]:
    """ Variants a VCF import must keep out of the common partition. Called for each chunk of a VCF, so only
        sources registered with every_import are looked up again """
    variant_ids = set(cgcfv.commonvariantclassified_set.values_list("variant_id", flat=True))
    for source in _uncommon_variant_sources:
        if source.every_import:
            variant_ids.update(source.get_variants_qs(cgcfv).values_list("pk", flat=True))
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


def get_common_filters_in_use(genome_build=None) -> QuerySet[CohortGenotypeCommonFilterVersion]:
    # distinct as the join gives a row per collection - hundreds of a deployment's few filters
    qs = CohortGenotypeCommonFilterVersion.objects.filter(cohortgenotypecollection__isnull=False).distinct()
    if genome_build:
        qs = qs.filter(genome_build=genome_build)
    return qs
