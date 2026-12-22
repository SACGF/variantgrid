import logging
import time
from collections import defaultdict
from typing import Optional

import celery
from celery import states
from celery.result import AsyncResult
from django.db import transaction
from django.db.models.query_utils import Q
from psycopg.sql import Literal

from library.django_utils.database_utils import advisory_lock, run_sql
from library.django_utils.django_partition import bulk_create_in_partition, temporary_db_table
from library.django_utils.django_postgres import pg_sql_array
from library.log_utils import log_traceback
from patients.enums import Zygosity
from snpdb.common_variants import (
    get_common_filter,
    launch_move_clinvar_pathogenic_to_uncommon,
)
from snpdb.enums import CohortGenotypeCollectionType, ImportStatus
from snpdb.models import (
    Cohort,
    CohortGenotype,
    CohortGenotypeCollection,
    CohortGenotypeCommonFilterVersion,
    CohortGenotypeTaskVersion,
    CommonVariantClassified,
    GenomeBuild,
    Variant,
)
from snpdb.tasks.sub_cohort_tasks import enqueue_sub_cohort_any_sample_called_vc

# Held shared (per common filter) by each common_variant_classified_task while it moves a variant
MOVE_TO_UNCOMMON_LOCK = "move_to_uncommon"


def create_cohort_genotype_and_launch_task(cohort, run_async=True):
    logging.info("create_cohort_genotype_and_launch_task")
    cohort.delete_old_counts()

    q_not_sub_cohort = Q(parent_cohort__isnull=True)
    q_is_vcf = Q(vcf__isnull=False)  # Don't build off a cohort that could get deleted
    q_exclude_this_cohort = ~Q(pk=cohort.pk)
    q = q_not_sub_cohort & q_is_vcf & q_exclude_this_cohort

    containing_cohort = Cohort.get_cohort_containing_all_samples(cohort.get_sample_ids(), extra_q=q)
    status = None
    celery_task = None
    if containing_cohort:
        logging.info("Cohort %s can be fully contained within %s!", cohort, containing_cohort)
        cohort.set_parent_cohort(containing_cohort)
        # Now a sub-cohort - pre-compute its any-sample-called VariantCollection (issue #1551)
        enqueue_sub_cohort_any_sample_called_vc(cohort)
        status = "SUCCESS"
    else:
        launch_task = False
        try:
            cgc = cohort.cohort_genotype_collection
            celery_task = cgc.celery_task
            if _cohort_genotype_task_needs_launch(cohort, celery_task):
                launch_task = True

                logging.info("Deleting existing and creating new partition")
                cgc.delete_related_objects()
                cgc.delete()
                cgc = create_cohort_genotype_collection(cohort)
            else:
                logging.info("Cohort %s genotype task %s already launched", cohort, celery_task)
        except CohortGenotypeCollection.DoesNotExist:
            cgc = create_cohort_genotype_collection(cohort)
            launch_task = True

        if launch_task:
            # Do as updates as other jobs may be modifying objects. Set before launching, as the task sets the
            # final status (synchronously when not run_async)
            Cohort.objects.filter(pk=cohort.pk).update(import_status=ImportStatus.IMPORTING)
            task = cohort_genotype_task.si(cgc.id)  # @UndefinedVariable
            if run_async:
                result = task.apply_async()
            else:
                result = task.apply()

            celery_task = result.id
            CohortGenotypeCollection.objects.filter(cohort_id=cohort.pk,
                                                    cohort_version=cgc.cohort_version).update(celery_task=celery_task)

    return status, celery_task


def _cohort_genotype_task_needs_launch(cohort: Cohort, celery_task: Optional[str]) -> bool:
    """ Only rebuild when the last build failed - relaunching one still queued or running drops the partition
        under it. The result backend reports PENDING for a task it has no record of (queued, running, or its
        result expired), so the cohort's import_status decides that case """
    if cohort.import_status == ImportStatus.ERROR:
        return True
    if not celery_task:
        # A VCF's cohort is built by its import, which records no task; otherwise the launch never got that far
        return cohort.import_status != ImportStatus.SUCCESS
    if cohort.import_status == ImportStatus.SUCCESS:
        return False
    return AsyncResult(celery_task).state in (states.FAILURE, states.REVOKED)


def create_cohort_genotype_collection(cohort):
    if not cohort.cohortsample_set.exists():
        msg = f"create_cohort_genotype_collection called for empty cohort {cohort.pk}: {cohort}"
        raise ValueError(msg)

    name = f"{cohort.name} ({cohort.pk}:{cohort.version})"
    num_samples = cohort.cohortsample_set.count()
    common_collection = None
    kwargs = {
        "cohort": cohort,
        "cohort_version": cohort.version,
        "num_samples": num_samples,
    }

    if common_filter := get_common_filter(cohort.genome_build):
        common_collection = CohortGenotypeCollection.objects.create(name=f"{name} common",
                                                                    common_filter=common_filter,
                                                                    collection_type=CohortGenotypeCollectionType.COMMON,
                                                                    **kwargs)
        logging.info(f"Created common collection: {common_collection}")

    collection = CohortGenotypeCollection.objects.create(name=name,
                                                         common_collection=common_collection,
                                                         collection_type=CohortGenotypeCollectionType.UNCOMMON,
                                                         **kwargs)

    logging.info(f"Created {collection}")
    return collection


def _get_sample_zygosity_count_sql(sample_value, zygosity):
    return f'CASE WHEN (({sample_value}) = \'{zygosity}\') THEN 1 ELSE 0 END'


def _get_left_outer_join_on_variant(partition_table):
    return f'LEFT OUTER JOIN "{partition_table}" ON ("snpdb_variant"."id" = "{partition_table}"."variant_id")'


def _get_insert_cohort_genotype_sql(cgc: CohortGenotypeCollection, common=False) -> Optional[str]:
    """ common: use common cohort genotype collection
        For old VCFs, imported before we had common filters - this can return None
        as nothing to do (everything in rare/default)
     """
    cohort = cgc.cohort
    samples = cohort.get_samples()

    zygosity_count_lists = defaultdict(list)
    column_pack_lists = defaultdict(list)
    joins = set()

    ZYGOSITY_COUNT_COLUMNS = {
        Zygosity.HOM_REF: "ref_count",
        Zygosity.HET: "het_count",
        Zygosity.HOM_ALT: "hom_count",
        Zygosity.UNKNOWN_ZYGOSITY: "unk_count",
    }

    for sample in samples:
        sample_cgc = sample.vcf.cohort.cohort_genotype_collection
        if common:
            if cc := sample_cgc.common_collection:
                sample_cgc = cc
            else:
                # No common - all in normal
                continue
        partition_table = sample_cgc.get_partition_table()
        joins.add(_get_left_outer_join_on_variant(partition_table))
        i = sample_cgc.get_sql_index_for_sample_id(sample.pk)

        for column, (is_array, empty_value) in CohortGenotype.COLUMN_IS_ARRAY_EMPTY_VALUE.items():
            sample_field = f"{partition_table}.{column}"
            if is_array:
                sample_field = f"{sample_field}[{i}]"
            else:
                sample_field = f"SUBSTRING({sample_field}, {i}, 1)"
                empty_value = Literal(empty_value).as_string()

            sample_value = f"coalesce({sample_field}, {empty_value})"
            column_pack_lists[column].append(sample_value)

            if column == "samples_zygosity":
                for zygosity in ZYGOSITY_COUNT_COLUMNS:
                    zygosity_count_lists[zygosity].append(_get_sample_zygosity_count_sql(sample_value, zygosity))

    empty_json_list = "'[]'::jsonb"
    columns = {
        "variant_id": '"snpdb_variant"."id"',
        "collection_id": f"{cgc.pk}",
        # TODO: These should be joined properly, only doing this to avoid not NULL constraint
        "format": empty_json_list,
        "info": empty_json_list,
    }

    for zygosity, c in ZYGOSITY_COUNT_COLUMNS.items():
        columns[c] = " + ".join(zygosity_count_lists[zygosity])

    for c, (is_array, _) in CohortGenotype.COLUMN_IS_ARRAY_EMPTY_VALUE.items():
        if is_array:
            columns[c] = pg_sql_array(column_pack_lists[c])
        else:
            columns[c] = " || ".join(column_pack_lists[c])

    if not joins:
        return None

    joins = "\n".join(joins)
    insert_sql = f"""
insert into {cgc.get_partition_table()}
({','.join(columns)})
SELECT DISTINCT
{','.join(columns.values())}
FROM snpdb_variant
{joins}
WHERE
({columns['ref_count']} + {columns['het_count']} + {columns['hom_count']} + {columns['unk_count']}) > 0
"""
    # For the where clause, we could simplify (if running out of max SQL limit)
    # CASE WHEN COALESCE(SUBSTRING(samples_zygosity, 2, 1), '.') IN ('R', 'E', 'O', 'U') THEN 1 ELSE 0 END AS match_2
    # Though we are already calculating the columns in the select, so probably best to leave as it
    # Doesn't seem to have performance hit

    return insert_sql


@celery.shared_task(ignore_result=False)
def cohort_genotype_task(cohort_genotype_collection_id):
    """ This takes a cohort, performs a count on it, stores it to the database,
        and then saves the stored count to the cohort object  """

    cgc = CohortGenotypeCollection.objects.get(pk=cohort_genotype_collection_id)

    # CohortGenotypeTaskVersion versions:
    # 1. Legacy - inserted to tag legacy data before we added task_version
    # 2. cohort_genotype_task - 20200319 - Split hom_count into ref_count, hom_count
    # 3. cohort_genotype_task - 20200514 - Use code from grid_sample_columns
    # 4. cohort_genotype_task - 20241125 - Handle rare/common
    NAME = "cohort_genotype_task - 20241125 - packed fields (handle rare/common)"  # Change this if the data changes!
    task_version, _ = CohortGenotypeTaskVersion.objects.get_or_create(name=NAME)

    # Do as updates as other jobs may be modifying object. Once the cohort has moved to another version this
    # build is superseded (Cohort.delete_old_counts cancels it) and mustn't set the new version's status
    cohort_version_qs = Cohort.objects.filter(pk=cgc.cohort_id, version=cgc.cohort_version)
    cohort_version_qs.update(import_status=ImportStatus.IMPORTING)

    try:
        cohort_genotype_collection_list = [
            (cgc, False)
        ]
        if cc := cgc.common_collection:
            cohort_genotype_collection_list.append((cc, True))

        for cgc, common in cohort_genotype_collection_list:
            if insert_sql := _get_insert_cohort_genotype_sql(cgc, common=common):
                logging.info("cohort_genotype_task %s/common=%s SQL:", cgc, common)
                logging.info(insert_sql)

                start = time.time()
                run_sql(insert_sql)
                end = time.time()
                logging.info("SQL took %d secs to run", end - start)
                cgc.task_version = task_version
                cgc.save()

        cohort_version_qs.update(import_status=ImportStatus.SUCCESS)
    except:
        if not cohort_version_qs.update(import_status=ImportStatus.ERROR):
            logging.info("cohort_genotype_task: %s superseded by a newer cohort version", cgc)
            return
        log_traceback()
        raise  # So it errors


@celery.shared_task
def move_clinvar_pathogenic_to_uncommon_task(genome_build_name: str):
    num_launched = launch_move_clinvar_pathogenic_to_uncommon(GenomeBuild.get_name_or_alias(genome_build_name))
    logging.info("%s: moving %d ClinVar P/LP variants to the uncommon partition", genome_build_name, num_launched)


def _move_common_genotypes_to_uncommon(common_cgc: CohortGenotypeCollection, **variant_filter) -> int:
    """ Call in a transaction, so a failure part way doesn't leave a variant's genotypes in both partitions """
    uncommon_cgc = common_cgc.uncommon
    # Not off the partition table, as an archived collection's has been dropped
    records = list(common_cgc.cohortgenotype_set.filter(**variant_filter))
    # Because they are in different partitions we can't just update them, need to re-insert and then delete old ones
    common_ids = [cg.pk for cg in records]
    for cg in records:
        cg.pk = None
        cg.collection = uncommon_cgc
    # A concurrent duplicate task may have moved them already, in which case the common rows are just removed
    bulk_create_in_partition(uncommon_cgc, CohortGenotype, "snpdb_cohortgenotype", records, ignore_conflicts=True)
    if common_ids:
        # Deleting off the base table would lock every other collection's partition (it's an inheritance parent,
        # @see library.django_utils.django_partition), which deadlocks concurrent VCF imports
        with temporary_db_table(CohortGenotype, common_cgc.get_partition_table()):
            CohortGenotype.objects.filter(pk__in=common_ids).delete()
    return len(common_ids)


@celery.shared_task(ignore_result=False)
def common_variant_classified_task(variant_id, common_filter_id):
    """ Moves a variant's genotypes to the uncommon partition, whichever of snpdb.common_variants'
        UNCOMMON_VARIANT_SOURCES exempted it """
    try:
        variant = Variant.objects.get(pk=variant_id)
        common_filter = CohortGenotypeCommonFilterVersion.objects.get(pk=common_filter_id)

        # Callers skip variants that already have a CommonVariantClassified, but it is only created once this
        # finishes, so a variant can be queued again while its first task waits - the later ones have nothing to do
        if CommonVariantClassified.objects.filter(variant=variant, common_filter=common_filter).exists():
            logging.info("common_variant_classified_task(%s, %s) already handled", variant, common_filter)
            return
        logging.info("common_variant_classified_task(%s, %s)", str(variant), str(common_filter))

        with advisory_lock(MOVE_TO_UNCOMMON_LOCK, common_filter.pk, shared=True), transaction.atomic():
            num_moved = 0
            for common_cgc in common_filter.cohortgenotypecollection_set.all():
                num_moved += _move_common_genotypes_to_uncommon(common_cgc, variant=variant)
            logging.info("Moved %d cohort genotype records", num_moved)
            CommonVariantClassified.objects.get_or_create(variant=variant, common_filter=common_filter)
    except:
        log_traceback()
        raise


def move_variants_classified_during_import(cgc: CohortGenotypeCollection) -> int:
    """ Import steps read which variants to keep out of common when they start, so can write genotypes there for one
        that common_variant_classified_task has since handled (#3083). Call once all the genotypes are written.
        Returns the number of genotypes moved """
    common_cgc = cgc.common_collection
    if common_cgc is None:
        return 0

    # A task already running may have looked in this collection before the genotypes were written, so wait for it to
    # record its variant. One that starts after this will find them itself
    with advisory_lock(MOVE_TO_UNCOMMON_LOCK, common_cgc.common_filter_id):
        pass

    with transaction.atomic():
        num_moved = _move_common_genotypes_to_uncommon(
            common_cgc, variant__commonvariantclassified__common_filter=common_cgc.common_filter_id)
    if num_moved:
        logging.info("%s: moved %d genotypes of variants classified during import to uncommon", cgc, num_moved)
    return num_moved
