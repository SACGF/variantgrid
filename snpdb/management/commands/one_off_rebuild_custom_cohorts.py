"""
Rebuilds custom cohorts - those with their own genotypes, merged from several VCFs - that were built by an earlier
version of cohort_genotype_task, which could split a common variant's genotypes over two rows or lose them (#3085).
Analyses with a node that reads a rebuilt cohort are reloaded, as their counts came from the old rows.

A cohort whose VCFs aren't all available (archived, or being re-imported) keeps the genotypes it has and is reported.
Builds here rather than via celery, as the upgrader runs this before the workers are restarted with the new code.

Safe to run again, as rebuilt cohorts are skipped. --dry-run lists what would be rebuilt.
Registered as a deploy-time ManualOperation (snpdb/migrations/0028_one_off_rebuild_custom_cohorts.py).
"""
from django.core.exceptions import ObjectDoesNotExist
from django.core.management.base import BaseCommand, CommandError
from django.db.models import F, Q, QuerySet

from analysis.models import AnalysisNode
from analysis.models.nodes.node_utils import reload_analysis_nodes
from library.django_utils.data_archive_mixin import DataArchivedError
from snpdb.enums import CohortGenotypeCollectionType, ImportStatus
from snpdb.models import Cohort, CohortGenotypeCollection
from snpdb.tasks.cohort_genotype_tasks import (
    COHORT_GENOTYPE_TASK_VERSION,
    create_cohort_genotype_and_launch_task,
)


def get_cohorts_built_by_earlier_version() -> QuerySet[Cohort]:
    old_cgcs = CohortGenotypeCollection.objects.filter(
        collection_type=CohortGenotypeCollectionType.UNCOMMON, cohort_version=F("cohort__version"),
        cohort__vcf__isnull=True, cohort__parent_cohort__isnull=True,
    ).exclude(task_version__name=COHORT_GENOTYPE_TASK_VERSION)
    return Cohort.objects.filter(pk__in=old_cgcs.values("cohort_id")).order_by("pk")


def has_all_source_genotypes(cohort: Cohort) -> bool:
    for sample in cohort.get_samples().select_related("vcf"):
        if sample.vcf.import_status != ImportStatus.SUCCESS:
            return False
        try:
            _ = sample.vcf.cohort.cohort_genotype_collection
        except (DataArchivedError, ObjectDoesNotExist):
            return False
    return True


def rebuild_cohort(cohort: Cohort) -> bool:
    # Deleting an uncommon collection deletes its common one
    for cgc in cohort.cohortgenotypecollection_set.filter(collection_type=CohortGenotypeCollectionType.UNCOMMON):
        cgc.delete()
    cohort.set_sample_order_packed_indexes()
    create_cohort_genotype_and_launch_task(cohort, run_async=False)
    cohort.refresh_from_db()
    return cohort.import_status == ImportStatus.SUCCESS


def get_analysis_ids_reading_cohort(cohort: Cohort) -> list[int]:
    q = Q(cohortnode__cohort=cohort)
    for family in ("duo", "trio", "quad", "pedigree"):
        q |= Q(**{f"{family}node__{family}__cohort": cohort})
    return sorted(set(AnalysisNode.objects.filter(q).values_list("analysis_id", flat=True)))


class Command(BaseCommand):
    help = "Rebuild custom cohorts whose genotypes were merged by an earlier version of cohort_genotype_task"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="Report what would be rebuilt, change nothing")

    def handle(self, *args, **options):
        failed_cohort_ids = []
        for cohort in get_cohorts_built_by_earlier_version():
            description = f"Cohort {cohort.pk} ({cohort.sample_count} samples)"
            if not has_all_source_genotypes(cohort):
                self.stdout.write(f"{description}: left as is, a VCF's genotypes aren't available")
                continue
            analysis_ids = get_analysis_ids_reading_cohort(cohort)
            if options["dry_run"]:
                self.stdout.write(f"{description}: to rebuild, then reload {len(analysis_ids)} analyses (dry run)")
                continue
            if not rebuild_cohort(cohort):
                self.stderr.write(f"{description}: rebuild failed")
                failed_cohort_ids.append(cohort.pk)
                continue
            for analysis_id in analysis_ids:
                reload_analysis_nodes(analysis_id)
            self.stdout.write(f"{description}: rebuilt, reloaded {len(analysis_ids)} analyses")

        if failed_cohort_ids:
            raise CommandError(f"Rebuild failed for cohorts {failed_cohort_ids} - run again to retry them")
