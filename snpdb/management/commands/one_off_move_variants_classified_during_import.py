"""
Moves genotypes that VCF imports wrote to the common partition for a variant that was classified, or became P/LP in
ClinVar, while they were running (#3083). Imports check for these as they finish from now on; this catches up on the
VCFs already imported.

Custom cohorts are left alone: a variant can have a row in both of their partitions, holding different samples'
genotypes, so moving one could lose the other (#3085).

Safe to run again. --dry-run lists what would be moved.
Registered as a deploy-time ManualOperation (snpdb/migrations/0027_one_off_move_variants_classified_during_import.py).
"""
from django.core.management.base import BaseCommand

from snpdb.enums import CohortGenotypeCollectionType
from snpdb.models import CohortGenotypeCollection
from snpdb.tasks.cohort_genotype_tasks import move_variants_classified_during_import


class Command(BaseCommand):
    help = "Move genotypes of variants classified or P/LP in ClinVar that a running VCF import left in common partitions"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="Report what would be moved, change nothing")

    def handle(self, *args, **options):
        dry_run = options["dry_run"]
        num_vcfs = 0
        total = 0
        common_cgcs = CohortGenotypeCollection.objects.filter(collection_type=CohortGenotypeCollectionType.COMMON,
                                                              cohort__vcf__isnull=False)
        for common_cgc in common_cgcs.select_related("cohort", "uncommon").order_by("pk"):
            if dry_run:
                num_genotypes = common_cgc.cohortgenotype_set.filter(
                    variant__commonvariantclassified__common_filter=common_cgc.common_filter_id).count()
            else:
                num_genotypes = move_variants_classified_during_import(common_cgc.uncommon)
            if num_genotypes:
                self.stdout.write(f"VCF {common_cgc.cohort.vcf_id}: {num_genotypes} genotypes")
                num_vcfs += 1
                total += num_genotypes
        self.stdout.write(f"{total} genotypes in {num_vcfs} VCFs {'to move (dry run)' if dry_run else 'moved'}")
