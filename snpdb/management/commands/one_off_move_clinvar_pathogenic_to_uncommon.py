"""
Moves the genotypes of common variants that are P/LP in ClinVar out of the common partitions, so a rare filter can keep
them (#2814). ClinVar imports do this from now on; this catches up on the versions already imported - all of them, as an
analysis uses the ClinVar version it was created with.

Each variant is moved by a celery task, which records it, so running this again only launches what isn't done yet.
--dry-run lists what would be launched.
Registered as a deploy-time ManualOperation (snpdb/migrations/0026_one_off_move_clinvar_pathogenic_to_uncommon.py).
"""
from django.core.management.base import BaseCommand

from annotation.common_variants import get_clinvar_pathogenic_high_frequency_variants_qs
from annotation.models.models_clinvar import ClinVarVersion
from snpdb.common_variants import launch_move_to_uncommon_tasks
from snpdb.models import CohortGenotypeCommonFilterVersion, Variant


class Command(BaseCommand):
    help = "Move genotypes of ClinVar P/LP variants from the common to the uncommon partitions"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="Report what would be moved, change nothing")

    def handle(self, *args, **options):
        dry_run = options["dry_run"]
        for common_filter in CohortGenotypeCommonFilterVersion.objects.order_by("pk"):
            variant_ids = set()
            for clinvar_version in ClinVarVersion.objects.filter(genome_build=common_filter.genome_build,
                                                                 import_finished__isnull=False,
                                                                 data_archived_date__isnull=True):
                variant_qs = get_clinvar_pathogenic_high_frequency_variants_qs(common_filter, clinvar_version)
                variant_ids.update(variant_qs.values_list("pk", flat=True))

            variant_qs = Variant.objects.filter(pk__in=variant_ids)
            if dry_run:
                num_variants = variant_qs.exclude(commonvariantclassified__common_filter=common_filter).count()
            else:
                num_variants = launch_move_to_uncommon_tasks(common_filter, variant_qs)
            self.stdout.write(f"{common_filter.genome_build} {common_filter}: {len(variant_ids)} common ClinVar P/LP "
                              f"variants, {num_variants} {'to move (dry run)' if dry_run else 'move tasks launched'}")
