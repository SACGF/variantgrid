"""
Retries the allele merges refused because both alleles had a ClinGen Allele (#2954).

ClinGen has 2 IDs for one change where it places a build's copy on an alt/patch contig or a paralog, so a liftover
that landed on the other allele's variant left the two halves on separate alleles. Allele.merge now only refuses
alleles with different variants in the same build, so each refused pair in AlleleMergeLog is merged again, into the
lower pk as liftover does. Pairs it still refuses are reported and left alone. --dry-run lists what would happen.
Registered as a deploy-time ManualOperation (snpdb/migrations/0024_one_off_retry_refused_allele_merges.py).
"""
from django.core.management.base import BaseCommand

from snpdb.models import Allele, AlleleMergeLog

REFUSED_FOR_CLINGEN_MESSAGE = "both have ClinGen Alleles"


def _refused_allele_pairs() -> dict[tuple[int, int], str]:
    """ (lower allele pk, higher allele pk) -> the linking tool that found them to be the same """
    qs = AlleleMergeLog.objects.filter(success=False, message__contains=REFUSED_FOR_CLINGEN_MESSAGE).order_by("pk")
    pairs = {}
    for old_allele_id, new_allele_id, tool in qs.values_list("old_allele_id", "new_allele_id", "allele_linking_tool"):
        pairs[tuple(sorted((old_allele_id, new_allele_id)))] = tool
    return pairs


class Command(BaseCommand):
    help = "Retry allele merges that were refused because both alleles had a ClinGen Allele"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="Report what would merge, change nothing")

    def handle(self, *args, **options):
        dry_run = options["dry_run"]
        merged = 0
        refused = 0
        for (keep_id, other_id), allele_linking_tool in sorted(_refused_allele_pairs().items()):
            keep_allele = Allele.objects.get(pk=keep_id)
            other_allele = Allele.objects.get(pk=other_id)
            description = f"{other_allele} into {keep_allele}"
            if not (keep_allele.variantallele_set.exists() and other_allele.variantallele_set.exists()):
                self.stdout.write(f"{description}: one has no variants - nothing to merge")
                continue
            if conflicting_builds := keep_allele.builds_with_different_variants(other_allele):
                refused += 1
                self.stdout.write(f"{description}: different variants in {', '.join(conflicting_builds)} - left both")
                continue
            if not dry_run:
                keep_allele.merge(allele_linking_tool, other_allele)
            merged += 1
            self.stdout.write(f"{description}: merged{' (dry run)' if dry_run else ''}")

        self.stdout.write(f"{merged} merged{' (dry run)' if dry_run else ''}, {refused} still refused")
