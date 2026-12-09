"""
Clears the messages annotation used to store where an HGVS couldn't be calculated (#3002): hgvs_c / hgvs_g holding
"HGVS not calculated due to length" or "Error creating HGVS" become NULL, as annotation now leaves them, in every
VariantAnnotationVersion's VariantAnnotation and VariantTranscriptAnnotation rows. Works through each version in
pk ranges of --batch-size, one UPDATE (its own transaction) per range, writing only the rows that hold a message -
so it can be interrupted and re-run. --dry-run counts what would change.
Registered as a deploy-time ManualOperation (annotation/migrations/0023_null_hgvs_messages.py).
"""
from collections import Counter
from collections.abc import Iterator

from django.core.management.base import BaseCommand
from django.db.models import Max, Min, QuerySet

from annotation.models.models import VariantAnnotation, VariantTranscriptAnnotation
from annotation.models.models_version import VariantAnnotationVersion

STORED_MESSAGES = ("HGVS not calculated due to length", "Error creating HGVS")
MODEL_HGVS_FIELDS = [(VariantAnnotation, ("hgvs_c", "hgvs_g")), (VariantTranscriptAnnotation, ("hgvs_c",))]
DEFAULT_BATCH_SIZE = 1_000_000


def _pk_ranges(qs: QuerySet, batch_size: int) -> Iterator[tuple[int, int]]:
    bounds = qs.aggregate(min_pk=Min("pk"), max_pk=Max("pk"))
    if bounds["min_pk"] is None:
        return
    for start in range(bounds["min_pk"], bounds["max_pk"] + 1, batch_size):
        yield start, start + batch_size


def null_hgvs_messages(vav: VariantAnnotationVersion, dry_run: bool, batch_size: int) -> Counter:
    """ Rows cleared (or, for a dry run, holding a message) per "Model.field" """
    cleared = Counter()
    for model, hgvs_fields in MODEL_HGVS_FIELDS:
        version_qs = model.objects.filter(version=vav)
        for start, end in _pk_ranges(version_qs, batch_size):
            batch_qs = version_qs.filter(pk__gte=start, pk__lt=end)
            for hgvs_field in hgvs_fields:
                message_qs = batch_qs.filter(**{f"{hgvs_field}__in": STORED_MESSAGES})
                if dry_run:
                    num_rows = message_qs.count()
                else:
                    num_rows = message_qs.update(**{hgvs_field: None})
                cleared[f"{model.__name__}.{hgvs_field}"] += num_rows
    return cleared


class Command(BaseCommand):
    help = "Set hgvs_c / hgvs_g to NULL where annotation stored a message instead of an HGVS (#3002)"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="Count the rows, change nothing")
        parser.add_argument('--batch-size', type=int, default=DEFAULT_BATCH_SIZE,
                            help="Annotation pks per UPDATE (default: %(default)s)")

    def handle(self, *args, **options):
        dry_run = options["dry_run"]
        if dry_run:
            self.stdout.write("DRY RUN - nothing will be changed")
        for vav in VariantAnnotationVersion.objects.order_by("pk"):
            cleared = null_hgvs_messages(vav, dry_run, options["batch_size"])
            summary = ", ".join(f"{name}: {num_rows}" for name, num_rows in sorted(cleared.items()) if num_rows)
            self.stdout.write(f"{vav}: {summary or 'no stored messages'}")
