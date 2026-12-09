"""
Clears the messages annotation used to store where an HGVS couldn't be calculated (#3002): hgvs_c / hgvs_g holding
"HGVS not calculated due to length" or "Error creating HGVS" become NULL, as annotation now leaves them, in every
VariantAnnotationVersion's VariantAnnotation and VariantTranscriptAnnotation rows. --dry-run counts what would change.

Only STRUCTURAL_VARIANT runs wrote these: VEP supplies the HGVS for STANDARD runs, and too long only applied past
HGVS_MAX_SEQUENCE_LENGTH_REPRESENTATIVE_TRANSCRIPT, far beyond the SV cut-off. So the rows are found through the
indexed annotation_run_id of the version's SV runs rather than a scan of the whole partition, one UPDATE (its own
transaction) per run and field - so it can be interrupted and re-run.
Registered as a deploy-time ManualOperation (annotation/migrations/0023_null_hgvs_messages.py).
"""
from collections import Counter

from django.core.management.base import BaseCommand

from annotation.enums.annotation_enums import VariantAnnotationPipelineType
from annotation.models.models import VariantAnnotation, VariantTranscriptAnnotation
from annotation.models.models_annotation_run import AnnotationRun
from annotation.models.models_version import VariantAnnotationVersion

STORED_MESSAGES = ("HGVS not calculated due to length", "Error creating HGVS")
MODEL_HGVS_FIELDS = [(VariantAnnotation, ("hgvs_c", "hgvs_g")), (VariantTranscriptAnnotation, ("hgvs_c",))]


def null_hgvs_messages(vav: VariantAnnotationVersion, dry_run: bool) -> Counter:
    """ Rows cleared (or, for a dry run, holding a message) per "Model.field" """
    sv_run_ids = AnnotationRun.objects.filter(
        annotation_range_lock__version=vav,
        pipeline_type=VariantAnnotationPipelineType.STRUCTURAL_VARIANT).values_list("pk", flat=True)
    cleared = Counter()
    # One run per query: given all of a version's SV runs at once, the planner counts them as half the
    # partition (a run's rows are mostly STANDARD) and seq scans it
    for annotation_run_id in sv_run_ids:
        for model, hgvs_fields in MODEL_HGVS_FIELDS:
            run_qs = model.objects.filter(version=vav, annotation_run_id=annotation_run_id)
            for hgvs_field in hgvs_fields:
                message_qs = run_qs.filter(**{f"{hgvs_field}__in": STORED_MESSAGES})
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

    def handle(self, *args, **options):
        dry_run = options["dry_run"]
        if dry_run:
            self.stdout.write("DRY RUN - nothing will be changed")
        for vav in VariantAnnotationVersion.objects.order_by("pk"):
            cleared = null_hgvs_messages(vav, dry_run)
            summary = ", ".join(f"{name}: {num_rows}" for name, num_rows in sorted(cleared.items()) if num_rows)
            self.stdout.write(f"{vav}: {summary or 'no stored messages'}")
