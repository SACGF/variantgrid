"""
Strips the retired `pubmed_search_terms` evidence key from Classification.evidence (#2570). The key was switched off a
week after it was added, so stored values are almost all blank fields locked by Shariant uploads ({"immutable": "api"}).
A record with a value, note or explain is listed and left as is rather than losing it.
Registered as a deploy-time ManualOperation (classification/migrations/0017_remove_pubmed_search_terms.py).
"""
from functools import reduce
from operator import or_

from django.core.management.base import BaseCommand
from django.db.models import F, Func, JSONField, Q, QuerySet, Value
from django.db.models.fields.json import KT

from classification.models.classification import Classification

PUBMED_SEARCH_TERMS = "pubmed_search_terms"
CONTENT_ATTRIBUTES = ("value", "note", "explain")


def classifications_with_key() -> QuerySet[Classification]:
    return Classification.objects.filter(evidence__has_key=PUBMED_SEARCH_TERMS)


def classifications_with_content() -> QuerySet[Classification]:
    attributes = {f"pst_{attr}": KT(f"evidence__{PUBMED_SEARCH_TERMS}__{attr}") for attr in CONTENT_ATTRIBUTES}
    # "> ''" is neither null nor blank
    has_content_q = reduce(or_, (Q(**{f"{alias}__gt": ""}) for alias in attributes))
    return classifications_with_key().alias(**attributes).filter(has_content_q)


class Command(BaseCommand):
    help = f"Remove the blank '{PUBMED_SEARCH_TERMS}' evidence field from classifications (#2570)"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="Report what would change, change nothing")

    def handle(self, *args, **options):
        dry_run = options["dry_run"]
        with_content_qs = classifications_with_content().order_by("pk")
        for classification in with_content_qs.select_related("lab"):
            self.stdout.write(f"{classification.pk} ({classification.lab.group_name}/{classification.lab_record_id}) has "
                              f"{PUBMED_SEARCH_TERMS} {classification.evidence[PUBMED_SEARCH_TERMS]} - left as is")
        if num_with_content := with_content_qs.count():
            self.stdout.write(f"{num_with_content} classifications have {PUBMED_SEARCH_TERMS} content and need manual "
                              "attention (listed above)")

        blank_qs = classifications_with_key().exclude(pk__in=with_content_qs.values("pk"))
        if dry_run:
            self.stdout.write(f"DRY RUN - would remove {PUBMED_SEARCH_TERMS} from {blank_qs.count()} classifications")
            return
        # Not through patch_value: a removed key isn't a change to the record, so no modification or re-publish
        without_key = Func(F("evidence"), Value(PUBMED_SEARCH_TERMS), arg_joiner=" - ", template="(%(expressions)s)",
                           output_field=JSONField())
        num_removed = blank_qs.update(evidence=without_key)
        self.stdout.write(f"Removed {PUBMED_SEARCH_TERMS} from {num_removed} classifications")
