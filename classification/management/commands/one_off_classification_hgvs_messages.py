"""
Rewrites classifications whose c.HGVS / g.HGVS evidence holds the message annotation used to store in place of an
HGVS ("HGVS not calculated due to length", "Error creating HGVS"), copied in by autopopulate before symbolic
DEL/DUP/INV had an HGVS (#1571) and before annotation stopped storing messages (#3002). #3009.
c.HGVS holds it with its spaces tidied away ("HGVSnotcalculatedduetolength"), as every c.HGVS is saved.

A record's variant is read from its variant_coordinate evidence, not its allele info: the allele info is keyed on
the message, so every such record in a build shares one, matched to a single variant. Where that variant has an
HGVS, the message is replaced by the calculated g.HGVS (and c.HGVS on the record's transcript), the allele info is
re-keyed on it as a new record from the variant would be, and the record is published at its share level so exports
and syncs carry the change. A record with unpublished edits is fixed but left for its lab to publish. A variant with
no HGVS (<CNV>, <INS>) is listed for its lab to withdraw.
An external lab's record is a downloaded copy: it is fixed at its source and arrives with the next download.
Registered as a deploy-time ManualOperation (classification/migrations/0016_classification_hgvs_messages.py).
"""
from typing import Optional

from django.conf import settings
from django.core.management.base import BaseCommand
from django.db.models import Q, QuerySet

from classification.autopopulate_evidence_keys.autopopulate_evidence_keys import (
    link_allele_info_to_variant,
)
from classification.enums import SpecialEKeys, SubmissionSource
from classification.models.classification import Classification
from classification.models.classification_variant_info_models import tidy_hgvs_whitespace
from genes.hgvs.hgvs_matcher import HGVSMatcher
from library.guardian_utils import admin_bot
from snpdb.models.models_variant import Variant

ANNOTATION_MESSAGES = ("HGVS not calculated due to length", "Error creating HGVS")
HGVS_MESSAGES = ANNOTATION_MESSAGES + tuple(tidy_hgvs_whitespace(message) for message in ANNOTATION_MESSAGES)


def classifications_with_hgvs_messages() -> QuerySet[Classification]:
    return Classification.objects.filter(
        Q(evidence__c_hgvs__value__in=HGVS_MESSAGES) | Q(evidence__g_hgvs__value__in=HGVS_MESSAGES),
        lab__external=False, withdrawn=False).order_by("pk")


def recorded_variant(classification: Classification) -> Optional[Variant]:
    """ The variant the record was created from, as autopopulate recorded it """
    if variant_string := classification.get(SpecialEKeys.VARIANT_COORDINATE):
        return Variant.get_from_string(variant_string, classification.get_genome_build())
    return None


def hgvs_patch(classification: Classification, variant: Variant) -> dict[str, Optional[str]]:
    """ The calculated HGVS for each of c.HGVS / g.HGVS that holds a message. A c.HGVS that can't be made on the
        record's transcript is cleared, leaving the record keyed on its g.HGVS """
    hgvs_matcher = HGVSMatcher.instance(classification.get_genome_build())
    patch = {}
    if classification.get(SpecialEKeys.G_HGVS) in HGVS_MESSAGES:
        patch[SpecialEKeys.G_HGVS] = hgvs_matcher.variant_to_g_hgvs(variant)
    if classification.get(SpecialEKeys.C_HGVS) in HGVS_MESSAGES:
        c_hgvs = None
        if transcript := classification.transcript:
            if c_hgvs_parts := hgvs_matcher.variant_to_c_hgvs_parts(variant, transcript):
                c_hgvs = c_hgvs_parts.full_hgvs
        patch[SpecialEKeys.C_HGVS] = c_hgvs
    return patch


def fix_classification_hgvs(classification: Classification, variant: Variant, patch: dict[str, Optional[str]]) -> bool:
    """ :returns whether the fix was published """
    user = admin_bot()
    publish = not classification.has_outstanding_changes()
    classification.patch_value(patch, user=user, source=SubmissionSource.VARIANT_GRID, save=True)
    classification.variant = variant
    link_allele_info_to_variant(classification, classification.get_genome_build(),
                                force_allele_info_update_check=True)
    if publish:
        classification.publish_latest(user)
    return publish


class Command(BaseCommand):
    help = "Replace annotation messages stored as a classification's c./g.HGVS with the variant's HGVS (#3009)"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="List what would change, change nothing")

    def handle(self, *args, **options):
        dry_run = options["dry_run"]
        if dry_run:
            self.stdout.write("DRY RUN - nothing will be changed")

        for classification in classifications_with_hgvs_messages():
            description = f"{classification.pk} ({classification.lab})"
            variant = recorded_variant(classification)
            if variant is None:
                self.stdout.write(f"{description}: no variant recorded - left as is")
                continue
            if skip_reason := variant.coordinate.hgvs_skip_reason(
                    settings.HGVS_MAX_SEQUENCE_LENGTH_REPRESENTATIVE_TRANSCRIPT):
                self.stdout.write(f"{description}: {variant} - {skip_reason}, left as is for its lab to withdraw")
                continue

            patch = hgvs_patch(classification, variant)
            changes = ", ".join(f"{key}={value}" for key, value in patch.items())
            if dry_run:
                self.stdout.write(f"{description}: {variant} - would set {changes}")
            elif fix_classification_hgvs(classification, variant, patch):
                self.stdout.write(f"{description}: {variant} - set {changes} and published")
            else:
                self.stdout.write(f"{description}: {variant} - set {changes}, has unpublished edits for its lab "
                                  "to publish")
