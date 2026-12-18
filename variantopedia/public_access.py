"""
What a visitor without a login may be shown (#3038): the one entry point public pages (`public_page` views, #1360)
get their data through, so the rules live here rather than in each view.

1. Shared objects: only what is shared with the `public` group - the "Anyone on the internet (no login)" level - is
   shown. `public_samples`, and `public_classifications` (published at ShareLevel.PUBLIC, the same outward share
   that gates ClinVar export, MatchMaker Exchange and Beacon).
2. Annotation: only the columns whose sources' licences allow it (`annotation/source_terms.py`) -
   `public_annotation_columns`.
3. Signals from private samples: counts are only over public samples (`public_observations`); an aggregate over
   every sample goes through `reportable_count`, Beacon's small-count floor. A variant has a public page only if it
   has public content (`variant_has_public_content`), and `get_public_variant_or_404` answers "no such variant" and
   "exists, private only" with the same 404.
"""
from dataclasses import dataclass
from typing import Optional

from django.conf import settings
from django.contrib.auth.models import AnonymousUser
from django.db.models import Q, QuerySet
from django.http import Http404

from annotation.column_sources import anonymous_display_columns
from annotation.models import ClinVar, VariantAnnotationVersion
from classification.enums import ShareLevel
from classification.models.classification import ClassificationModification
from snpdb.models import Sample, Variant
from snpdb.variant_sample_information import VariantZygosityCounts


def public_samples() -> QuerySet[Sample]:
    return Sample.filter_for_user(AnonymousUser())


def public_classifications() -> QuerySet[ClassificationModification]:
    """ Latest published, non-withdrawn, ShareLevel.PUBLIC modifications """
    return ClassificationModification.objects.filter(is_last_published=True, share_level=ShareLevel.PUBLIC.value,
                                                     classification__withdrawn=False)


def public_annotation_columns(variant_annotation_version: VariantAnnotationVersion) -> frozenset[str]:
    anonymous_columns = anonymous_display_columns(variant_annotation_version.genome_build)
    return variant_annotation_version.visible_columns & anonymous_columns


@dataclass(frozen=True)
class PublicObservations:
    """ Calls of a variant in public samples """
    het: int
    hom_alt: int

    @property
    def alt(self) -> int:
        return self.het + self.hom_alt


def public_observations(variant: Variant) -> PublicObservations:
    counts = VariantZygosityCounts(AnonymousUser(), variant, max_rows=0)
    return PublicObservations(het=counts.num_visible_het, hom_alt=counts.num_visible_hom_alt)


def reportable_count(count: int) -> Optional[int]:
    """ A count over every sample, private ones included: None where it is small enough to point at individuals """
    if 0 < count < settings.BEACON_MIN_REPORTABLE_COUNT:
        return None
    return count


def variant_has_public_content(variant: Variant) -> bool:
    """ A ClinVar record, a public classification, or a call in a public sample. Most variant rows exist because a
        sample with them was uploaded, so a row alone says nothing public """
    clinvar_q = Q(variant=variant)
    if allele := variant.allele:
        clinvar_q |= Q(variant__variantallele__allele=allele)
        if public_classifications().filter(classification__allele=allele).exists():
            return True
    if ClinVar.objects.filter(clinvar_q).exists():
        return True
    return public_observations(variant).alt > 0


def get_public_variant_or_404(variant_id: int) -> Variant:
    if variant := Variant.objects.filter(pk=variant_id).first():
        if variant_has_public_content(variant):
            return variant
    raise Http404("No variant found")
