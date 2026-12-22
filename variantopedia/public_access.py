"""
What a visitor without a login may be shown (#3038): the one entry point public pages (`public_page` views, #1360)
get their data through, so the rules live here rather than in each view.

1. Shared objects: only what is shared with the `public` group - the "Anyone on the internet (no login)" level - is
   shown. `public_samples`, and `public_classifications` (published at ShareLevel.PUBLIC, the same outward share
   that gates ClinVar export, MatchMaker Exchange and Beacon).
2. Annotation: only the columns whose sources' licences allow it (`annotation/source_terms.py`) -
   `public_annotation_columns`, and `withhold_annotation` blanks the rest on an annotation about to be shown.
3. Signals from private samples: counts are only over public samples (`public_observations`); an aggregate over
   every sample goes through `reportable_count`, Beacon's small-count floor. Every variant has a public page: one
   only in private samples shows no calls, the same as one in no samples.
"""
from collections.abc import Callable
from dataclasses import dataclass
from typing import Optional

from django.conf import settings
from django.contrib.auth.models import AnonymousUser
from django.db.models import Exists, OuterRef, QuerySet

from annotation.column_sources import anonymous_display_columns
from annotation.models import AnnotationVersion, ClinVar, VariantAnnotationVersion
from annotation.models.models import AbstractVariantAnnotation
from classification.enums import ShareLevel
from classification.models.classification import ClassificationModification
from snpdb.models import GenomeBuild, Sample, Variant, VariantAllele, VariantGridColumn
from snpdb.variant_sample_information import VariantZygosityCounts


def public_samples() -> QuerySet[Sample]:
    return Sample.filter_for_user(AnonymousUser())


def public_classifications() -> QuerySet[ClassificationModification]:
    """ Latest published, non-withdrawn, ShareLevel.PUBLIC modifications """
    return ClassificationModification.objects.filter(is_last_published=True, share_level=ShareLevel.PUBLIC.value,
                                                     classification__withdrawn=False)


def public_gene_variants(variant_qs: QuerySet[Variant], annotation_version: AnnotationVersion,
                         clinvar: bool = True) -> QuerySet[Variant]:
    """ The variants a visitor may be told of: those in ClinVar or with a public classification. Listing one for being
        in a sample, privately classified or tagged would give that away """
    allele_ids = public_classifications().filter(classification__allele__isnull=False).values("classification__allele")
    q = Exists(VariantAllele.objects.filter(variant=OuterRef("pk"), genome_build=annotation_version.genome_build,
                                            allele__in=allele_ids))
    if clinvar and annotation_version.clinvar_version:
        q |= Exists(ClinVar.objects.filter(variant=OuterRef("pk"), version=annotation_version.clinvar_version))
    return variant_qs.filter(q)


def public_annotation_columns(variant_annotation_version: VariantAnnotationVersion) -> frozenset[str]:
    anonymous_columns = anonymous_display_columns(variant_annotation_version.genome_build)
    return variant_annotation_version.visible_columns & anonymous_columns


# VariantAnnotation / VariantTranscriptAnnotation fields that say which record this is, or are computed here from the
# transcript, rather than data from a source with terms of its own
_ANNOTATION_RECORD_FIELDS = frozenset({
    "id", "version", "variant", "annotation_run", "gene", "transcript", "transcript_version", "vep_skipped_reason",
    "hgvs_g", "hgvs_c", "hgvs_p", "symbol", "canonical", "consequence", "impact",
})
_VARIANT_ANNOTATION_PATH = "variantannotation__"


def _public_annotation_fields(genome_build: GenomeBuild) -> frozenset[str]:
    columns = VariantGridColumn.objects.filter(pk__in=anonymous_display_columns(genome_build),
                                               variant_column__startswith=_VARIANT_ANNOTATION_PATH)
    paths = columns.values_list("variant_column", flat=True)
    return frozenset(path.removeprefix(_VARIANT_ANNOTATION_PATH) for path in paths) | _ANNOTATION_RECORD_FIELDS


def withhold_annotation(genome_build: GenomeBuild) -> Callable[[AbstractVariantAnnotation], None]:
    """ A function that blanks, in memory, every field of an annotation a visitor may not see. A field no column
        describes is blanked too, so a new one stays hidden until its source's terms are recorded """
    public_fields = _public_annotation_fields(genome_build)

    def withhold(annotation: AbstractVariantAnnotation):
        for field in annotation._meta.concrete_fields:
            if field.name not in public_fields:
                setattr(annotation, field.attname, None)
    return withhold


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

