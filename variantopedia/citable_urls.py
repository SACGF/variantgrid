"""
The URLs of public gene and variant pages that are fit to be written in a paper (#3045). A gene symbol's is
its page's own URL. A variant's is /variant/<build>/<name>, where the name is an HGVS, "chrom-pos-ref-alt" or a ClinGen
allele ID, as database pks mean nothing outside a deployment.

Entry points: gene_path and canonical_variant_path (the one URL a page declares as canonical, and the public pages hot
set lists), and resolve_variant (the variant any accepted name is for). Views: variantopedia/views_citable.py.

An allele has one canonical URL: its canonical c.HGVS in the first of CANONICAL_BUILDS that has it, else its g.HGVS, else
its ClinGen allele ID, else the pk URL. A name is only used if it resolves back to the variant. Resolving uses what is
loaded: it asks no other server and creates nothing, as anyone can request any name.
"""
import re
from collections.abc import Iterable
from typing import Optional

from django.urls import reverse

from annotation.canonical_annotation import get_canonical_transcript_annotation
from annotation.models import VariantAnnotation
from genes.hgvs import HGVSException, HGVSMatcher
from genes.models import NoTranscript, TranscriptVersion
from genes.transcripts_utils import get_refseq_type
from snpdb.models import Allele, ClinGenAllele, GenomeBuild, Variant
from snpdb.models.models_variant import VariantCoordinate
from snpdb.variant_coordinate_search import get_results_from_variant_coordinate

CANONICAL_BUILDS = ("GRCh38", "GRCh37")
# Beyond this an HGVS spells out inserted sequence, and is no use to a reader
MAX_CANONICAL_NAME_LENGTH = 100
MAX_NAME_LENGTH = 1000
# "7-117509123-G-A", without the spaces search allows (VARIANT_GNOMAD_PATTERN): anyone can send these any text
COORDINATE_PATTERN = re.compile(r"(\w{1,20})-(\d{1,12})-([GATC]+)-([GATC]+)", re.IGNORECASE)


def gene_path(gene_symbol: str) -> str:
    return reverse("view_gene_symbol", kwargs={"gene_symbol": gene_symbol})


def variant_path(genome_build: GenomeBuild, name: str) -> str:
    return reverse("citable_variant", kwargs={"genome_build_name": genome_build.name, "name": name})


def builds_in_canonical_order() -> list[GenomeBuild]:
    def order(genome_build: GenomeBuild):
        name = genome_build.name
        return CANONICAL_BUILDS.index(name) if name in CANONICAL_BUILDS else len(CANONICAL_BUILDS), name
    return sorted(GenomeBuild.builds_with_annotation().filter(annotationversion__isnull=False).distinct(), key=order)


def _hgvs_coordinate(genome_build: GenomeBuild, hgvs_string: str) -> Optional[VariantCoordinate]:
    matcher = HGVSMatcher.local_instance(genome_build)
    hgvs_string, _ = matcher.clean_hgvs(hgvs_string)
    accession = matcher.get_transcript_accession(hgvs_string)
    if accession and get_refseq_type(accession) != "genomic":
        # The matcher asks RefSeq / Ensembl whether a transcript we don't have is real
        transcript_id, _ = TranscriptVersion.get_transcript_id_and_version(accession)
        if not TranscriptVersion.objects.filter(transcript_id=transcript_id, genome_build=genome_build).exists():
            return None
    return matcher.get_variant_coordinate(hgvs_string)


def get_coordinate(genome_build: GenomeBuild, name: str) -> Optional[VariantCoordinate]:
    """ None if the name isn't an HGVS or "chrom-pos-ref-alt" that can be placed on the build """
    if len(name) > MAX_NAME_LENGTH:
        return None
    try:
        if match := COORDINATE_PATTERN.fullmatch(name):
            return VariantCoordinate.from_variant_match(match, genome_build)
        if ":" in name:
            return _hgvs_coordinate(genome_build, name)
    except (ValueError, KeyError, NotImplementedError, NoTranscript, HGVSException):
        pass
    return None


def resolve_variant(genome_build: GenomeBuild, name: str) -> Optional[Variant]:
    if ClinGenAllele.looks_like_id(name):
        clingen_allele_id = ClinGenAllele.get_id_from_code(name)
        allele = Allele.objects.filter(clingen_allele_id=clingen_allele_id).first()
        return allele.variant_for_build_optional(genome_build) if allele else None
    if variant_coordinate := get_coordinate(genome_build, name):
        variant_qs = Variant.objects.filter(Variant.get_contigs_q(genome_build))
        return get_results_from_variant_coordinate(genome_build, variant_qs, variant_coordinate).first()
    return None


def _names(variant: Variant, genome_build: GenomeBuild) -> Iterable[Optional[str]]:
    if canonical := get_canonical_transcript_annotation(variant, genome_build):
        yield canonical.hgvs_c
    yield VariantAnnotation.get_hgvs_g(variant)
    if (allele := variant.allele) and allele.clingen_allele_id:
        yield str(allele.clingen_allele)


def _canonical_name(variant: Variant, genome_build: GenomeBuild) -> Optional[str]:
    for name in _names(variant, genome_build):
        if name and len(name) <= MAX_CANONICAL_NAME_LENGTH and resolve_variant(genome_build, name) == variant:
            return name
    return None


def canonical_allele_path(allele: Allele) -> Optional[str]:
    for genome_build in builds_in_canonical_order():
        if variant := allele.variant_for_build_optional(genome_build):
            if name := _canonical_name(variant, genome_build):
                return variant_path(genome_build, name)
    return None


def canonical_variant_path(variant: Variant, genome_build: GenomeBuild) -> str:
    if (allele := variant.allele) and (path := canonical_allele_path(allele)):
        return path
    if name := _canonical_name(variant, genome_build):
        return variant_path(genome_build, name)
    return reverse("view_variant_genome_build", kwargs={"variant_id": variant.pk,
                                                        "genome_build_name": genome_build.name})
