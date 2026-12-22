"""
The search a visitor without a login gets (#3044): genes, transcripts, variants and ontology terms, linked to their
public pages. Entry point: public_search, called by variantopedia/views.py:search.

It doesn't run the search receivers (snpdb/search.py): those also look through samples, patients, labs and lab record
IDs, ask ClinGen and dbSNP, and offer to create a variant that isn't found. This reads what is loaded and nothing else.
"""
import re
from collections.abc import Iterable
from dataclasses import dataclass, field
from enum import StrEnum
from typing import Optional

from django.conf import settings
from django.db.models.functions import Lower

from annotation.source_terms import OMIM
from genes.models import GeneSymbol, GeneSymbolAlias, TranscriptVersion
from genes.signals.gene_symbol_search import GENE_SYMBOL_PATTERN
from genes.signals.transcript_search import TRANSCRIPT_PATTERN
from library.utils import clean_string
from ontology.enums.ontology_enums import OntologyService, OntologyTermStatus
from ontology.models import OntologyTerm
from ontology.models.ontology_search import ONTOLOGY_TERM_PATTERN
from snpdb.models import DbSNP, GenomeBuild
from snpdb.models.models_dbsnp import DBSNP_PATTERN
from snpdb.models.models_variant import VARIANT_GNOMAD_PATTERN
from variantopedia.citable_urls import (
    MAX_NAME_LENGTH,
    builds_in_canonical_order,
    canonical_variant_path,
    gene_path,
    get_coordinate,
    resolve_variant,
)

MAX_TERMS = 25
MIN_TERM_NAME_LENGTH = 3
EXAMPLES = ["BRCA1", "NM_000492.4:c.1521_1523del", "7-117509123-G-A", "NM_000059", "MONDO:0010726", "cystic fibrosis"]


class ResultKind(StrEnum):
    GENE = "Gene"
    TRANSCRIPT = "Transcript"
    VARIANT = "Variant"
    TERM = "Ontology term"


@dataclass(frozen=True)
class PublicSearchResult:
    kind: ResultKind
    label: str
    url: str
    detail: str = ""
    exact: bool = True  # names the one thing searched for, rather than containing the words
    external: bool = False


@dataclass
class PublicSearchResults:
    search_string: str
    results: list[PublicSearchResult] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)  # why nothing was found

    @property
    def single_exact_url(self) -> Optional[str]:
        """ Where to jump straight to: the only exact result, if it is a page of ours """
        exact = [result for result in self.results if result.exact]
        return exact[0].url if len(exact) == 1 and not exact[0].external else None


def _gene_results(search_string: str) -> Iterable[PublicSearchResult]:
    if not GENE_SYMBOL_PATTERN.match(search_string):
        return
    gene_symbols = list(GeneSymbol.objects.filter(symbol=search_string))
    for gene_symbol in gene_symbols:
        yield PublicSearchResult(ResultKind.GENE, gene_symbol.symbol, gene_path(gene_symbol.symbol))
    alias_qs = GeneSymbolAlias.objects.filter(alias=search_string).exclude(gene_symbol__in=gene_symbols)
    for symbol in alias_qs.order_by("gene_symbol").values_list("gene_symbol", flat=True).distinct():
        yield PublicSearchResult(ResultKind.GENE, symbol, gene_path(symbol), exact=False,
                                 detail=f"{search_string} is another name for {symbol}")


def _transcript_results(search_string: str) -> Iterable[PublicSearchResult]:
    """ A transcript's own page needs a login, so it leads to its gene """
    if not TRANSCRIPT_PATTERN.match(search_string):
        return
    transcript_id, _ = TranscriptVersion.get_transcript_id_and_version(search_string.upper())
    symbols_qs = TranscriptVersion.objects.filter(transcript=transcript_id,
                                                  gene_version__gene_symbol__isnull=False)
    for symbol in symbols_qs.values_list("gene_version__gene_symbol", flat=True).distinct():
        yield PublicSearchResult(ResultKind.TRANSCRIPT, transcript_id, gene_path(symbol),
                                 detail=f"a transcript of {symbol}")


def _variant_names(genome_build: GenomeBuild, search_string: str) -> list[str]:
    """ An rsID is the HGVS of its alleles, if we have its record """
    if not DBSNP_PATTERN.match(search_string):
        return [search_string]
    dbsnp = DbSNP.objects.filter(pk=DbSNP.get_id_from_code(search_string)).first()
    if dbsnp is None or "primary_snapshot_data" not in dbsnp.api_response:
        return []
    return [allele["hgvs"] for allele in dbsnp.get_alleles_for_genome_build(genome_build) if allele.get("hgvs")]


def _add_variants(results: PublicSearchResults):
    variants = {}
    placed = []
    # The same coordinates are another variant in each build, while an HGVS or rsID is one variant in all of them
    is_coordinate = bool(VARIANT_GNOMAD_PATTERN.fullmatch(results.search_string))
    first_build = None
    for genome_build in builds_in_canonical_order():
        for name in _variant_names(genome_build, results.search_string):
            if variant := resolve_variant(genome_build, name):
                if variant.is_reference:
                    continue
                first_build = first_build or genome_build
                # An allele's variants are linked across builds, so have the same URL
                path = canonical_variant_path(variant, genome_build)
                variants.setdefault(path, PublicSearchResult(ResultKind.VARIANT, variant.abbreviated_string, path,
                                                             detail=genome_build.name,
                                                             exact=is_coordinate or genome_build == first_build))
            elif variant_coordinate := get_coordinate(genome_build, name):
                placed.append(f"{variant_coordinate.format_short()} ({genome_build})")
    results.results.extend(variants.values())
    if placed and not variants:
        results.notes.append(f"This variant is not in our database: {', '.join(placed)}.")
    if DBSNP_PATTERN.match(results.search_string) and not variants:
        results.notes.append("We may have this variant without knowing its rsID: try its HGVS or coordinates.")


def _term_result(term: OntologyTerm, exact: bool) -> PublicSearchResult:
    show_name = term.ontology_service != OntologyService.OMIM or OMIM.anonymous
    return PublicSearchResult(ResultKind.TERM, term.id, term.external_url, detail=(term.name or "") if show_name else "",
                              exact=exact, external=True)


def _term_results(search_string: str) -> Iterable[PublicSearchResult]:
    term_qs = OntologyTerm.objects.filter(ontology_service__in=OntologyService.CONDITION_ONTOLOGIES)
    if ONTOLOGY_TERM_PATTERN.match(search_string):
        term_id = OntologyTerm.get_or_stub(search_string).id
        for term in term_qs.filter(pk=term_id):
            yield _term_result(term, exact=True)
        return
    if len(re.sub(r"[^A-Za-z]", "", search_string)) < MIN_TERM_NAME_LENGTH or ":" in search_string:
        return
    if not OMIM.anonymous:  # which terms match would give their names away
        term_qs = term_qs.exclude(ontology_service=OntologyService.OMIM)
    for word in search_string.replace(",", " ").split():
        term_qs = term_qs.filter(name__icontains=word)
    for term in term_qs.exclude(status=OntologyTermStatus.DEPRECATED).order_by(Lower("name"), "pk")[:MAX_TERMS]:
        yield _term_result(term, exact=False)


def public_search(search_string: str) -> PublicSearchResults:
    results = PublicSearchResults(search_string=clean_string(search_string)[:MAX_NAME_LENGTH])
    if not results.search_string:
        return results
    if settings.PUBLIC_PAGES["gene"]:
        results.results.extend(_gene_results(results.search_string))
        results.results.extend(_transcript_results(results.search_string))
    if settings.PUBLIC_PAGES["variant"]:
        _add_variants(results)
    results.results.extend(_term_results(results.search_string))
    return results
