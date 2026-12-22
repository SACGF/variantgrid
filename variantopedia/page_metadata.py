"""
PageMetadata: what a public gene or variant page tells search engines, link previews and people citing it (#3045) - its
title, a description made of its headline facts, its canonical URL and the versions of the data it was built from.
gene_page_metadata and variant_page_metadata return None unless that page is public on this deployment. Drawn by
uicore/page/base.html (the <head>) and variantopedia/tags/cite_page.html.
"""
from collections.abc import Iterable
from dataclasses import dataclass, field
from datetime import datetime
from typing import Optional

from django.conf import settings
from django.utils.text import Truncator

from annotation.models import AnnotationVersion, ClinVar, VariantAnnotation
from genes.models import GeneSymbol
from snpdb.models import Allele, GenomeBuild, Variant
from uicore.templatetags.js_tags import format_unit_as_percent
from variantopedia.citable_urls import (
    canonical_allele_path,
    canonical_variant_path,
    gene_path,
)

DESCRIPTION_LENGTH = 300


@dataclass(frozen=True)
class DataSource:
    name: str
    date: Optional[datetime]


@dataclass(frozen=True)
class PageMetadata:
    title: str
    description: str
    path: str
    sources: list[DataSource] = field(default_factory=list)


def _description(facts: Iterable[Optional[str]]) -> str:
    return Truncator(". ".join(fact.rstrip(". ") for fact in facts if fact) + ".").chars(DESCRIPTION_LENGTH)


def _data_sources(annotation_version: Optional[AnnotationVersion]) -> list[DataSource]:
    if annotation_version is None:
        return []
    sources = []
    if vav := annotation_version.variant_annotation_version:
        sources.append(DataSource(f"Ensembl VEP {vav.vep}", vav.annotation_date))
        if vav.gnomad:
            sources.append(DataSource(f"gnomAD {vav.gnomad}", None))
    if clinvar_version := annotation_version.clinvar_version:
        sources.append(DataSource("ClinVar", clinvar_version.annotation_date))
    return sources


def gene_page_metadata(gene_symbol: GeneSymbol, genome_build: GenomeBuild, name: Optional[str],
                       summary: Optional[str]) -> Optional[PageMetadata]:
    if not settings.PUBLIC_PAGES["gene"]:
        return None
    title = f"{gene_symbol}: {name}" if name else f"{gene_symbol} gene"
    facts = [title, summary or "Variants in ClinVar, gnomAD frequencies and shared classifications"]
    return PageMetadata(title=title, description=_description(facts), path=gene_path(gene_symbol.pk),
                        sources=_data_sources(AnnotationVersion.latest_or_none(genome_build, context="page metadata")))


def _clinvar_fact(variant: Variant, annotation_version: AnnotationVersion) -> Optional[str]:
    clinvar = ClinVar.objects.filter(version=annotation_version.clinvar_version, variant=variant).first()
    if clinvar and clinvar.clinical_significance:
        significance = clinvar.clinical_significance.replace("_", " ")
        return f"ClinVar: {significance} ({clinvar.germline_stars} of 4 stars)"
    return None


def variant_page_metadata(variant: Variant, annotation_version: AnnotationVersion, short_label: str,
                          variant_annotation: Optional[VariantAnnotation],
                          hgvs_g: Optional[str]) -> Optional[PageMetadata]:
    if not settings.PUBLIC_PAGES["variant"]:
        return None
    genome_build = annotation_version.genome_build
    hgvs_c = consequence = gnomad = None
    if variant_annotation:
        hgvs_c = variant_annotation.get_hgvs_c_with_symbol()
        if variant_annotation.consequence:
            consequence = variant_annotation.consequence.replace("_", " ").replace("&", ", ").capitalize()
        if variant_annotation.gnomad_af is not None:
            gnomad = f"gnomAD allele frequency {format_unit_as_percent(variant_annotation.gnomad_af)}"
    title = f"{short_label} ({hgvs_c})" if hgvs_c and hgvs_c != short_label else short_label
    facts = [title, f"{genome_build} {hgvs_g or variant.abbreviated_string}", consequence, gnomad,
             _clinvar_fact(variant, annotation_version)]
    return PageMetadata(title=title, description=_description(facts),
                        path=canonical_variant_path(variant, genome_build),
                        sources=_data_sources(annotation_version))


def allele_page_metadata(allele: Allele, short_label: str) -> Optional[PageMetadata]:
    """ The allele page isn't one to cite: its canonical URL is its variant's page, which shows more """
    if settings.PUBLIC_PAGES["variant"] and (path := canonical_allele_path(allele)):
        return PageMetadata(title=short_label, description=_description([f"{short_label}, in each genome build"]),
                            path=path)
    return None
