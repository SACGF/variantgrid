"""
The public pages hot set (#3040): the top genes and variants that search engines are let into. Crawlers walking every
gene and variant page is where the cost of public pages goes, while most of their search-engine value is in a few, so
one stored list (variantopedia/models.py:PublicHotPage) drives robots.txt, sitemap.xml and the noindex header on every
other gene and variant page.

Entry points: update_public_hot_set (a nightly celery task, and manage.py update_public_hot_set), robots_txt and
sitemap_paths (variantopedia/views_robots.py), is_hot_path (variantopedia/middleware.py).

A kind is in the set only while its settings.PUBLIC_PAGES key is on. Each is filled from pinned entries, then the pages
anonymous visitors opened most (#3043), then, before there is traffic, the genes and variants with the most public
classifications, then the most ClinVar expert panel / practice guideline records. Every gene symbol and allele has
a public page (variantopedia/public_access.py), so any that exists qualifies. An entry stays for
PUBLIC_HOT_SET_MIN_DAYS after it was last selected, so a page a search engine has indexed doesn't turn disallowed the
following week.
"""
from collections.abc import Iterable
from datetime import timedelta

from django.conf import settings
from django.contrib.staticfiles import finders
from django.db.models import Count, Max
from django.db.models.functions import Coalesce
from django.urls import reverse
from django.utils.timezone import now

from annotation.enums import ClinVarReviewStatus
from annotation.models import AnnotationVersion, ClinVar, VariantAnnotation
from eventlog.public_usage import (
    ALLELE_VIEW_NAME,
    GENE_SYMBOL_VIEW_NAME,
    most_viewed_public_objects,
)
from genes.models import GeneSymbol
from library.django_utils import public_pages_enabled
from snpdb.models import Allele, GenomeBuild
from variantopedia.models import PublicHotPage, PublicHotPageKind
from variantopedia.public_access import public_classifications

# settings.PUBLIC_PAGES key of each kind
PUBLIC_PAGE_KEYS = {
    PublicHotPageKind.GENE: "gene",
    PublicHotPageKind.VARIANT: "variant",
}

# Non-hot-set pages that are always open to crawlers once their PUBLIC_PAGES key is on: the tools
TOOL_PAGE_URL_NAMES = {
    "annotation": "view_annotation_descriptions",
    "search": "search",
}

# Allowed for crawlers whether or not public pages are on, as the static robots.txt does
ALWAYS_ALLOWED_PATHS = ["/accounts/login/"]

CLINVAR_TOP_REVIEW_STATUSES = [ClinVarReviewStatus.PRACTICE_GUIDELINE, ClinVarReviewStatus.REVIEWED_BY_EXPERT_PANEL]


def kind_enabled(kind: PublicHotPageKind) -> bool:
    return settings.PUBLIC_PAGES.get(PUBLIC_PAGE_KEYS[kind], False)


def _gene_candidates() -> Iterable[str]:
    yield from settings.PUBLIC_HOT_PINNED_GENES
    for gene_symbol, _views in most_viewed_public_objects(GENE_SYMBOL_VIEW_NAME, "gene_symbol",
                                                          limit=settings.PUBLIC_HOT_GENES):
        yield gene_symbol
    allele_info = "classification__allele_info"
    gene_symbol = Coalesce(f"{allele_info}__grch38__gene_symbol", f"{allele_info}__grch37__gene_symbol")
    qs = public_classifications().annotate(hot_gene_symbol=gene_symbol).filter(hot_gene_symbol__isnull=False)
    qs = qs.values_list("hot_gene_symbol").annotate(count=Count("pk")).order_by("-count", "hot_gene_symbol")
    for gene_symbol, _count in qs[:settings.PUBLIC_HOT_GENES]:
        yield gene_symbol
    yield from _clinvar_gene_symbols()


def _latest_clinvar_annotation_versions() -> Iterable[AnnotationVersion]:
    for genome_build in GenomeBuild.builds_with_annotation():
        annotation_version = AnnotationVersion.latest_or_none(genome_build, context="public hot set")
        if annotation_version and annotation_version.clinvar_version:
            yield annotation_version


def _clinvar_gene_symbols() -> Iterable[str]:
    """ Genes with the most ClinVar expert panel / practice guideline records. Builds give much the same genes and
        each is a join to its variant annotation, so this stops at the first build that has any """
    for annotation_version in _latest_clinvar_annotation_versions():
        clinvar_variants = ClinVar.objects.filter(version=annotation_version.clinvar_version,
                                                  review_status__in=CLINVAR_TOP_REVIEW_STATUSES).values("variant_id")
        qs = VariantAnnotation.objects.filter(version=annotation_version.variant_annotation_version,
                                              variant_id__in=clinvar_variants, symbol__isnull=False)
        qs = qs.values_list("symbol").annotate(count=Count("pk")).order_by("-count", "symbol")
        if gene_symbols := [symbol for symbol, _count in qs[:settings.PUBLIC_HOT_GENES]]:
            yield from gene_symbols
            return


def _clinvar_allele_ids() -> Iterable[int]:
    for annotation_version in _latest_clinvar_annotation_versions():
        qs = ClinVar.objects.filter(version=annotation_version.clinvar_version,
                                    review_status__in=CLINVAR_TOP_REVIEW_STATUSES,
                                    variant__variantallele__genome_build=annotation_version.genome_build)
        qs = qs.order_by("-review_status", "clinvar_variation_id")  # Practice guideline ('P') first
        yield from qs.values_list("variant__variantallele__allele_id", flat=True)[:settings.PUBLIC_HOT_VARIANTS]


def _variant_candidates() -> Iterable[int]:
    yield from settings.PUBLIC_HOT_PINNED_ALLELES
    for allele_id, _views in most_viewed_public_objects(ALLELE_VIEW_NAME, "allele_id",
                                                        limit=settings.PUBLIC_HOT_VARIANTS):
        yield allele_id
    qs = public_classifications().filter(classification__allele__isnull=False)
    qs = qs.values_list("classification__allele_id").annotate(count=Count("pk")).order_by("-count", "classification__allele_id")
    for allele_id, _count in qs[:settings.PUBLIC_HOT_VARIANTS]:
        yield allele_id
    yield from _clinvar_allele_ids()


def _first_unique(values: Iterable, limit: int) -> list:
    selected = {}
    for value in values:
        if len(selected) >= limit:
            break
        selected.setdefault(value, None)
    return list(selected)


def _select_genes() -> dict[str, str]:
    """ {gene symbol: path} """
    candidates = _first_unique((str(gs) for gs in _gene_candidates()),
                               limit=len(settings.PUBLIC_HOT_PINNED_GENES) + settings.PUBLIC_HOT_GENES * 3)
    existing = set(GeneSymbol.objects.filter(symbol__in=candidates).values_list("symbol", flat=True))
    symbols = [gs for gs in candidates if gs in existing][:max(settings.PUBLIC_HOT_GENES, len(settings.PUBLIC_HOT_PINNED_GENES))]
    return {gs: reverse("view_gene_symbol", kwargs={"gene_symbol": gs}) for gs in symbols}


def _select_variants() -> dict[str, str]:
    """ {allele pk: path} """
    candidates = _first_unique((int(a) for a in _variant_candidates()),
                               limit=len(settings.PUBLIC_HOT_PINNED_ALLELES) + settings.PUBLIC_HOT_VARIANTS * 3)
    existing = set(Allele.objects.filter(pk__in=candidates).values_list("pk", flat=True))
    allele_ids = [a for a in candidates if a in existing][:max(settings.PUBLIC_HOT_VARIANTS, len(settings.PUBLIC_HOT_PINNED_ALLELES))]
    return {str(a): reverse("view_allele", kwargs={"allele_id": a}) for a in allele_ids}


SELECTORS = {
    PublicHotPageKind.GENE: _select_genes,
    PublicHotPageKind.VARIANT: _select_variants,
}


def update_public_hot_set():
    """ Re-chooses each kind's entries. Ones no longer chosen stay until PUBLIC_HOT_SET_MIN_DAYS after they were
        last chosen; a kind whose public page is off is emptied """
    selected_at = now()
    expired = selected_at - timedelta(days=settings.PUBLIC_HOT_SET_MIN_DAYS)
    for kind, select in SELECTORS.items():
        kind_qs = PublicHotPage.objects.filter(kind=kind)
        if not kind_enabled(kind):
            kind_qs.delete()
            continue

        selected = select()
        kind_qs.filter(key__in=selected).update(last_selected=selected_at)
        existing = set(kind_qs.values_list("key", flat=True))
        PublicHotPage.objects.bulk_create([
            PublicHotPage(kind=kind, key=key, path=path, last_selected=selected_at)
            for key, path in selected.items() if key not in existing
        ])
        kind_qs.filter(last_selected__lt=expired).delete()


def hot_pages():
    """ The stored set, for kinds whose public page is on """
    kinds = [kind for kind in PublicHotPageKind if kind_enabled(kind)]
    return PublicHotPage.objects.filter(kind__in=kinds).order_by("kind", "path")


def is_hot_path(path: str) -> bool:
    return hot_pages().filter(path=path).exists()


def landing_and_tool_paths() -> list[str]:
    paths = ["/"]
    for page, url_name in TOOL_PAGE_URL_NAMES.items():
        if settings.PUBLIC_PAGES.get(page):
            paths.append(reverse(url_name))
    return paths


def sitemap_paths() -> list[str]:
    return landing_and_tool_paths() + list(hot_pages().values_list("path", flat=True))


def sitemap_lastmod():
    """ When annotation last changed, which is what changes what a public page shows (and resets the shared page
        cache, #2655) """
    return AnnotationVersion.objects.aggregate(lastmod=Max("annotation_date"))["lastmod"]


def static_robots_txt() -> str:
    """ What a deployment without public pages serves: the file nginx also aliases /robots.txt to """
    with open(finders.find("robots.txt"), encoding="utf-8") as f:
        return f.read()


def robots_txt(sitemap_url: str) -> str:
    """ Everything is disallowed but the login, landing and tool pages and the hot set, each allowed by exact match
        (`$`) so no query-string variation or sub-path of a hot page is let in. AI-training crawlers in
        settings.PUBLIC_ROBOTS_DISALLOWED_AGENTS are disallowed everything """
    if not public_pages_enabled():
        return static_robots_txt()

    lines = []
    if disallowed_agents := settings.PUBLIC_ROBOTS_DISALLOWED_AGENTS:
        lines.extend(f"User-agent: {agent}" for agent in disallowed_agents)
        lines.extend(["Disallow: /", ""])

    lines.append("User-agent: *")
    lines.extend(f"Allow: {path}" for path in ALWAYS_ALLOWED_PATHS)
    lines.extend(f"Allow: {path}$" for path in sitemap_paths())
    lines.extend(["Disallow: /", "", f"Sitemap: {sitemap_url}", ""])
    return "\n".join(lines)
