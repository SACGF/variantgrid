"""
The public pages hot set (#3040): the top genes and variants that search engines are let into. Crawlers walking every
gene and variant page is where the cost of public pages goes, while most of their search-engine value is in a few, so
one stored list (variantopedia/models.py:PublicHotPage) drives robots.txt, sitemap.xml and the noindex header on every
other gene and variant page.

Entry points: update_public_hot_set (run when a new ClinVar version has been counted per gene, and by manage.py
update_public_hot_set), robots_txt and sitemap_paths (variantopedia/views_robots.py), is_hot_path
(variantopedia/middleware.py).

A kind is in the set only while its settings.PUBLIC_PAGES key is on. Pinned entries come first. Genes are then the
top by ClinVar pathogenic variants (annotation/models/models_clinvar.py:ClinVarGeneCount) and PubMed articles. Variants
are the pages anonymous visitors opened most (#3043), then the most public classifications, then ClinVar's expert
panel / practice guideline records. Every gene symbol and allele has a public page (variantopedia/public_access.py),
so any that exists qualifies. An entry stays for PUBLIC_HOT_SET_MIN_DAYS after it was last selected.
"""
from collections import Counter
from collections.abc import Iterable
from datetime import timedelta

from django.conf import settings
from django.contrib.staticfiles import finders
from django.db.models import Count, Max
from django.urls import reverse
from django.utils.timezone import now

from annotation.enums import ClinVarReviewStatus
from annotation.models import (
    AnnotationVersion,
    ClinVar,
    ClinVarVersion,
    GenePubMedCount,
)
from eventlog.public_usage import (
    ALLELE_VIEW_NAME,
    most_viewed_public_objects,
)
from genes.models import GeneSymbol, GeneVersion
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


def _latest_clinvar_annotation_versions() -> Iterable[AnnotationVersion]:
    for genome_build in GenomeBuild.builds_with_annotation():
        annotation_version = AnnotationVersion.latest_or_none(genome_build, context="public hot set")
        if annotation_version and annotation_version.clinvar_version:
            yield annotation_version


def _current_symbols(gene_ids: Iterable[str]) -> dict[str, str]:
    """ {gene id: symbol}, from the newest build's gene version, as a renamed gene can have its old symbol in GRCh37.
        Not HGNC's symbol, whose page doesn't have the gene unless a gene version uses it """
    gene_versions_qs = GeneVersion.objects.filter(gene__in=gene_ids, gene_symbol__isnull=False)
    # The last of a gene's rows wins
    return dict(gene_versions_qs.order_by("genome_build", "version").values_list("gene_id", "gene_symbol_id"))


def _disease_gene_symbols() -> list[str]:
    """ Genes with ClinVar pathogenic variants, ordered by their share of those plus their share of PubMed articles:
        either alone misses genes people look up (long genes collect variants, signalling genes collect articles) """
    clinvar_version = ClinVarVersion.objects.filter(clinvargenecount__isnull=False).order_by("annotation_date").last()
    if clinvar_version is None:
        return []
    gene_counts_qs = clinvar_version.clinvargenecount_set.filter(pathogenic__gt=0)
    gene_pathogenic = dict(gene_counts_qs.values_list("gene_id", "pathogenic"))
    pathogenic_counts = Counter()
    for gene_id, gene_symbol in _current_symbols(gene_pathogenic).items():
        pathogenic_counts[gene_symbol] += gene_pathogenic[gene_id]

    pubmed_qs = GenePubMedCount.objects.filter(gene__geneversion__gene_symbol__in=pathogenic_counts)
    pubmed_counts = dict(pubmed_qs.values_list("gene__geneversion__gene_symbol").annotate(articles=Max("count")))
    total_pathogenic = sum(pathogenic_counts.values())
    total_pubmed = sum(pubmed_counts.values()) or 1  # A deployment may not have loaded the PubMed counts

    def score(gene_symbol: str) -> float:
        return (pathogenic_counts[gene_symbol] / total_pathogenic
                + pubmed_counts.get(gene_symbol, 0) / total_pubmed)

    return sorted(pathogenic_counts, key=lambda gene_symbol: (-score(gene_symbol), gene_symbol))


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
    pinned = GeneSymbol.objects.filter(symbol__in=settings.PUBLIC_HOT_PINNED_GENES).values_list("symbol", flat=True)
    symbols = _first_unique([*pinned, *_disease_gene_symbols()], limit=max(settings.PUBLIC_HOT_GENES, len(pinned)))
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
        (`$`) so no query-string variation or sub-path of a hot page is let in. User agents in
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
