"""
The gene and variant pages at the URLs papers cite (#3045, variantopedia/citable_urls.py). They exist only where the
page is public: a deployment without public pages, such as Shariant, answers 404.
"""
from django.conf import settings
from django.core.cache import cache
from django.http import Http404
from django.shortcuts import redirect
from django.views.decorators.http import require_safe

from eventlog.middleware import add_view_event_args
from genes.views.views import view_gene_symbol
from library.constants import HOUR_SECS
from library.django_utils.view_utils import public_page
from library.utils.hash_utils import md5sum_str
from snpdb.models import GenomeBuild, Variant
from snpdb.utils import get_genome_build_or_404
from variantopedia.citable_urls import (
    builds_in_canonical_order,
    resolve_variant,
    variant_path,
)
from variantopedia.views import view_variant

NOT_FOUND = 0


def _check_page_is_public(page: str):
    if not settings.PUBLIC_PAGES.get(page):
        raise Http404(f"The public {page} page is off")


@public_page("gene")
@require_safe
def citable_gene(request, gene_symbol: str):
    _check_page_is_public("gene")
    return view_gene_symbol(request, gene_symbol)


def _get_variant_or_404(genome_build: GenomeBuild, name: str) -> Variant:
    """ The resolved pk is kept, as each visit needs it even when the page itself comes from the cache """
    cache_key = f"citable_variant:{genome_build.name}:{md5sum_str(name)}"
    variant_id = cache.get(cache_key)
    if variant_id is None:
        variant = resolve_variant(genome_build, name)
        variant_id = variant.pk if variant else NOT_FOUND
        cache.set(cache_key, variant_id, HOUR_SECS)
    if variant := Variant.objects.filter(pk=variant_id).first():
        return variant
    raise Http404(f"No variant '{name}' in {genome_build}")


@public_page("variant")
@require_safe
def citable_variant(request, genome_build_name: str, name: str):
    _check_page_is_public("variant")
    genome_build = get_genome_build_or_404(genome_build_name)
    variant = _get_variant_or_404(genome_build, name)
    if allele := variant.allele:
        add_view_event_args(request, allele_id=allele.pk)
    return view_variant(request, variant.pk, genome_build.name)


@public_page("variant")
@require_safe
def citable_variant_any_build(request, name: str):
    """ Sends a name given without a build to the first build it is a variant of """
    _check_page_is_public("variant")
    for genome_build in builds_in_canonical_order():
        if resolve_variant(genome_build, name):
            return redirect(variant_path(genome_build, name))
    raise Http404(f"No variant '{name}'")
