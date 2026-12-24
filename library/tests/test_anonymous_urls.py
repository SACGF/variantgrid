"""
Pins which URLs answer a visitor without a login (#3039). Every URL pattern the resolver holds is requested
anonymously, with placeholder arguments, and the set that answers - anything but the redirect to LOGIN_URL, 401 or
403 - must equal the allowlist below, once with every settings.PUBLIC_PAGES key off and once with them all on.

Adding a view that answers without a login (login_not_required, a DRF view allowing anonymous access, public_page)
means adding its pattern here in the same change, so the diff shows the exposure. Patterns a deployment's settings
don't mount (Shariant's OIDC, registration, social login and its providers without an OAuth client, unregistered apps)
are skipped, so one list serves every settings module the suite runs under.
"""
import logging
import re
import uuid
from unittest import mock

from django.conf import settings
from django.shortcuts import resolve_url
from django.test import Client, TestCase, override_settings
from django.urls import URLPattern, URLResolver, get_resolver, resolve
from django.urls.resolvers import RoutePattern

from library.vg.maps.urls import login_middleware_lets_through

# Answer anonymously on every deployment that mounts them
ANONYMOUS_URLS = {
    # Signing in, registration and password reset
    "",  # sends a visitor to the sign-in page, or shows the landing page where there are public pages
    "accounts/activate/<activation_key>/",
    "accounts/activate/complete/",
    "accounts/activate/resend/",
    "accounts/login/",
    "accounts/logout/",
    "accounts/password/reset/",
    "accounts/password/reset/complete/",
    "accounts/password/reset/confirm/<uidb64>/<token>/",
    "accounts/password/reset/done/",
    "accounts/register/",
    "accounts/register/closed/",
    "accounts/register/complete/",
    # The OAuth callbacks are reached anonymously too, but answer 401 without a provider's code and state
    "accounts/social/github/login/",
    "accounts/social/google/login/",
    "accounts/social/login/",
    "accounts/social/login/cancelled/",
    "accounts/social/signup/",
    "oidc/authenticate/",
    "oidc/callback/",
    "oidc/logout/",
    "oidc_login/",
    "snpdb/api-auth/login/",
    "authenticated",

    # API description and the federated APIs, which authenticate per request
    "api/docs",
    "api/redoc",
    "api/schema",
    "api/v1/capabilities",
    "beacon/",
    "beacon/configuration",
    "beacon/entry_types",
    "beacon/filtering_terms",
    "beacon/g_variants",
    "beacon/g_variants/<int:variant_id>",
    "beacon/info",
    "beacon/map",
    "beacon/service-info",
    "mme/api/heartbeat",
    "mme/api/match",
    "mme/api/metrics",

    # Static information pages
    "classification/api/evidence_keys",
    "classification/evidence_keys",
    "classification/public_info",
    "credits",
    "data_privacy",
    "external_help",
    "genes/hotspot_graph/public",
    "loading_animations",
    "mme/disclaimers",
    "mme/metrics",
    "robots.txt",
    "sitemap.xml",  # 404 without public pages
    "snpdb/uptime_check",
    "uicore/page_frame",
}

# public_page and public_fragment views: answer anonymously only where their PUBLIC_PAGES key is on
PUBLIC_PAGE_URLS = {
    "annotation/citation/<str:citation_id>/detail",
    "annotation/citations_json/<path:citations_ids_list>",
    "annotation/clinvar/<int:clinvar_variation_id>/detail/<int:min_stars>",
    "annotation/view_annotation_descriptions",
    "annotation/view_annotation_descriptions/<genome_build_name>",
    "classification/api/classification/groups/public/datatables/",
    "genes/public/gene/grid/<gene_symbol>/<genome_build_name>/",
    "genes/public/gene_symbol_info_tab/<gene_symbol>",
    "genes/view_gene_symbol/<gene_symbol>",
    "genes/view_gene_symbol/<gene_symbol>/<genome_build_name>",
    "genes/view_transcript/<transcript_id>",
    "genes/view_transcript_accession/<transcript_accession>",
    "genes/view_transcript_version/<transcript_id>/<int:version>",
    "ontology/term/<slug:term>",
    "variant/<genome_build_name>/<name>",
    "variant/<name>",
    "variantopedia/a<int:allele_id>",
    "variantopedia/search",
    "variantopedia/view_allele/<int:allele_id>",
    "variantopedia/view_allele_from_variant/<int:variant_id>",
    "variantopedia/view_variant/<int:variant_id>",
    "variantopedia/view_variant/<int:variant_id>/<genome_build_name>",
}

_PLACEHOLDERS = ("1", "x", ".json", str(uuid.UUID(int=1)))
_REGEX_GROUP_RE = re.compile(r"\(\?P<(\w+)>[^)]*\)")


def _route_to_path(route: str, converters: dict) -> str:
    def placeholder(match):
        converter_regex = converters[match.group(1)].regex
        return next(p for p in _PLACEHOLDERS if re.fullmatch(converter_regex, p))
    return re.sub(r"<(?:\w+:)?(\w+)>", placeholder, route)


def _regex_to_path(regex: str) -> str:
    path = _REGEX_GROUP_RE.sub(lambda m: "json" if m.group(1) == "format" else "1", regex)
    return path.removeprefix("^").removesuffix("$").replace("/?", "/").replace("\\.", ".")


def _walk(resolver, pattern_prefix: str = "", path_prefix: str = ""):
    """ Yields (pattern string as `vg map urls` shows it, a requestable path, URLPattern) """
    for entry in resolver.url_patterns:
        pattern = entry.pattern
        if isinstance(pattern, RoutePattern):
            path = _route_to_path(str(pattern), pattern.converters)
        else:
            path = _regex_to_path(str(pattern))
        if isinstance(entry, URLResolver):
            yield from _walk(entry, pattern_prefix + str(pattern), path_prefix + path)
        elif isinstance(entry, URLPattern):
            yield pattern_prefix + str(pattern), path_prefix + path, entry


@mock.patch("library.entrez._session.post", side_effect=ConnectionError("no NCBI requests in tests"))
class AnonymousUrlsTest(TestCase):

    def _answering_anonymously(self) -> set[str]:
        """ Only views LoginRequiredMiddleware lets through are requested - it redirects the rest before they run """
        client = Client(raise_request_exception=False)
        login_redirect = f"{resolve_url(settings.LOGIN_URL)}?next="  # what the middleware and public_page answer
        answering = set()
        request_logger = logging.getLogger("django.request")
        previous_level = request_logger.level
        request_logger.setLevel(logging.CRITICAL)  # placeholder arguments make some views 404 / 500, which still answer
        try:
            for pattern_str, path, url_pattern in _walk(get_resolver()):
                if not login_middleware_lets_through(url_pattern):
                    continue
                url = "/" + path
                match = resolve(url)
                if match.func != url_pattern.callback:
                    # An earlier pattern with the same route (seqauto's API root under sequencing_data) leaves this
                    # view unreachable; anything else means the placeholders need extending
                    self.assertEqual(match.route, pattern_str, f"No placeholder path reaches '{pattern_str}'")
                    continue
                response = client.get(url)
                if response.status_code in (401, 403):
                    continue
                if response.status_code in (301, 302) and response.url.startswith(login_redirect):
                    continue
                answering.add(pattern_str)
        finally:
            request_logger.setLevel(previous_level)
        return answering

    @staticmethod
    def _mounted(patterns: set[str]) -> set[str]:
        mounted = {pattern_str for pattern_str, _path, _url_pattern in _walk(get_resolver())}
        return patterns & mounted

    def test_public_pages_off(self, _ncbi):
        with override_settings(PUBLIC_PAGES=dict.fromkeys(settings.PUBLIC_PAGES, False)):
            answering = self._answering_anonymously()
        self.assertEqual(self._mounted(ANONYMOUS_URLS), answering)

    def test_public_pages_on(self, _ncbi):
        with override_settings(PUBLIC_PAGES=dict.fromkeys(settings.PUBLIC_PAGES, True)):
            answering = self._answering_anonymously()
        self.assertEqual(self._mounted(ANONYMOUS_URLS | PUBLIC_PAGE_URLS), answering)
