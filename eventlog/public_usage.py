"""
Anonymous use of public pages (#3043): the ViewEvents with no user that
eventlog/middleware.py:PublicPageViewsMiddleware records, summarised for the staff Anonymous Use page
(eventlog/views.py:anonymous_usage), and most_viewed_public_objects, the counts the public pages hot set ranks by.
"""
import re
from collections.abc import Iterable
from dataclasses import dataclass
from datetime import timedelta
from functools import cached_property
from typing import Any, Optional

from django.contrib.auth.models import User
from django.db.models import Count, F, Func, Q, QuerySet, TextField, Value
from django.utils.timezone import now

from eventlog.models import ViewEvent

# Self-declared crawlers and link previewers. Ones that pass as a browser are rate limiting's job
CRAWLER_USER_AGENT = re.compile(
    r"bot|crawl|spider|indexer|slurp|archiver|scraper|facebookexternalhit|embedly|preview",
    re.IGNORECASE)
SCRIPTED_USER_AGENT = re.compile(
    r"headless|curl|wget|python|java/|go-http-client|okhttp|libwww|httpclient|axios|node-fetch",
    re.IGNORECASE)

SEARCH_VIEW_NAME = "variantopedia:search"
GENE_VIEW_NAMES = ("genes:view_gene_symbol",)
# A variant's page answers at its citable URL (#3045), its allele's at the app's own
ALLELE_VIEW_NAMES = ("variant:citable_variant", "variantopedia:view_allele")


def is_crawler(user_agent: Optional[str]) -> bool:
    return bool(user_agent and CRAWLER_USER_AGENT.search(user_agent))


def is_automated(user_agent: Optional[str]) -> bool:
    """ A crawler or a script, so not a person's visit """
    return not user_agent or is_crawler(user_agent) or bool(SCRIPTED_USER_AGENT.search(user_agent))


def anonymous_views(days: int) -> QuerySet[ViewEvent]:
    return ViewEvent.objects.filter(user__isnull=True, created__gte=now() - timedelta(days=days))


def most_viewed_public_objects(view_names: Iterable[str], arg: str, days: int = 90, limit: int = 100) -> list[tuple[Any, int]]:
    """ The values of one URL argument that anonymous visitors opened most, most viewed first:
        (GENE_VIEW_NAMES, "gene_symbol") gives gene symbols, (ALLELE_VIEW_NAMES, "allele_id") allele pks.
        A view name is "<first path segment>:<url name>", as the page-view middleware records it """
    arg_field = f"args__{arg}"
    qs = anonymous_views(days).filter(view_name__in=view_names, **{f"{arg_field}__isnull": False})
    qs = qs.values_list(arg_field).annotate(views=Count("pk")).order_by("-views", arg_field)
    return list(qs[:limit])


def _referer_host():
    return Func(F("referer"), Value(r"^[a-z]+://([^/:]+)"), function="substring", output_field=TextField())


@dataclass
class AnonymousUsage:
    """ The staff page's figures for anonymous visitors over the last `days` days. Visitors carry no identifier,
        so a visit is counted where it starts: a landing is a view not referred from this site """
    days: int
    site_host: str

    @cached_property
    def views(self) -> QuerySet[ViewEvent]:
        return anonymous_views(self.days).annotate(referer_host=_referer_host())

    @cached_property
    def landing_q(self) -> Q:
        return Q(referer_host__isnull=True) | ~Q(referer_host=self.site_host)

    @cached_property
    def searches(self) -> QuerySet[ViewEvent]:
        return self.views.filter(view_name=SEARCH_VIEW_NAME).exclude(args__search="")

    @cached_property
    def funnel(self) -> list[tuple[str, int]]:
        counts = self.views.aggregate(
            views=Count("pk"),
            landings=Count("pk", filter=self.landing_q),
            searches=Count("pk", filter=Q(view_name=SEARCH_VIEW_NAME) & ~Q(args__search="")),
            gene_variant_views=Count("pk", filter=Q(view_name__in=GENE_VIEW_NAMES + ALLELE_VIEW_NAMES)),
        )
        registrations = User.objects.filter(date_joined__gte=now() - timedelta(days=self.days)).count()
        return [
            ("Landings (visits from outside the site)", counts["landings"]),
            ("Page views", counts["views"]),
            ("Searches", counts["searches"]),
            ("Gene / variant page views", counts["gene_variant_views"]),
            ("New user accounts", registrations),
        ]

    @cached_property
    def page_views(self) -> list[dict]:
        return list(self.views.values("view_name")
                    .annotate(views=Count("pk"), landings=Count("pk", filter=self.landing_q))
                    .order_by("-views", "view_name"))

    @cached_property
    def landing_pages(self) -> list[dict]:
        return list(self.views.filter(self.landing_q).values("path")
                    .annotate(views=Count("pk")).order_by("-views", "path")[:20])

    @cached_property
    def top_referers(self) -> list[dict]:
        return list(self.views.filter(referer_host__isnull=False).exclude(referer_host=self.site_host)
                    .values("referer_host").annotate(views=Count("pk")).order_by("-views", "referer_host")[:20])

    @cached_property
    def failed_searches(self) -> list[dict]:
        return list(self.searches.filter(args__results=0).values("args__search")
                    .annotate(searches=Count("pk")).order_by("-searches", "args__search")[:50])

    @cached_property
    def top_gene_symbols(self) -> list[tuple[Any, int]]:
        return most_viewed_public_objects(GENE_VIEW_NAMES, "gene_symbol", days=self.days, limit=20)

    @cached_property
    def top_alleles(self) -> list[tuple[Any, int]]:
        return most_viewed_public_objects(ALLELE_VIEW_NAMES, "allele_id", days=self.days, limit=20)
