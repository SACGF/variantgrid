from django.contrib.auth.models import User
from django.http import HttpResponse
from django.test import TestCase, override_settings
from django.urls import path

from eventlog.models import ViewEvent
from eventlog.public_usage import GENE_VIEW_NAMES, AnonymousUsage, most_viewed_public_objects
from library.django_utils.view_utils import public_page

BROWSER = "Mozilla/5.0 (X11; Linux x86_64) Gecko/20100101 Firefox/133.0"


@public_page("gene")
def _public_gene_view(_request, gene_symbol):
    return HttpResponse("gene page")


urlpatterns = [path("genes/view_gene_symbol/<gene_symbol>", _public_gene_view, name="view_gene_symbol")]


@override_settings(ROOT_URLCONF=__name__)
class PublicPageViewsTest(TestCase):

    def _get(self, gene_symbol: str, user_agent: str = BROWSER):
        return self.client.get(f"/genes/view_gene_symbol/{gene_symbol}", headers={"User-Agent": user_agent})

    def test_records_anonymous_views_only_of_pages_switched_on(self):
        with self.settings(PUBLIC_PAGES={"gene": False}):
            self._get("BRCA1")
        self.assertFalse(ViewEvent.objects.exists())

        with self.settings(PUBLIC_PAGES={"gene": True}):
            self._get("BRCA1")
            self._get("BRCA1", user_agent="Mozilla/5.0 (compatible; Googlebot/2.1)")
            self._get("BRCA1", user_agent="")
            self.client.force_login(User.objects.create_user("logged_in"))
            self._get("BRCA1")  # logged-in views are PageViewsMiddleware's, which this deployment may not run

        view_event = ViewEvent.objects.get()
        self.assertIsNone(view_event.user)
        self.assertEqual(view_event.args, {"gene_symbol": "BRCA1"})

    @override_settings(PUBLIC_PAGES={"gene": True})
    def test_most_viewed_public_objects(self):
        for gene_symbol, times in (("TP53", 1), ("BRCA1", 3), ("BRCA2", 2)):
            for _ in range(times):
                self._get(gene_symbol)
        ViewEvent.objects.create(user=User.objects.create_user("member"), view_name="genes:view_gene_symbol",
                                 args={"gene_symbol": "TP53"}, path="/", method="GET")

        ViewEvent.objects.create(view_name="gene:citable_gene", args={"gene_symbol": "BRCA1"}, path="/", method="GET")

        most_viewed = most_viewed_public_objects(GENE_VIEW_NAMES, "gene_symbol", limit=2)
        self.assertEqual(most_viewed, [("BRCA1", 4), ("BRCA2", 2)])


class AnonymousUsageTest(TestCase):

    def test_landings_referers_and_failed_searches(self):
        def view(view_name, referer=None, **args):
            ViewEvent.objects.create(view_name=view_name, args=args, path="/", method="GET", referer=referer)

        view("variantopedia:search", referer="https://www.google.com/", search="BRCA9", results=0)
        view("variantopedia:search", referer="https://vg.example.org/variantopedia/search", search="BRCA9", results=0)
        view("variantopedia:search", search="BRCA1", results=3)
        view("genes:view_gene_symbol", referer="https://vg.example.org:8000/variantopedia/search", gene_symbol="BRCA1")

        usage = AnonymousUsage(days=7, site_host="vg.example.org")
        funnel = dict(usage.funnel)
        self.assertEqual(funnel["Landings (visits from outside the site)"], 2)
        self.assertEqual(funnel["Searches"], 3)
        self.assertEqual(usage.top_referers, [{"referer_host": "www.google.com", "views": 1}])
        self.assertEqual(usage.failed_searches, [{"args__search": "BRCA9", "searches": 2}])
