from datetime import timedelta

from django.http import HttpResponse
from django.test import RequestFactory, TestCase, override_settings
from django.utils.timezone import now

from eventlog.models import ViewEvent
from genes.models import GeneSymbol
from library.django_utils.view_utils import public_page
from variantopedia.middleware import PublicHotSetRobotsMiddleware
from variantopedia.models import PublicHotPage, PublicHotPageKind
from variantopedia.public_hot_set import static_robots_txt, update_public_hot_set

PUBLIC_PAGES_OFF = {"annotation": False, "gene": False, "variant": False, "search": False}
GENE_PAGES_ON = {**PUBLIC_PAGES_OFF, "gene": True}


@public_page("gene")
def _gene_view(_request, gene_symbol):
    return HttpResponse("gene page")


@override_settings(PUBLIC_HOT_GENES=2, PUBLIC_HOT_PINNED_GENES=["HOTPINNED"], PUBLIC_HOT_SET_MIN_DAYS=30)
class PublicHotSetTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        for symbol in ("HOTPINNED", "HOTVIEWED", "HOTLESS"):
            GeneSymbol.objects.get_or_create(symbol=symbol)

    @staticmethod
    def _view_gene(symbol: str, times: int = 1):
        for _ in range(times):
            ViewEvent.objects.create(view_name="genes:view_gene_symbol", args={"gene_symbol": symbol},
                                     path="/", method="GET")

    @override_settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF)
    def test_public_pages_off_robots_unchanged_and_no_sitemap(self):
        response = self.client.get("/robots.txt")
        self.assertEqual(response.content.decode(), static_robots_txt())
        self.assertEqual(self.client.get("/sitemap.xml").status_code, 404)

    @override_settings(PUBLIC_PAGES=GENE_PAGES_ON, PUBLIC_ROBOTS_DISALLOWED_AGENTS=["GPTBot"])
    def test_robots_and_sitemap_list_exactly_the_hot_set(self):
        self._view_gene("HOTLESS")
        self._view_gene("HOTVIEWED", times=3)
        self._view_gene("NOSUCHGENE", times=5)  # not a gene symbol, so has no page
        update_public_hot_set()

        robots = self.client.get("/robots.txt").content.decode()
        gpt_rules, all_rules = robots.split("User-agent: *")
        self.assertIn("User-agent: GPTBot\nDisallow: /", gpt_rules)
        allowed = {line.removeprefix("Allow: ") for line in all_rules.splitlines() if line.startswith("Allow: ")}
        hot = {"/genes/view_gene_symbol/HOTPINNED$", "/genes/view_gene_symbol/HOTVIEWED$"}
        self.assertEqual(allowed, {"/accounts/login/", "/$"} | hot)
        self.assertIn("Disallow: /", all_rules)

        sitemap = self.client.get("/sitemap.xml").content.decode()
        self.assertIn("/genes/view_gene_symbol/HOTVIEWED</loc>", sitemap)
        self.assertNotIn("HOTLESS", sitemap)

    @override_settings(PUBLIC_PAGES=GENE_PAGES_ON)
    def test_entries_stay_for_min_days_after_last_chosen(self):
        self._view_gene("HOTLESS")
        update_public_hot_set()
        self.assertTrue(PublicHotPage.objects.filter(key="HOTLESS").exists())

        self._view_gene("HOTVIEWED", times=3)  # now outranks HOTLESS, which is no longer chosen
        update_public_hot_set()
        self.assertTrue(PublicHotPage.objects.filter(key="HOTLESS").exists())

        PublicHotPage.objects.filter(key="HOTLESS").update(last_selected=now() - timedelta(days=31))
        update_public_hot_set()
        self.assertEqual(set(PublicHotPage.objects.values_list("key", flat=True)), {"HOTPINNED", "HOTVIEWED"})

    def test_turning_a_page_off_empties_its_kind(self):
        with self.settings(PUBLIC_PAGES=GENE_PAGES_ON):
            update_public_hot_set()
        self.assertTrue(PublicHotPage.objects.filter(kind=PublicHotPageKind.GENE).exists())
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF):
            update_public_hot_set()
        self.assertFalse(PublicHotPage.objects.exists())

    def test_noindex_only_outside_the_hot_set(self):
        def robots_header(path: str):
            request = RequestFactory().get(path)
            middleware = PublicHotSetRobotsMiddleware(lambda r: HttpResponse())
            middleware.process_view(request, _gene_view, (), {})
            return middleware(request).get("X-Robots-Tag")

        with self.settings(PUBLIC_PAGES=GENE_PAGES_ON):
            update_public_hot_set()
            self.assertIsNone(robots_header("/genes/view_gene_symbol/HOTPINNED"))
            self.assertEqual(robots_header("/genes/view_gene_symbol/HOTLESS"), "noindex, nofollow")
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF):
            self.assertIsNone(robots_header("/genes/view_gene_symbol/HOTLESS"))
