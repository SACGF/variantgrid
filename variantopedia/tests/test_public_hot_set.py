from unittest import mock

from django.http import HttpResponse
from django.test import RequestFactory, TestCase, override_settings

from annotation.fake_data import get_fake_annotation_version
from annotation.models import ClinVarGeneCount, GenePubMedCount
from genes.enums import AnnotationConsortium
from genes.fake_data import create_fake_gene_version, create_fake_transcript_version
from genes.models import GeneSymbol
from library.django_utils.view_utils import public_page
from snpdb.models import CachedWebResource, GenomeBuild
from variantopedia.middleware import PublicHotSetRobotsMiddleware
from variantopedia.models import PublicHotPage, PublicHotPageKind
from variantopedia.public_hot_set import static_robots_txt, update_public_hot_set

PUBLIC_PAGES_OFF = {"annotation": False, "gene": False, "variant": False, "ontology": False, "search": False}
GENE_PAGES_ON = {**PUBLIC_PAGES_OFF, "gene": True}


@public_page("gene")
def _gene_view(_request, gene_symbol):
    return HttpResponse("gene page")


@mock.patch("variantopedia.public_hot_set.HOT_GENES", 1)
class PublicHotSetTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        for gene_id, symbol in (("980001", "HOTCLINVAR"), ("980002", "HOTLESS")):
            create_fake_gene_version(GenomeBuild.grch37(), gene_id, symbol, AnnotationConsortium.REFSEQ)

    def _count_clinvar(self, **pathogenic_by_symbol: int):
        """ As if a new ClinVar version had been counted """
        clinvar_version = get_fake_annotation_version(GenomeBuild.grch37()).clinvar_version
        clinvar_version.clinvargenecount_set.all().delete()
        for symbol, pathogenic in pathogenic_by_symbol.items():
            gene = GeneSymbol.objects.get(symbol=symbol).genes[0]
            ClinVarGeneCount.objects.create(clinvar_version=clinvar_version, gene=gene,
                                            pathogenic=pathogenic, benign=10)

    @staticmethod
    def _hot_keys() -> set[str]:
        return set(PublicHotPage.objects.values_list("key", flat=True))

    @override_settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF)
    def test_public_pages_off_robots_unchanged_and_no_sitemap(self):
        response = self.client.get("/robots.txt")
        self.assertEqual(response.content.decode(), static_robots_txt())
        self.assertEqual(self.client.get("/sitemap.xml").status_code, 404)

    @override_settings(PUBLIC_PAGES=GENE_PAGES_ON, PUBLIC_ROBOTS_DISALLOWED_AGENTS=["GPTBot"])
    def test_robots_and_sitemap_list_exactly_the_hot_set(self):
        self._count_clinvar(HOTLESS=1, HOTCLINVAR=3)
        update_public_hot_set()

        robots = self.client.get("/robots.txt").content.decode()
        gpt_rules, all_rules = robots.split("User-agent: *")
        self.assertIn("User-agent: GPTBot\nDisallow: /", gpt_rules)
        allowed = {line.removeprefix("Allow: ") for line in all_rules.splitlines() if line.startswith("Allow: ")}
        self.assertEqual(allowed, {"/accounts/login/", "/$", "/genes/view_gene_symbol/HOTCLINVAR$"})
        self.assertIn("Disallow: /", all_rules)

        sitemap = self.client.get("/sitemap.xml").content.decode()
        self.assertIn("/genes/view_gene_symbol/HOTCLINVAR</loc>", sitemap)
        self.assertNotIn("HOTLESS", sitemap)

    @override_settings(PUBLIC_PAGES=GENE_PAGES_ON)
    def test_an_outranked_gene_is_replaced(self):
        self._count_clinvar(HOTLESS=1)
        update_public_hot_set()
        self.assertEqual(self._hot_keys(), {"HOTLESS"})

        self._count_clinvar(HOTLESS=1, HOTCLINVAR=3)
        update_public_hot_set()
        self.assertEqual(self._hot_keys(), {"HOTCLINVAR"})

    @override_settings(PUBLIC_PAGES=GENE_PAGES_ON)
    def test_genes_rank_by_pathogenic_variants_and_articles(self):
        gene_version = create_fake_transcript_version(GenomeBuild.grch37()).gene_version
        well_studied = str(gene_version.gene_symbol_id)
        self._count_clinvar(**{"HOTLESS": 0, "HOTCLINVAR": 2, well_studied: 1})

        def hot_genes() -> set[str]:
            update_public_hot_set()
            return self._hot_keys()

        self.assertEqual(hot_genes(), {"HOTCLINVAR"})  # no PubMed counts loaded

        pubmed_resource = CachedWebResource.objects.create(name="hot set test PubMed counts")
        GenePubMedCount.objects.create(gene=gene_version.gene, count=100, cached_web_resource=pubmed_resource)
        self.assertEqual(hot_genes(), {well_studied})

    @override_settings(PUBLIC_PAGES=GENE_PAGES_ON)
    def test_likely_pathogenic_variants_count_towards_the_rank(self):
        self._count_clinvar(HOTCLINVAR=2, HOTLESS=1)
        ClinVarGeneCount.objects.filter(pathogenic=1).update(likely_pathogenic=2)
        update_public_hot_set()
        self.assertEqual(self._hot_keys(), {"HOTLESS"})

    @override_settings(PUBLIC_PAGES=GENE_PAGES_ON)
    def test_renamed_gene_is_listed_once_by_its_current_symbol(self):
        create_fake_gene_version(GenomeBuild.grch38(), "980001", "HOTRENAMED", AnnotationConsortium.REFSEQ)
        self._count_clinvar(HOTCLINVAR=3)
        update_public_hot_set()
        self.assertEqual(self._hot_keys(), {"HOTRENAMED"})

    def test_turning_a_page_off_empties_its_kind(self):
        self._count_clinvar(HOTCLINVAR=3)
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

        self._count_clinvar(HOTCLINVAR=3)
        with self.settings(PUBLIC_PAGES=GENE_PAGES_ON):
            update_public_hot_set()
            self.assertEqual(robots_header("/genes/view_gene_symbol/HOTCLINVAR"), "nofollow")
            self.assertEqual(robots_header("/genes/view_gene_symbol/HOTLESS"), "noindex, nofollow")
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF):
            self.assertIsNone(robots_header("/genes/view_gene_symbol/HOTLESS"))
