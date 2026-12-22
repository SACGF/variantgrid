import re
from unittest import mock

from django.contrib.auth.models import User
from django.core.cache import cache
from django.db import connection
from django.test import TestCase, override_settings
from django.test.utils import CaptureQueriesContext
from django.urls import reverse
from django.utils import timezone

from annotation.fake_data import get_fake_annotation_version
from genes.fake_data import create_gata2_transcript_version
from ontology.enums.ontology_enums import OntologyService
from ontology.models import OntologyImport, OntologyTerm
from patients.models import Patient
from snpdb.models import DbSNP, GenomeBuild
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant
from variantopedia.models import PublicHotPage, PublicHotPageKind
from variantopedia.public_search import public_search

PUBLIC_PAGES_ON = {"annotation": True, "gene": True, "variant": True, "search": True}
PUBLIC_PAGES_OFF = dict.fromkeys(PUBLIC_PAGES_ON, False)
WRITE_RE = re.compile(r"\s*(INSERT|UPDATE|DELETE)", re.IGNORECASE)


@override_settings(PUBLIC_PAGES=PUBLIC_PAGES_ON)
class PublicSearchTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.grch37()
        get_fake_annotation_version(cls.grch37)
        create_gata2_transcript_version(cls.grch37)
        cls.variant = slowly_create_test_variant("3", 128205874, "T", "C", cls.grch37)
        cls.variant_url = "/variant/GRCh37/NC_000003.11:g.128205874T%3EC"
        ontology_import = OntologyImport.objects.create(import_source=OntologyService.MONDO, filename="fake",
                                                        context="public search test", hash="N/A",
                                                        processor_version=1, completed=True,
                                                        processed_date=timezone.now())
        for term_id, service in (("MONDO:9990001", OntologyService.MONDO), ("OMIM:999001", OntologyService.OMIM)):
            OntologyTerm.objects.create(id=term_id, ontology_service=service, index=int(term_id.split(":")[1]),
                                        name="Zyxomatosis syndrome", from_import=ontology_import)
        Patient.objects.create(first_name="Zyxomatosis", last_name="Syndrome")

    def setUp(self):
        cache.clear()

    def _search(self, search: str):
        return self.client.get(reverse("search"), {"search": search})

    def test_one_exact_result_goes_to_its_page(self):
        for search, url in {
            "gata2": "/genes/view_gene_symbol/GATA2",
            "NM_001145661": "/genes/view_gene_symbol/GATA2",
            "NM_001145661.2:c.1A>G": self.variant_url,
            "3-128205874-T-C": self.variant_url,
        }.items():
            with self.subTest(search):
                self.assertRedirects(self._search(search), url, fetch_redirect_response=False)

    def test_hgvs_in_two_unlinked_builds_goes_to_the_first(self):
        grch38 = GenomeBuild.grch38()
        get_fake_annotation_version(grch38)
        create_gata2_transcript_version(grch38)
        slowly_create_test_variant("3", 128487031, "T", "C", grch38)
        self.assertRedirects(self._search("NM_001145661.2:c.1A>G"), "/variant/GRCh38/NC_000003.12:g.128487031T%3EC",
                             fetch_redirect_response=False)

    def test_rsid_is_found_from_a_stored_record_only(self):
        with mock.patch("snpdb.models.models_dbsnp.request", side_effect=AssertionError("outbound")):
            self.assertEqual(public_search("rs999000111").results, [])
            DbSNP.objects.create(pk=999000111, api_response={"primary_snapshot_data": {"placements_with_allele": [{
                "placement_annot": {"seq_type": "refseq_chromosome", "seq_id_traits_by_assembly": [
                    {"assembly_name": self.grch37.get_build_with_patch(), "is_chromosome": True}]},
                "alleles": [{"hgvs": "NC_000003.11:g.128205874T>C"}]}]}})
            self.assertRedirects(self._search("rs999000111"), self.variant_url, fetch_redirect_response=False)

    def test_unknown_variant_says_where_it_is_and_offers_sign_in(self):
        response = self._search("NM_001145661.2:c.1A>T")
        self.assertContains(response, "128205874")
        self.assertContains(response, "not in our database")
        self.assertContains(response, "/accounts/login/?next=")

    def test_terms_found_by_name_without_giving_omim_names_away(self):
        results = public_search("zyxomatosis").results
        self.assertEqual([r.label for r in results], ["MONDO:9990001"])
        omim, = public_search("OMIM:999001").results
        self.assertEqual((omim.label, omim.detail), ("OMIM:999001", ""))

    def test_private_records_and_ids_are_not_searched(self):
        """ The patient has the term's name; the others are what a logged-in user can search by database ID """
        self.assertNotContains(self._search("zyxomatosis syndrome"), "/patients/")
        for search in (f"v{self.variant.pk}", "a1"):
            with self.subTest(search):
                self.assertEqual(public_search(search).results, [])

    def test_search_writes_nothing_and_contacts_nobody(self):
        searches = ["GATA2", "3-128205874-T-G", "NM_999999.1:c.1A>G", "ENST00000999999", "rs1", "CA999999999",
                    "zyxomatosis", "GATA2:c.1A>G", "%' OR 1=1", ":", ""]
        for search in searches:
            with self.subTest(search), CaptureQueriesContext(connection) as queries, \
                    mock.patch("requests.sessions.Session.request", side_effect=AssertionError("outbound")), \
                    mock.patch("Bio.Entrez.efetch", side_effect=AssertionError("outbound")):
                response = self._search(search)
                self.assertIn(response.status_code, (200, 302))
                self.assertFalse(response.cookies)
            self.assertEqual([], [q["sql"] for q in queries if WRITE_RE.match(q["sql"])])


class LandingPageTest(TestCase):

    def setUp(self):
        cache.clear()

    def test_visitor_gets_a_search_box_and_the_hot_genes(self):
        PublicHotPage.objects.create(kind=PublicHotPageKind.GENE, key="GATA2", path="/genes/view_gene_symbol/GATA2")
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_ON):
            response = self.client.get("/")
        self.assertContains(response, 'id="public-search-form"')
        self.assertContains(response, 'href="/genes/view_gene_symbol/GATA2"')

    def test_sign_in_page_without_public_pages(self):
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF):
            self.assertRedirects(self.client.get("/"), reverse("auth_login"), fetch_redirect_response=False)

    def test_logged_in_user_goes_to_their_start_page(self):
        self.client.force_login(User.objects.create_user("landing_page_user"))
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_ON, LOGIN_REDIRECT_URL="/start"):
            self.assertRedirects(self.client.get("/"), "/start", fetch_redirect_response=False)
