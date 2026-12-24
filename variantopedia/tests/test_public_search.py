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
from genes.models import TranscriptVersionSequenceInfo
from ontology.enums.ontology_enums import OntologyService
from ontology.models import (
    OntologyImport,
    OntologyImportSource,
    OntologyRelation,
    OntologyTerm,
    OntologyTermRelation,
    OntologyVersion,
)
from patients.models import Patient
from snpdb.models import DbSNP, GenomeBuild
from snpdb.models.models_genome import GenomeFasta
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant

PUBLIC_PAGES_ON = {"annotation": True, "gene": True, "variant": True, "ontology": True, "search": True}
PUBLIC_PAGES_OFF = dict.fromkeys(PUBLIC_PAGES_ON, False)
WRITE_RE = re.compile(r"\s*(INSERT|UPDATE|DELETE)", re.IGNORECASE)


@override_settings(PUBLIC_PAGES=PUBLIC_PAGES_ON)
class PublicSearchTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.grch37()
        for genome_build in GenomeBuild.builds_with_annotation():
            get_fake_annotation_version(genome_build)
            GenomeFasta.get_for_genome_build(genome_build)  # its first use stores the fasta's index
        transcript_version = create_gata2_transcript_version(cls.grch37)
        # A visitor's search doesn't fetch a sequence we don't have
        TranscriptVersionSequenceInfo.objects.create(transcript=transcript_version.transcript,
                                                     version=transcript_version.version, api_response="",
                                                     sequence="A" * transcript_version.length,
                                                     length=transcript_version.length)
        cls.variant = slowly_create_test_variant("3", 128205874, "T", "C", cls.grch37)
        cls.variant_url = cls.variant.get_absolute_url()
        ontology_import = OntologyImport.objects.create(import_source=OntologyService.MONDO, filename="fake",
                                                        context="public search test", hash="N/A",
                                                        processor_version=1, completed=True,
                                                        processed_date=timezone.now())
        for term_id, service in (("MONDO:9990001", OntologyService.MONDO), ("OMIM:999001", OntologyService.OMIM)):
            OntologyTerm.objects.create(id=term_id, ontology_service=service, index=int(term_id.split(":")[1]),
                                        name="Zyxomatosis syndrome", definition="Zyxomatosis defined",
                                        aliases=["Zyxomatosis alias"], from_import=ontology_import)
        Patient.objects.create(first_name="Zyxomatosis", last_name="Syndrome")

    def setUp(self):
        cache.clear()

    def _search(self, search: str):
        return self.client.get(reverse("search"), {"search": search})

    def _result_urls(self, search: str) -> list[str]:
        """ Listed rather than opened, whatever the match """
        response = self.client.get(reverse("search"), {"search": search, "mode": "preview"})
        return [result.preview.internal_url for result in response.context["search_results"].results]

    def test_one_result_opens_the_page_a_logged_in_user_gets(self):
        for search, url in {
            "gata2": "/genes/view_gene_symbol/GATA2",
            "NM_001145661": "/genes/view_transcript/NM_001145661",
            "NM_001145661.2": "/genes/view_transcript_version/NM_001145661/2",
            "NM_001145661.2:c.1A>G": self.variant_url,
            "3-128205874-T-C": self.variant_url,
            "3:128205874 T>C": self.variant_url,
            "MONDO:9990001": "/ontology/term/MONDO_9990001",
        }.items():
            with self.subTest(search):
                self.assertRedirects(self._search(search), url, fetch_redirect_response=False)

    def test_only_result_opens_when_it_is_not_in_the_default_build(self):
        """ A visitor has no preferred build, so there is nothing to warn them about """
        variant = slowly_create_test_variant("3", 128487031, "T", "C", GenomeBuild.grch38())
        self.assertRedirects(self._search("3-128487031-T-C"), variant.get_absolute_url(), fetch_redirect_response=False)

    def test_wrong_reference_base_is_a_warning_not_a_jump(self):
        response = self._search("3-128205874-G-C")
        self.assertContains(response, "in place of provided reference")
        self.assertContains(response, self.variant_url)

    def test_results_open_without_a_login(self):
        for search in ("gata2", "NM_001145661", "NM_001145661.2", "3-128205874-T-C", "zyxomatosis", "OMIM:999001",
                       f"v{self.variant.pk}"):
            urls = self._result_urls(search)
            self.assertTrue(urls, search)
            for url in urls:
                with self.subTest(search, url=url):
                    self.assertEqual(self.client.get(url, follow=True).status_code, 200)
                    self.assertNotIn("/accounts/login", self.client.get(url, follow=True).request["PATH_INFO"])

    def test_rsid_is_found_from_a_stored_record_only(self):
        with mock.patch("snpdb.models.models_dbsnp.request", side_effect=AssertionError("outbound")):
            self.assertContains(self._search("rs999000111"), "Sign in to look it up")
            DbSNP.objects.create(pk=999000111, api_response={"primary_snapshot_data": {"placements_with_allele": [{
                "placement_annot": {"seq_type": "refseq_chromosome", "seq_id_traits_by_assembly": [
                    {"assembly_name": self.grch37.get_build_with_patch(), "is_chromosome": True}]},
                "alleles": [{"hgvs": "NC_000003.11:g.128205874="}, {"hgvs": "NC_000003.11:g.128205874T>C"}]}]}})
            self.assertRedirects(self._search("rs999000111"), self.variant_url, fetch_redirect_response=False)

    def test_unknown_variant_is_not_offered_for_creation(self):
        response = self._search("3-128205900-A-G")
        self.assertContains(response, "is not in our database")
        self.assertContains(response, "/accounts/login/?next=")
        self.assertNotContains(response, "create_manual_variant")

    def test_omim_names_are_not_given_away(self):
        """ Neither by which IDs a name finds, nor on the term's result or page """
        self.assertEqual(self._result_urls("zyxomatosis"), ["/ontology/term/MONDO_9990001"])
        page = self.client.get("/ontology/term/OMIM_999001")
        self.assertContains(page, "OMIM:999001")
        for response in (page, self.client.get(reverse("search"), {"search": "OMIM:999001", "mode": "preview"})):
            self.assertNotContains(response, "Zyxomatosis")

    def test_term_page_leaves_out_relations_from_panel_app(self):
        """ Its terms for redistributing them aren't recorded """
        panel_app_import = OntologyImport.objects.create(import_source=OntologyImportSource.PANEL_APP_AU, filename="fake",
                                                         context="public search test", hash="N/A",
                                                         processor_version=1, completed=True,
                                                         processed_date=timezone.now())
        mondo = OntologyTerm.objects.get(pk="MONDO:9990001")
        for index, (symbol, relation, ontology_import) in enumerate((
                ("SHOWNGENE", OntologyRelation.RELATED, OntologyVersion.latest().mondo_import),
                ("PANELGENE", OntologyRelation.PANEL_APP_AU, panel_app_import)), start=9990001):
            gene = OntologyTerm.objects.create(id=f"HGNC:{index}", ontology_service=OntologyService.HGNC, name=symbol,
                                               index=index, from_import=ontology_import)
            OntologyTermRelation.objects.create(source_term=mondo, dest_term=gene, relation=relation,
                                                extra={"strongest_classification": "Expert Review Green"},
                                                from_import=ontology_import)
        response = self.client.get("/ontology/term/MONDO_9990001")
        self.assertContains(response, "SHOWNGENE")
        self.assertNotContains(response, "PANELGENE")

    def test_private_searches_do_not_run(self):
        """ The patient has the term's name, and only the receivers marked public list what they accept """
        response = self._search("zyxomatosis syndrome")
        self.assertNotContains(response, "/patients/")
        categories = {r.preview_category for r in response.context["search_results"].responses}
        self.assertEqual(categories & {"Patient", "Sample", "Classification", "VCF", "Cohort", "Lab", "User"}, set())
        self.assertIn("Variant", categories)

    def test_search_writes_nothing_and_contacts_nobody(self):
        searches = ["GATA2", "3-128205874-T-G", "NM_999999.1:c.1A>G", "NM_001145661.9:c.1A>G", "ENST00000999999",
                    "ENST00000999999.1:c.1A>G", "rs1", "CA999999999", "zyxomatosis", "GATA2:c.1A>G", "NM_001145661.2:c.",
                    "COSV53567516", "HGNC:GATA2", "trisomy 21", "%' OR 1=1", ":", ""]
        for search in searches:
            with self.subTest(search), CaptureQueriesContext(connection) as queries, \
                    mock.patch("requests.sessions.Session.request", side_effect=AssertionError("outbound")) as request, \
                    mock.patch("Bio.Entrez.efetch", side_effect=AssertionError("outbound")) as efetch:
                response = self._search(search)
                self.assertIn(response.status_code, (200, 302))
                self.assertFalse(response.cookies)
                request.assert_not_called()
                efetch.assert_not_called()
            self.assertEqual([], [q["sql"] for q in queries if WRITE_RE.match(q["sql"])])


class LandingPageTest(TestCase):

    def setUp(self):
        cache.clear()

    def test_visitor_gets_a_search_box(self):
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_ON):
            response = self.client.get("/")
        self.assertContains(response, 'id="public-search-form"')

    def test_sign_in_page_without_public_pages(self):
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF):
            self.assertRedirects(self.client.get("/"), reverse("auth_login"), fetch_redirect_response=False)

    def test_logged_in_user_goes_to_their_start_page(self):
        self.client.force_login(User.objects.create_user("landing_page_user"))
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_ON, LOGIN_REDIRECT_URL="/start"):
            self.assertRedirects(self.client.get("/"), "/start", fetch_redirect_response=False)
