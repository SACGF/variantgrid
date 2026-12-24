from unittest import mock

from django.contrib.auth.models import User
from django.core.cache import cache
from django.test import TestCase, override_settings
from django.urls import reverse

from annotation.fake_data import create_fake_variant_annotation, get_fake_annotation_version
from annotation.models import VariantTranscriptAnnotation
from eventlog.models import ViewEvent
from genes.fake_data import create_gata2_transcript_version
from library.django_utils.unittest_utils import prevent_request_warnings
from snpdb.enums import AlleleOrigin
from snpdb.models import Allele, ClinGenAllele, GenomeBuild, VariantAllele
from snpdb.models.models_variant import VariantCoordinate
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant
from variantopedia.citable_urls import (
    MAX_CANONICAL_NAME_LENGTH,
    canonical_variant_path,
    resolve_variant,
)

PUBLIC_PAGES_ON = {"annotation": True, "gene": True, "variant": True, "ontology": True, "search": True}
PUBLIC_PAGES_OFF = dict.fromkeys(PUBLIC_PAGES_ON, False)
BROWSER = "Mozilla/5.0 (X11; Linux x86_64) Gecko/20100101 Firefox/133.0"


@override_settings(PUBLIC_PAGES=PUBLIC_PAGES_ON)
class CitableURLsTest(TestCase):
    """ On GATA2, whose coding start c.1 is GRCh37 3:128205874 on the minus strand """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.grch37()
        cls.vav = get_fake_annotation_version(cls.grch37).variant_annotation_version
        cls.transcript_version = create_gata2_transcript_version(cls.grch37)
        cls.variant = slowly_create_test_variant("3", 128205874, "T", "C", cls.grch37)
        cls.allele = Allele.objects.create(clingen_allele=ClinGenAllele.objects.create(pk=987654, api_response={}))
        VariantAllele.objects.create(variant=cls.variant, genome_build=cls.grch37, allele=cls.allele,
                                     origin=AlleleOrigin.IMPORTED_TO_DATABASE)
        cls.annotation = create_fake_variant_annotation(cls.variant, cls.vav)

    def setUp(self):
        cache.clear()

    def _canonical_transcript(self, hgvs_c: str):
        VariantTranscriptAnnotation.objects.create(
            version=self.vav, variant=self.variant, annotation_run=self.annotation.annotation_run, canonical=True,
            transcript=self.transcript_version.transcript, transcript_version=self.transcript_version, hgvs_c=hgvs_c)

    def _page_canonical(self, url: str) -> str:
        response = self.client.get(url, headers={"User-Agent": BROWSER})
        self.assertEqual(response.status_code, 200, url)
        return response.content.decode().split('<link rel="canonical" href="http://testserver')[1].split('"')[0]

    def test_names_resolve_to_the_variant(self):
        for name in ["3-128205874-T-C", "chr3-128205874-T-C", "NC_000003.11:g.128205874T>C",
                     "NM_001145661.2:c.1A>G", "NM_001145661.2(GATA2):c.1A>G", "CA987654"]:
            with self.subTest(name):
                self.assertEqual(resolve_variant(self.grch37, name), self.variant)

    def test_other_names_resolve_to_nothing(self):
        for name in ["3-128205874-T-G", "99-1-A-C", "NC_000003.12:g.128205874T>C", "NM_001145661.2:c.junk", "CA1",
                     "GATA2", ":", "3-1-" + "A" * 5000 + "-C"]:
            with self.subTest(name[:50]):
                self.assertIsNone(resolve_variant(self.grch37, name))

    def test_unknown_transcript_is_not_looked_up_elsewhere(self):
        with mock.patch("socket.socket.connect", side_effect=AssertionError("outbound")) as connect:
            self.assertIsNone(resolve_variant(self.grch37, "NM_999999.1:c.1A>G"))
        connect.assert_not_called()

    def test_canonical_is_c_hgvs_then_g_hgvs(self):
        self.assertEqual(canonical_variant_path(self.variant, self.grch37),
                         "/variant/GRCh37/NC_000003.11:g.128205874T%3EC")
        self._canonical_transcript("NM_001145661.2:c.1A>G")
        self.assertEqual(canonical_variant_path(self.variant, self.grch37),
                         "/variant/GRCh37/NM_001145661.2:c.1A%3EG")

    def test_a_name_for_another_variant_is_not_canonical(self):
        self._canonical_transcript("NM_001145661.2:c.2T>G")
        self.assertIn("NC_000003.11:g.128205874", canonical_variant_path(self.variant, self.grch37))

    def test_long_name_gives_way_to_the_clingen_allele(self):
        long_hgvs = "NC_000003.11:g.128205874delins" + "A" * MAX_CANONICAL_NAME_LENGTH
        with mock.patch("variantopedia.citable_urls.VariantAnnotation.get_hgvs_g", return_value=long_hgvs):
            self.assertEqual(canonical_variant_path(self.variant, self.grch37), "/variant/GRCh37/CA987654")

    def test_every_url_of_a_variant_declares_the_same_canonical(self):
        canonical = canonical_variant_path(self.variant, self.grch37)
        for url in [canonical, "/variant/GRCh37/3-128205874-T-C",
                    reverse("view_variant", kwargs={"variant_id": self.variant.pk}),
                    reverse("view_allele", kwargs={"allele_id": self.allele.pk})]:
            with self.subTest(url):
                self.assertEqual(self._page_canonical(url), canonical)
        self.assertEqual(self._page_canonical("/genes/view_gene_symbol/GATA2/GRCh37"), "/genes/view_gene_symbol/GATA2")

    def test_name_without_a_build_goes_to_its_build(self):
        response = self.client.get("/variant/NC_000003.11:g.128205874T>C")
        self.assertRedirects(response, "/variant/GRCh37/NC_000003.11:g.128205874T%3EC", fetch_redirect_response=False)

    def test_visit_counts_towards_the_allele_when_served_from_the_cache(self):
        for _ in range(2):
            self.client.get("/variant/GRCh37/3-128205874-T-C", headers={"User-Agent": BROWSER})
        self.assertEqual([self.allele.pk] * 2, [ve.args["allele_id"] for ve in ViewEvent.objects.all()])

    @prevent_request_warnings
    def test_unknown_variant_is_a_404(self):
        self.assertEqual(self.client.get("/variant/GRCh37/3-128205874-T-G").status_code, 404)
        self.assertEqual(self.client.get("/variant/NM_999999.1:c.1A>G").status_code, 404)

    @prevent_request_warnings
    def test_not_served_without_public_pages(self):
        with self.settings(PUBLIC_PAGES=PUBLIC_PAGES_OFF):
            self.client.force_login(User.objects.create_user("citable_urls_user"))
            for url in ["/variant/GRCh37/3-128205874-T-C", "/variant/3-128205874-T-C"]:
                self.assertEqual(self.client.get(url).status_code, 404, url)
            response = self.client.get(reverse("view_variant", kwargs={"variant_id": self.variant.pk}))
            self.assertNotContains(response, "Cite this page")
