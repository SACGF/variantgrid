"""
What the public gene, variant and allele pages (#1360) show someone without a login: reference annotation whose
licence allows it, ClinVar and what was shared publicly - and never a write.
"""
import re

from django.contrib.auth.models import User
from django.core.cache import cache
from django.db import connection
from django.test import TestCase, override_settings
from django.test.utils import CaptureQueriesContext
from django.urls import reverse
from django.utils import timezone

from annotation.clinvar_xml_parser_via_vcv import ClinVarXmlParserViaVCV
from annotation.fake_data import (
    create_fake_clinvar_data,
    create_fake_variant_annotation,
    create_fake_variant_gene_overlaps,
    create_fake_variants,
    get_fake_annotation_version,
)
from annotation.models import (
    ClinVar,
    ClinVarRecord,
    ClinVarRecordCollection,
    VariantAnnotation,
    VariantTranscriptAnnotation,
)
from classification.enums import ShareLevel, SubmissionSource
from classification.models import (
    AlleleOriginGrouping,
    Classification,
    ClassificationGrouping,
    ClassificationModification,
)
from classification.tests.models.test_utils import ClassificationTestUtils
from genes.fake_data import create_fake_transcript_version
from library.django_utils.django_partition import temporary_db_table
from ontology.enums import OntologyService
from ontology.models import OntologyImport, OntologyTerm
from snpdb.enums import AlleleOrigin, AlleleOriginBucket
from snpdb.models import Allele, GenomeBuild, Variant, VariantAllele

PUBLIC_PAGES_ON = {"annotation": True, "gene": True, "variant": True, "ontology": True, "search": True}
WRITE_RE = re.compile(r"\s*(INSERT|UPDATE|DELETE)", re.IGNORECASE)


@override_settings(PUBLIC_PAGES=PUBLIC_PAGES_ON)
class PublicPagesTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        ClassificationTestUtils.setUp()
        cls.lab, cls.user = ClassificationTestUtils.lab_and_user()
        cls.grch37 = GenomeBuild.grch37()
        annotation_version = get_fake_annotation_version(cls.grch37)
        cls.vav = annotation_version.variant_annotation_version
        create_fake_variants(cls.grch37)
        clinvar_version = annotation_version.clinvar_version
        with temporary_db_table(ClinVar, clinvar_version.get_partition_table()):  # what the variants grid reads
            create_fake_clinvar_data(clinvar_version)
            cls.clinvar_variant = ClinVar.objects.get(version=clinvar_version).variant
        other_variants = Variant.objects.filter(Variant.get_no_reference_q()).exclude(pk=cls.clinvar_variant.pk)
        cls.shared_variant, cls.private_variant = other_variants.order_by("pk")[:2]

        transcript_version = create_fake_transcript_version(cls.grch37)
        gene_version = transcript_version.gene_version
        cls.gene_symbol = gene_version.gene_symbol
        create_fake_variant_gene_overlaps(cls.vav, gene_version.gene,
                                          [cls.clinvar_variant, cls.shared_variant, cls.private_variant])

        annotation = create_fake_variant_annotation(cls.shared_variant, cls.vav)
        scores = {"cadd_phred": 31.4159, "gnomad_af": 0.0271828}
        VariantAnnotation.objects.filter(pk=annotation.pk).update(**scores)
        VariantTranscriptAnnotation.objects.create(
            version=cls.vav, variant=cls.shared_variant, annotation_run=annotation.annotation_run,
            gene=gene_version.gene, transcript=transcript_version.transcript, transcript_version=transcript_version,
            cadd_phred=31.4159)

        cls.shared_allele = cls._allele(cls.shared_variant)
        cls._classify(cls.shared_allele, ShareLevel.PUBLIC, "LP")
        cls._classify(cls.shared_allele, ShareLevel.ALL_USERS, "B")
        cls._classify(cls._allele(cls.private_variant), ShareLevel.ALL_USERS, "P")

    @classmethod
    def _allele(cls, variant: Variant) -> Allele:
        return VariantAllele.objects.create(variant=variant, genome_build=cls.grch37, allele=Allele.objects.create(),
                                            origin=AlleleOrigin.IMPORTED_TO_DATABASE).allele

    @classmethod
    def _classify(cls, allele: Allele, share_level: ShareLevel, clinical_significance: str):
        classification = Classification.objects.create(
            lab=cls.lab, user=cls.user, lab_record_id=f"{allele.pk}_{share_level}", allele=allele,
            share_level=share_level, summary={"pathogenicity": {"classification": clinical_significance}})
        modification = ClassificationModification.objects.create(
            classification=classification, user=cls.user, source=SubmissionSource.API, is_last_published=True,
            share_level=share_level)
        allele_origin_grouping, _ = AlleleOriginGrouping.objects.get_or_create(
            allele=allele, allele_origin_bucket=AlleleOriginBucket.GERMLINE)
        ClassificationGrouping.objects.create(
            allele_origin_grouping=allele_origin_grouping, lab=cls.lab, share_level=share_level,
            latest_classification_modification=modification, classification_count=1)

    def setUp(self):
        cache.clear()

    def _page_urls(self) -> list[str]:
        gene_kwargs = {"gene_symbol": self.gene_symbol.pk, "genome_build_name": self.grch37.name}
        return [
            reverse("view_gene_symbol_genome_build", kwargs=gene_kwargs),
            reverse("view_variant", kwargs={"variant_id": self.shared_variant.pk}),
            reverse("view_allele", kwargs={"allele_id": self.shared_allele.pk}),
        ]

    def _grid_rows(self, url_name: str, data: dict, **kwargs) -> list[dict]:
        response = self.client.get(reverse(url_name, kwargs=kwargs), {"draw": 1, "start": 0, "length": 10, **data})
        self.assertEqual(response.status_code, 200)
        return response.json()["data"]

    def test_visit_is_cacheable_and_writes_nothing(self):
        for url in self._page_urls():
            with self.subTest(url=url), CaptureQueriesContext(connection) as queries:
                response = self.client.get(url)
            self.assertEqual(response.status_code, 200)
            self.assertFalse(response.cookies)
            self.assertIn("max-age", response["Cache-Control"])  # one render serves every visitor
            self.assertEqual([], [q["sql"] for q in queries if WRITE_RE.match(q["sql"])])

    def test_login_only_scores_left_out(self):
        url = reverse("view_variant", kwargs={"variant_id": self.shared_variant.pk})
        visitor_page = self.client.get(url)
        self.assertContains(visitor_page, "2.72 %")  # gnomAD is open
        self.assertNotContains(visitor_page, "31.4159")

        self.client.force_login(self.user)
        self.assertContains(self.client.get(url), "31.4159")

    def test_clinvar_records_leave_out_omim_names(self):
        ontology_import = OntologyImport.objects.create(
            import_source="OMIM", filename="fake", context="public_pages_test", hash="fake", processor_version=1,
            processed_date=timezone.now(), completed=True)
        OntologyTerm.objects.create(id="OMIM:999999", ontology_service=OntologyService.OMIM, index=999999,
                                    name="Licensed disease name", from_import=ontology_import)
        collection = ClinVarRecordCollection.objects.create(
            clinvar_variation_id=987654321, last_loaded=timezone.now(),
            parser_version=ClinVarXmlParserViaVCV.PARSER_VERSION)
        ClinVarRecord.objects.create(clinvar_record_collection=collection, record_id="SCV987654321", stars=1,
                                     org_id="1", submitter="Fake submitter", condition="OMIM:999999",
                                     date_last_evaluated=timezone.now().date())
        url = reverse("view_clinvar_records_detail", kwargs={"clinvar_variation_id": collection.pk, "min_stars": 0})
        visitor_records = self.client.get(url)
        self.assertContains(visitor_records, "SCV987654321")
        self.assertContains(visitor_records, "OMIM:999999")
        self.assertNotContains(visitor_records, "Licensed disease name")

        self.client.force_login(self.user)
        self.assertContains(self.client.get(url), "Licensed disease name")

    def test_only_publicly_shared_classifications(self):
        rows = self._grid_rows("public_classification_grouping_datatables", {"allele_id": self.shared_allele.pk})
        self.assertEqual(["LP"], [row["Classification"]["classification"] for row in rows])

    def test_classification_grid_ignores_other_filters(self):
        """ A filter that changed the rows could be used to guess at a record's hidden values """
        url_name = "public_classification_grouping_datatables"
        allele = {"allele_id": self.shared_allele.pk}
        self.assertEqual(self._grid_rows(url_name, allele),
                         self._grid_rows(url_name, {**allele, "id_filter": "no such record", "user": 0,
                                                    "search[value]": "no such record"}))
        self.assertEqual([], self._grid_rows(url_name, {}))

    def test_gene_variants_are_in_clinvar_or_publicly_classified(self):
        rows = self._grid_rows("public_gene_symbol_variants_grid", {}, gene_symbol=self.gene_symbol.pk,
                               genome_build_name=self.grch37.name)
        expected = {reverse("view_variant_genome_build", kwargs={"variant_id": variant.pk,
                                                                 "genome_build_name": self.grch37.name})
                    for variant in (self.clinvar_variant, self.shared_variant)}
        self.assertEqual(expected, {row["id"]["url"] for row in rows})

    def test_gene_variants_clinvar_level_is_not_a_conflicting_records_highest_submission(self):
        kwargs = {"gene_symbol": self.gene_symbol.pk, "genome_build_name": self.grch37.name}
        for clinical_significance, level in (("Likely_pathogenic", "LP"),
                                             ("Conflicting_classifications_of_pathogenicity", None)):
            with self.subTest(clinical_significance=clinical_significance):
                cache.clear()
                ClinVar.objects.filter(variant=self.clinvar_variant).update(
                    clinical_significance=clinical_significance, highest_pathogenicity=4)
                rows = self._grid_rows("public_gene_symbol_variants_grid", {}, **kwargs)
                levels = [row["clinvar__clinical_significance"]["level"] for row in rows
                          if row["clinvar__clinical_significance"]]
                self.assertEqual([level], levels)

    def test_gene_variants_are_paged_in_position_order(self):
        kwargs = {"gene_symbol": self.gene_symbol.pk, "genome_build_name": self.grch37.name}
        first, second = sorted((self.clinvar_variant, self.shared_variant), key=lambda v: v.locus.position)
        for direction, variants in (("asc", [first, second]), ("desc", [second, first])):
            for start, variant in enumerate(variants):
                with self.subTest(direction=direction, start=start):
                    rows = self._grid_rows("public_gene_symbol_variants_grid",
                                           {"start": start, "length": 1, "order[0][column]": 0,
                                            "order[0][dir]": direction}, **kwargs)
                    self.assertEqual([variant.pk], [int(row["id"]["url"].split("/")[-2]) for row in rows])

    def test_gene_variants_are_cached_for_visitors(self):
        url = reverse("public_gene_symbol_variants_grid", kwargs={"gene_symbol": self.gene_symbol.pk,
                                                                  "genome_build_name": self.grch37.name})
        response = self.client.get(url)
        self.assertIn("max-age=3600", response["Cache-Control"])
        self.assertNotIn("no-store", response["Cache-Control"])
        with CaptureQueriesContext(connection) as queries:
            cached = self.client.get(url)
        self.assertEqual(response.json(), cached.json())
        self.assertFalse([q["sql"] for q in queries if "snpdb_variant" in q["sql"]])

    def test_logged_in_user_is_not_served_the_visitors_page(self):
        url = reverse("view_variant", kwargs={"variant_id": self.shared_variant.pk})
        self.client.get(url)
        self.client.force_login(User.objects.create_user("public_pages_user"))
        response = self.client.get(url)
        self.assertContains(response, "31.4159")
        self.assertNotIn("max-age", response.get("Cache-Control", ""))
