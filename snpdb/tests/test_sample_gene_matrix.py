from bs4 import BeautifulSoup
from django.contrib.auth.models import User
from django.test import RequestFactory, TestCase

from annotation.fake_data import get_fake_annotation_version
from annotation.models.models_gene_counts import (
    GeneCountType,
    GeneValue,
    GeneValueCount,
    GeneValueCountCollection,
    SampleAnnotationVersionVariantSource,
)
from genes.fake_data import create_fake_transcript_version
from genes.models import GeneList, GeneListGeneSymbol
from library.guardian_utils import assign_permission_to_user_and_groups
from patients.models import Extraction, Patient, Specimen
from snpdb.fake_data import create_fake_cohort
from snpdb.models import GenomeBuild
from snpdb.views.views_sample_gene_matrix import sample_gene_matrix


class SampleGeneMatrixTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        grch37 = GenomeBuild.grch37()
        cls.user = User.objects.get_or_create(username="sample_gene_matrix_user")[0]
        cohort = create_fake_cohort(cls.user, grch37, name="sample_gene_matrix")
        cls.samples = list(cohort.get_samples().order_by("pk"))

        cls.vav = get_fake_annotation_version(grch37).variant_annotation_version
        transcript_version = create_fake_transcript_version(grch37, release=cls.vav.gene_annotation_release)
        gene = transcript_version.gene_version.gene
        cls.gene_symbol = transcript_version.gene_version.gene_symbol_id

        cls.gene_list = GeneList.objects.create(name="sample_gene_matrix", user=cls.user)
        GeneListGeneSymbol.objects.create(gene_list=cls.gene_list, gene_symbol_id=cls.gene_symbol)

        cls.gene_count_type = GeneCountType.objects.create(name="sample_gene_matrix")
        GeneValue.objects.create(gene_count_type=cls.gene_count_type, label="", rgb="#d9d9d9",
                                 show_counts=False, use_as_empty_value=True)
        hit = GeneValue.objects.create(gene_count_type=cls.gene_count_type, label="hit", rgb="#ff0000")

        proband = cls.samples[0]
        patient = Patient.objects.create(first_name="MATRIX", last_name="PATIENT")
        assign_permission_to_user_and_groups(cls.user, patient)
        proband.patient = patient
        specimen = Specimen.objects.create(patient=patient, reference_id="SPEC1", _age_at_collection_date=42)
        proband.extraction = Extraction.objects.create(specimen=specimen, reference_id="EXT1")
        proband.save()

        for sample in cls.samples:
            source = SampleAnnotationVersionVariantSource.objects.create(sample=sample,
                                                                         variant_annotation_version=cls.vav)
            collection = GeneValueCountCollection.objects.create(source=source,
                                                                 gene_count_type=cls.gene_count_type)
            if sample == proband:
                GeneValueCount.objects.create(collection=collection, gene=gene, value=hit, count=3)

    def _matrix_rows(self) -> dict[str, list[tuple[str, str]]]:
        request = RequestFactory().get("/")
        request.user = self.user
        response = sample_gene_matrix(request, self.vav, self.samples, self.gene_list, self.gene_count_type)
        self.assertEqual(response.status_code, 200)

        table = BeautifulSoup(response.content, "html.parser").find("table", class_="sample-gene-matrix")
        header = [th.get_text(strip=True) for th in table.thead.find_all("th")]
        self.assertEqual(header[1:], [sample.name for sample in self.samples])
        return {tr.th.get_text(strip=True): [(td.get_text(strip=True), td["style"]) for td in tr.find_all("td")]
                for tr in table.tbody.find_all("tr")}

    def test_counts_and_age_fill_their_sample_columns(self):
        """ Integer counts and ages render in the right cells (pandas 3 refused ints in its str columns) """
        rows = self._matrix_rows()
        proband_gene, *other_genes = rows[self.gene_symbol]
        self.assertEqual(proband_gene[0], "3")
        self.assertIn("background-color: #ff0000", proband_gene[1])
        for text, style in other_genes:
            self.assertEqual(text, "")
            self.assertIn("background-color: #d9d9d9", style)
        self.assertEqual([text for text, _ in rows["Age"]], ["42", "", ""])
