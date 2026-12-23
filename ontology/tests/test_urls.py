import json
import unittest

from django.contrib.auth.models import User
from django.urls import reverse
from django.utils import timezone

from genes.fake_data import create_fake_transcript_version
from library.django_utils.unittest_utils import URLTestCase
from library.guardian_utils import assign_permission_to_user_and_groups
from ontology.enums import OntologyService
from ontology.models import OntologyImport, OntologyTerm
from ontology.tests.test_data_ontology import create_test_ontology_version
from patients.models import Patient
from patients.models.models_phenotype import (
    PhenotypeDescription,
    TextPhenotype,
    TextPhenotypeMatch,
    TextPhenotypeSentence,
)
from snpdb.models import VCF, GenomeBuild, Sample


class Test(URLTestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()

        cls.user = User.objects.get_or_create(username='testuser')[0]
        ontology_import = OntologyImport.objects.get_or_create(import_source="fake", processed_date=timezone.now())[0]
        cls.hpo = OntologyTerm.objects.get_or_create(id="HP:0001061", name="fake hpo term", from_import=ontology_import,
                                                     index=1061, ontology_service=OntologyService.HPO)[0]
        cls.omim = OntologyTerm.objects.get_or_create(id="OMIM:000001", name="fake omim term", from_import=ontology_import,
                                                      index=1, ontology_service=OntologyService.OMIM)[0]
        index = 1

        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        transcript_version = create_fake_transcript_version(grch37)
        cls.gene_symbol = transcript_version.gene_version.gene_symbol
        index += 1
        _ = OntologyTerm.objects.get_or_create(id="HGNC:10471", name=cls.gene_symbol, from_import=ontology_import,
                                               index=index, ontology_service=OntologyService.HGNC)[0]

        create_test_ontology_version()

    def testUrls(self):
        """ No permissions to test """
        URL_NAMES_AND_KWARGS = [
            # API
            ("api_ontology_term_gene_list", {"term": self.omim.url_safe_id}, 200),
            ("api_view_gene_disease_relationship", {"gene_symbol": self.gene_symbol}, 200),
            # A symbol with no HGNC record is empty relations, not an error (#999)
            ("api_view_gene_disease_relationship", {"gene_symbol": "NOTAGENE123"}, 200),
        ]
        self._test_urls(URL_NAMES_AND_KWARGS, self.user)

    def test_term_page_lists_only_samples_the_user_can_view(self):
        """ A sample takes its VCF's permissions, so seeing a patient doesn't mean seeing all of its samples """
        patient = Patient.objects.create(patient_code="ONTOLOGY_PAT")
        assign_permission_to_user_and_groups(self.user, patient)
        text_phenotype = TextPhenotype.objects.create(text="ontology page")
        description = PhenotypeDescription.objects.create(patient=patient, original_text=text_phenotype.text)
        TextPhenotypeSentence.objects.create(phenotype_description=description, text_phenotype=text_phenotype,
                                             sentence_offset=0)
        TextPhenotypeMatch.objects.create(text_phenotype=text_phenotype, ontology_term=self.hpo,
                                          offset_start=0, offset_end=len(text_phenotype.text))
        vcf_owner = User.objects.create(username="ontology_vcf_owner")
        for owner, name in [(self.user, "own_sample"), (vcf_owner, "other_lab_sample")]:
            vcf = VCF.objects.create(name=f"{name}_vcf", genotype_samples=1, user=owner, date=timezone.now(),
                                     genome_build=GenomeBuild.get_name_or_alias("GRCh37"))
            assign_permission_to_user_and_groups(owner, vcf)
            Sample.objects.create(name=name, vcf=vcf, patient=patient)

        self.client.force_login(self.user)
        response = self.client.get(self.hpo.get_absolute_url())
        self.assertContains(response, patient.code)
        self.assertContains(response, "own_sample")
        self.assertNotContains(response, "other_lab_sample")

    def test_gene_disease_relationship_unknown_symbol_is_empty(self):
        """ #999 - GeneGrid GenCC column for a symbol with no HGNC record """
        self.client.force_login(self.user)
        url = reverse("api_view_gene_disease_relationship", kwargs={"gene_symbol": "NOTAGENE123"})
        response = self.client.get(url)
        self.assertEqual(response.status_code, 200)
        self.assertEqual([], json.loads(response.content))

    def testAutocompleteUrls(self):
        AUTOCOMPLETE_URLS = [
            ('hpo_autocomplete', self.hpo, {"q": self.hpo.name}),
            ('omim_autocomplete', self.omim, {"q": self.omim.name}),
            # Bare index and un-padded prefixed id both find the term
            ('hpo_autocomplete', self.hpo, {"q": str(self.hpo.index)}),
            ('hpo_autocomplete', self.hpo, {"q": f"HPO:{self.hpo.index}"}),
            ('omim_autocomplete', self.omim, {"q": str(self.omim.index)}),
            # Digits anywhere in the id, bare or prefixed (HP:0001061)
            ('hpo_autocomplete', self.hpo, {"q": "106"}),
            ('hpo_autocomplete', self.hpo, {"q": "HP:106"}),
            # Each word matched separately, in any order
            ('omim_autocomplete', self.omim, {"q": "term  fake"}),
        ]
        self._test_autocomplete_urls(AUTOCOMPLETE_URLS, self.user, True)
        # The index of one term is not another term
        self._test_autocomplete_urls([('omim_autocomplete', self.omim, {"q": str(self.hpo.index)})], self.user, False)
        # Every word has to be in the name
        self._test_autocomplete_urls([('omim_autocomplete', self.omim, {"q": "fake hpo"})], self.user, False)


if __name__ == "__main__":
    unittest.main()
