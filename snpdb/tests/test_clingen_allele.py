import json
import os
import tempfile
from unittest.mock import call, patch

import requests
from django.db import IntegrityError
from django.test import SimpleTestCase, TestCase, override_settings

from annotation.fake_data import get_fake_annotation_version
from library.genomics.vcf_enums import VCFSymbolicAllele
from snpdb.clingen_allele import (
    ClinGenAlleleAPIException,
    ClinGenAlleleServerException,
    _create_variant_allele_with_new_allele,
    get_clingen_allele,
    get_clingen_allele_for_variant,
    get_variant_allele_for_variant,
    populate_clingen_alleles_for_variants,
    variant_allele_clingen,
)
from snpdb.clingen_allele_api import (
    ClinGenAlleleRegistryAPI,
    ClinGenAlleleRegistryUnavailableException,
)
from snpdb.models import (
    Allele,
    AlleleMergeLog,
    ClinGenAllele,
    GenomeBuild,
    VariantAllele,
    VariantCoordinate,
)
from snpdb.tests.utils.mock_clingen_api import (
    MockClinGenAlleleRegistryAPI,
    MockServerErrorClinGenAlleleRegistryAPI,
)
from snpdb.tests.utils.vcf_testing_utils import (
    create_mock_allele,
    slowly_create_test_variant,
    slowly_create_test_variant_from_coordinate,
)


class ClinGenAlleleTestCase(TestCase):

    @classmethod
    def setUpTestData(cls):
        # We need this as HGVSMatcher (biocommons) needs annotation version / genomes
        super().setUpTestData()
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(grch37)

    def test_server_exception(self):
        """ Server responds with error code """

        with self.assertRaises(ClinGenAlleleServerException):
            get_clingen_allele("CA000072", clingen_api=MockServerErrorClinGenAlleleRegistryAPI())

    def test_api_exception(self):
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        # rs6025 is reference base in 38, so gives - NoConsistentAlignment
        variant_rs6025 = slowly_create_test_variant("1", 169519049, "T", "C", grch37)

        with self.assertRaises(ClinGenAlleleAPIException):
            get_clingen_allele_for_variant(grch37, variant_rs6025, clingen_api=MockClinGenAlleleRegistryAPI())

    def _get_variant_allele_failed_clingen(self):
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        variant = slowly_create_test_variant("3", 128198980, 'A', 'T', grch37)

        clingen_api_fail = MockServerErrorClinGenAlleleRegistryAPI()
        return variant_allele_clingen(grch37, variant, clingen_api=clingen_api_fail)

    def test_fail_then_retry_success(self):
        variant_allele = self._get_variant_allele_failed_clingen()
        self.assertIsNone(variant_allele.allele.clingen_allele, "Allele.clingen_allele not set after API failure")
        # Attempt to retry this time with success
        clingen_api_success = MockClinGenAlleleRegistryAPI()
        variant_allele = variant_allele_clingen(variant_allele.genome_build, variant_allele.variant,
                                                existing_variant_allele=variant_allele,
                                                clingen_api=clingen_api_success)
        self.assertIsNotNone(variant_allele.allele.clingen_allele, "Allele.clingen_allele set after API success")
        self.assertIsNone(variant_allele.clingen_error, "VariantAllele.clingen_error cleared after API success")

    def test_fail_then_retry_success_existing_allele(self):
        # Used to have a "ValueError: Cannot assign" due to assigning an Allele field a VariantAllele
        clingen_api_success = MockClinGenAlleleRegistryAPI()
        # Existing Allele w/clingen_allele - should be merged
        clingen_allele = get_clingen_allele("CA10617208", clingen_api=clingen_api_success)
        variant_allele = self._get_variant_allele_failed_clingen()

        variant_allele = variant_allele_clingen(variant_allele.genome_build, variant_allele.variant,
                                                existing_variant_allele=variant_allele,
                                                clingen_api=clingen_api_success)
        self.assertEqual(clingen_allele.allele, variant_allele.allele, "Alleles merged")

    def _populate_variant_with_allele_missing_clingen(self) -> VariantAllele:
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        variant = slowly_create_test_variant("3", 128198980, 'A', 'T', grch37)
        create_mock_allele(variant, grch37)
        populate_clingen_alleles_for_variants(grch37, [variant], clingen_api=MockClinGenAlleleRegistryAPI())
        return VariantAllele.objects.get(variant=variant, genome_build=grch37)

    def test_populate_links_allele_missing_clingen(self):
        variant_allele = self._populate_variant_with_allele_missing_clingen()
        self.assertEqual(str(variant_allele.allele.clingen_allele), "CA10617208")

    def test_populate_server_error_stored_then_retried(self):
        """ A server error doesn't raise: the VariantAllele stores a ServerError, and the next populate retries it """
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        variant = slowly_create_test_variant("3", 128198980, 'A', 'T', grch37)
        populate_clingen_alleles_for_variants(grch37, [variant], clingen_api=MockServerErrorClinGenAlleleRegistryAPI())
        variant_allele = VariantAllele.objects.get(variant=variant, genome_build=grch37)
        self.assertEqual(variant_allele.clingen_error["errorType"], ClinGenAllele.CLINGEN_ALLELE_SERVER_ERROR_TYPE)

        populate_clingen_alleles_for_variants(grch37, [variant], clingen_api=MockClinGenAlleleRegistryAPI())
        variant_allele.refresh_from_db()
        self.assertEqual(str(variant_allele.allele.clingen_allele), "CA10617208")
        self.assertIsNone(variant_allele.clingen_error)

    def test_populate_merges_into_allele_already_owning_clingen(self):
        # ClinGen ID is unique on Allele, so the one it returns for the Variant's Allele may already be taken
        clingen_allele = get_clingen_allele("CA10617208", clingen_api=MockClinGenAlleleRegistryAPI())
        variant_allele = self._populate_variant_with_allele_missing_clingen()
        self.assertEqual(variant_allele.allele, clingen_allele.allele)
        self.assertTrue(AlleleMergeLog.objects.filter(new_allele=clingen_allele.allele, success=True).exists())


class ClinGenAlleleNeverRegisteredTestCase(TestCase):
    """ Variants that can never get a ClinGenAllele used to collect a new Allele per call - #1361 / #1844 """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(cls.grch37)
        # 1bp over the ClinGen limit, so clingen_allele_skip_reason() will always refuse it
        variant_coordinate = VariantCoordinate(chrom="3", position=128198980, ref="A",
                                               alt=VCFSymbolicAllele.DEL,
                                               svlen=-(ClinGenAllele.CLINGEN_ALLELE_MAX_ALLELE_SIZE + 1))
        cls.variant = slowly_create_test_variant_from_coordinate(variant_coordinate, cls.grch37)

    def _populate(self):
        populate_clingen_alleles_for_variants(self.grch37, [self.variant],
                                              clingen_api=MockClinGenAlleleRegistryAPI())

    def test_populate_creates_one_allele_for_new_never_clingen_variant(self):
        self.assertIsNotNone(self.variant.clingen_allele_skip_reason())
        self._populate()
        variant_allele = VariantAllele.objects.get(variant=self.variant, genome_build=self.grch37)
        self.assertIsNone(variant_allele.clingen_error)
        self.assertIsNone(variant_allele.allele.clingen_allele)

    def test_populate_never_clingen_variant_is_idempotent(self):
        for _ in range(3):
            self._populate()

        va_qs = VariantAllele.objects.filter(variant=self.variant, genome_build=self.grch37)
        self.assertEqual(va_qs.count(), 1)
        self.assertEqual(Allele.objects.filter(variantallele__variant=self.variant).distinct().count(), 1)

    def test_populate_repeated_variant_in_one_call(self):
        populate_clingen_alleles_for_variants(self.grch37, [self.variant, self.variant],
                                              clingen_api=MockClinGenAlleleRegistryAPI())
        self.assertEqual(VariantAllele.objects.filter(variant=self.variant).count(), 1)
        self.assertEqual(Allele.objects.count(), 1)

    @override_settings(CLINGEN_ALLELE_REGISTRY_LOGIN=None)
    def test_get_variant_allele_for_variant_creates_then_reuses(self):
        variant_allele = get_variant_allele_for_variant(self.grch37, self.variant)
        self.assertEqual(Allele.objects.count(), 1)

        again = get_variant_allele_for_variant(self.grch37, self.variant)
        self.assertEqual(again.pk, variant_allele.pk)
        self.assertEqual(Allele.objects.count(), 1)

    @override_settings(CLINGEN_ALLELE_REGISTRY_LOGIN=None)
    def test_create_variant_allele_uses_the_race_winners_link(self):
        winning_allele = create_mock_allele(self.variant, self.grch37)
        with patch.object(VariantAllele.objects, "create", side_effect=IntegrityError):
            variant_allele = _create_variant_allele_with_new_allele(self.variant, self.grch37)

        self.assertEqual(variant_allele.allele, winning_allele)
        # The Allele we made before losing the race is gone, rather than left with nothing pointing at it
        self.assertEqual(Allele.objects.count(), 1)


@override_settings(CLINGEN_ALLELE_REGISTRY_LOGIN="login", CLINGEN_ALLELE_REGISTRY_PASSWORD="password")
@patch("snpdb.clingen_allele_api.time.sleep")
@patch("snpdb.clingen_allele_api.requests.put")
class ClinGenAlleleRegistryAPIRetryTestCase(SimpleTestCase):
    URL = "http://reg.genome.network/alleles?file=hgvs"

    def setUp(self):
        failure_dir = tempfile.TemporaryDirectory()
        self.addCleanup(failure_dir.cleanup)
        self.api = ClinGenAlleleRegistryAPI(os.path.join(failure_dir.name, "failure.json"))

    def _response(self, status_code: int, content: bytes) -> requests.Response:
        response = requests.Response()
        response.status_code = status_code
        response._content = content
        response.url = self.URL
        response.request = requests.Request("PUT", self.URL).prepare()
        return response

    def _put(self):
        return self.api._put(self.URL, "NC_000001.10:g.100A>G", chunk_size=1)

    def test_retries_gateway_and_connection_errors(self, mock_put, mock_sleep):
        api_response = [{"@id": "http://reg.genome.network/allele/CA123"}]
        mock_put.side_effect = [
            self._response(502, b"<html>Bad Gateway</html>"),
            requests.ConnectionError("Connection refused"),
            self._response(200, json.dumps(api_response).encode()),
        ]
        self.assertEqual(self._put(), api_response)
        self.assertEqual(mock_put.call_count, 3)
        self.assertEqual(mock_sleep.call_args_list, [call(5), call(10)])

    def test_gives_up_after_attempts(self, mock_put, mock_sleep):
        mock_put.side_effect = requests.ReadTimeout("Read timed out")
        with self.assertRaises(ClinGenAlleleRegistryUnavailableException):
            self._put()
        self.assertEqual(mock_put.call_count, self.api.max_attempts)

    def test_single_attempt_fails_fast(self, mock_put, mock_sleep):
        self.api.max_attempts = 1
        mock_put.return_value = self._response(504, b"<html>Gateway Timeout</html>")
        with self.assertRaisesMessage(ClinGenAlleleRegistryUnavailableException, "try again later"):
            self._put()
        self.assertEqual(mock_put.call_count, 1)
        mock_sleep.assert_not_called()

    def test_internal_server_error_not_retried(self, mock_put, mock_sleep):
        """ The registry returns 500 for input it can't handle, which will fail the same way again """
        mock_put.return_value = self._response(500, json.dumps({"message": "Unknown reference"}).encode())
        with self.assertRaises(ClinGenAllele.ClinGenAlleleRegistryException):
            self._put()
        self.assertEqual(mock_put.call_count, 1)
        mock_sleep.assert_not_called()

    def test_request_level_error_with_200_raises_server_exception(self, mock_put, mock_sleep):
        """ Not a list of per-line results, so callers mustn't iterate it (that gave the dict's keys) """
        error = {"description": "Access denied", "errorType": "AuthorizationError", "message": "No privileges"}
        mock_put.return_value = self._response(200, json.dumps(error).encode())
        with self.assertRaises(ClinGenAlleleServerException) as cm:
            list(self.api.hgvs_put(["NC_000001.10:g.100A>G"]))
        self.assertEqual(cm.exception.response_json, error)
        mock_sleep.assert_not_called()


class ClinGenAlleleProteinHGVSTestCase(SimpleTestCase):
    """ #3016 - ClinGen gives an intronic variant's proteinEffect as a nucleotide change """

    @staticmethod
    def _clingen_allele(protein_hgvs: str) -> ClinGenAllele:
        transcript_allele = {"hgvs": ["NM_000546.6:c.782+58C>A"], "proteinEffect": {"hgvs": protein_hgvs}}
        return ClinGenAllele(api_response={"transcriptAlleles": [transcript_allele]})

    def test_protein_change_is_returned(self):
        clingen_allele = self._clingen_allele("NP_000537.3:p.Arg273His")
        self.assertEqual("NP_000537.3:p.Arg273His", clingen_allele.get_p_hgvs("NM_000546.6"))

    def test_nucleotide_change_is_not_a_protein_change(self):
        clingen_allele = self._clingen_allele("NP_000537.3:n.782+58C>A")
        self.assertIsNone(clingen_allele.get_p_hgvs("NM_000546.6"))
        self.assertIsNone(clingen_allele.get_p_hgvs("NM_000546.5", match_version=False))
