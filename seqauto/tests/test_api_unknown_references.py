""" The seqauto API is built up in parts - a post naming an object that hasn't been created yet is a 400
    saying what to create, not a 500 (#2941) """
from django.contrib.auth.models import User
from django.urls import reverse
from rest_framework.test import APITestCase

from seqauto.enums import DataGeneration
from seqauto.models import Experiment
from seqauto.tests.test_extraction_link import make_sequencing_run


class APIUnknownReferenceTest(APITestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.create_superuser(username="api_unknown_reference_user")
        cls.sequencer = make_sequencing_run("API_UNKNOWN_REFERENCE_RUN").sequencer
        cls.experiment = Experiment.objects.create(name="api_unknown_reference_experiment")

    def setUp(self):
        self.client.force_authenticate(user=self.user)

    def _assert_bad_request(self, url_name, payload, expected_message):
        response = self.client.post(reverse(url_name), payload, format="json")
        self.assertEqual(response.status_code, 400, response.content)
        self.assertIn(expected_message, response.content.decode())

    def test_sequencer_with_unknown_model(self):
        payload = {"name": "API_UNKNOWN_MODEL_SEQUENCER",
                   "sequencer_model": {"model": "NoSuchModel", "manufacturer": {"name": "Illumina"},
                                       "data_naming_convention": DataGeneration.MISEQ}}
        self._assert_bad_request("api_sequencer-list", payload, "api/v1/sequencer_model")

    def test_sequencing_run_with_unknown_enrichment_kit(self):
        payload = {"name": "API_UNKNOWN_KIT_RUN", "path": "/data/API_UNKNOWN_KIT_RUN", "sequencer": self.sequencer.pk,
                   "experiment": self.experiment.pk, "enrichment_kit": {"name": "no_such_kit", "version": 1}}
        self._assert_bad_request("api_sequencing_run-list", payload, "api/v1/enrichment_kit")
