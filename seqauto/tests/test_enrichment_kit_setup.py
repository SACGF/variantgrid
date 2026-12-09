import os

from django.conf import settings
from django.contrib.auth.models import Group, User
from django.core.files.uploadedfile import SimpleUploadedFile
from django.test import TestCase
from django.urls import reverse
from rest_framework.test import APITestCase

from genes.fake_data import create_fake_transcript_version
from genes.models import CanonicalTranscriptCollection, GeneList
from library.guardian_utils import public_group
from seqauto.enums import EnrichmentKitType
from seqauto.models import EnrichmentKit
from snpdb.enums import VariantOrigin
from snpdb.models import GenomeBuild

GENE_TABLE_DIR = os.path.join(settings.BASE_DIR, "seqauto", "test_data", "gene_table")


def gene_table_upload(filename: str, upload_name: str = None) -> SimpleUploadedFile:
    with open(os.path.join(GENE_TABLE_DIR, filename), "rb") as f:
        return SimpleUploadedFile(upload_name or filename, f.read(), content_type="text/tab-separated-values")


class EnrichmentKitSetupTestMixin:
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.grch38()
        create_fake_transcript_version(cls.genome_build)  # RUNX1 ENST00000300305.7
        cls.reader = User.objects.create_user(username="kit_setup_reader")
        public_group().user_set.add(cls.reader)  # As a new user is outside tests (snpdb's user_post_save_handler)
        cls.pipeline_user = User.objects.create_user(username="kit_setup_pipeline")
        cls.pipeline_user.groups.add(Group.objects.get_or_create(name=settings.SEQAUTO_API_WRITE_GROUP)[0])

    def setUp(self):
        super().setUp()
        self.enrichment_kit = EnrichmentKit.objects.create(name="agent_test_kit_setup")


class EnrichmentKitSetupAPITest(EnrichmentKitSetupTestMixin, APITestCase):

    def _upload(self, filename, upload_name=None, **data):
        url = reverse("api_enrichment_kit-gene-table", kwargs={"pk": self.enrichment_kit.pk})
        data = {"gene_table": gene_table_upload(filename, upload_name), "genome_build": "GRCh38", **data}
        return self.client.post(url, data, format="multipart")

    def test_gene_table_sets_canonical_transcripts_and_gene_list(self):
        self.client.force_authenticate(user=self.pipeline_user)
        response = self._upload("gene_table_ensembl.tsv")
        self.assertEqual(response.status_code, 200, response.content)
        collection_data = response.data["canonical_transcript_collection"]
        self.assertTrue(collection_data["created"])
        # RUNX1's transcript (from CanonicalTranscript, as ChosenTranscript is blank) is on this server, the other isn't
        self.assertEqual(collection_data["matched"],
                         {"rows": 2, "gene_symbols": 1, "transcripts": 1, "transcript_versions": 1})

        self.enrichment_kit.refresh_from_db()
        collection = self.enrichment_kit.canonical_transcript_collection
        self.assertEqual(collection.pk, collection_data["pk"])
        self.assertEqual(collection.annotation_consortium, "E")  # From the accessions

        gene_list = self.enrichment_kit.gene_list
        self.assertEqual(gene_list.pk, response.data["gene_list"])
        self.assertEqual(set(gene_list.genelistgenesymbol_set.values_list("original_name", flat=True)),
                         {"RUNX1", "AGENTTESTGENE1"})
        self.assertNotEqual(gene_list.user, self.pipeline_user)
        self.assertTrue(GeneList.filter_for_user(self.reader).filter(pk=gene_list.pk).exists())

        # Same file again re-uses the collection, and leaves the kit's gene list alone now it has one
        response = self._upload("gene_table_ensembl.tsv")
        self.assertFalse(response.data["canonical_transcript_collection"]["created"])
        self.assertEqual(response.data["canonical_transcript_collection"]["pk"], collection.pk)
        self.assertIsNone(response.data["gene_list"])
        self.assertEqual(GeneList.objects.filter(name=gene_list.name).count(), 1)

    def test_changed_gene_table_leaves_old_collection(self):
        """ A collection is the file's contents, not its name: the one other kits and analyses use stays """
        self.client.force_authenticate(user=self.pipeline_user)
        old_pk = self._upload("gene_table_ensembl.tsv", upload_name="kit.tsv").data["canonical_transcript_collection"]["pk"]
        other_kit = EnrichmentKit.objects.create(name="agent_test_other_kit", canonical_transcript_collection_id=old_pk)

        with open(os.path.join(GENE_TABLE_DIR, "gene_table_ensembl.tsv"), "rb") as f:
            changed = f.read().replace(b"AGENTTESTGENE1", b"AGENTTESTGENE2")
        url = reverse("api_enrichment_kit-gene-table", kwargs={"pk": self.enrichment_kit.pk})
        response = self.client.post(url, {"gene_table": SimpleUploadedFile("kit.tsv", changed), "genome_build": "GRCh38"},
                                    format="multipart")
        self.assertTrue(response.data["canonical_transcript_collection"]["created"])
        self.assertNotEqual(response.data["canonical_transcript_collection"]["pk"], old_pk)
        other_kit.refresh_from_db()
        self.assertEqual(other_kit.canonical_transcript_collection_id, old_pk)

    def test_gene_table_with_mixed_consortia_is_rejected(self):
        self.client.force_authenticate(user=self.pipeline_user)
        response = self._upload("gene_table_mixed_consortia.tsv")
        self.assertEqual(response.status_code, 400)
        self.assertFalse(CanonicalTranscriptCollection.objects.exists())

    def test_reader_cannot_upload_gene_table(self):
        self.client.force_authenticate(user=self.reader)
        self.assertEqual(self._upload("gene_table_ensembl.tsv").status_code, 403)

    def test_settings(self):
        self.client.force_authenticate(user=self.pipeline_user)
        url = reverse("api_enrichment_kit-detail", kwargs={"pk": self.enrichment_kit.pk})
        response = self.client.patch(url, {"enrichment_kit_type": "Capture", "sample_variants_type": "somatic_only",
                                           "manufacturer": "agent_test_manufacturer", "min_coverage": 50},
                                     format="json")
        self.assertEqual(response.status_code, 200, response.content)
        self.assertEqual(response.data["enrichment_kit_type"], "Capture")
        self.enrichment_kit.refresh_from_db()
        self.assertEqual(self.enrichment_kit.enrichment_kit_type, EnrichmentKitType.CAPTURE)
        self.assertEqual(self.enrichment_kit.sample_variants_type, VariantOrigin.SOMATIC_ONLY)
        self.assertEqual(self.enrichment_kit.manufacturer.name, "agent_test_manufacturer")
        self.assertEqual(self.enrichment_kit.min_coverage, 50)

        # A POST of a kit that exists updates the settings it sends
        response = self.client.post(reverse("api_enrichment_kit-list"),
                                    {"name": self.enrichment_kit.name, "version": 1, "obsolete": True}, format="json")
        self.assertEqual(response.status_code, 201, response.content)
        self.enrichment_kit.refresh_from_db()
        self.assertTrue(self.enrichment_kit.obsolete)
        self.assertEqual(self.enrichment_kit.min_coverage, 50)

    def test_settings_gene_list_must_be_readable(self):
        private_gene_list = GeneList.objects.create(name="agent_test_private_list", user=self.reader)
        self.client.force_authenticate(user=self.pipeline_user)
        url = reverse("api_enrichment_kit-detail", kwargs={"pk": self.enrichment_kit.pk})
        response = self.client.patch(url, {"gene_list": private_gene_list.pk}, format="json")
        self.assertEqual(response.status_code, 400)


class EnrichmentKitSetupPageTest(EnrichmentKitSetupTestMixin, TestCase):

    def test_upload_gene_table(self):
        self.client.force_login(User.objects.create_superuser(username="kit_setup_admin"))
        url = reverse("view_enrichment_kit", kwargs={"pk": self.enrichment_kit.pk})
        response = self.client.post(url, {"upload-gene-table": "", "genome_build": self.genome_build.pk,
                                          "gene_table": gene_table_upload("gene_table_ensembl.tsv")})
        self.assertEqual(response.status_code, 302)
        self.enrichment_kit.refresh_from_db()
        self.assertIsNotNone(self.enrichment_kit.canonical_transcript_collection)
        self.assertIsNone(self.enrichment_kit.gene_list)  # Box left unticked

    def test_only_admin_can_change_settings(self):
        self.client.force_login(self.pipeline_user)  # Writes kits through the API, not the page
        url = reverse("view_enrichment_kit", kwargs={"pk": self.enrichment_kit.pk})
        response = self.client.post(url, {"save-settings": "", "obsolete": "on"})
        self.assertEqual(response.status_code, 403)
        self.enrichment_kit.refresh_from_db()
        self.assertFalse(self.enrichment_kit.obsolete)
