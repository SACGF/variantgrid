from django.conf import settings
from django.contrib.auth.models import Group, User
from django.test import TestCase
from django.urls import reverse
from django.utils.html import escape
from rest_framework.test import APITestCase

from genes.canonical_transcripts.create_canonical_transcripts import import_gene_table
from genes.fake_data import create_fake_transcript_version
from genes.models import GeneList
from library.guardian_utils import assign_permission_to_user_and_groups, public_group
from seqauto.enums import EnrichmentKitType
from seqauto.models import EnrichmentKit
from snpdb.enums import VariantOrigin
from snpdb.models import GenomeBuild

GENE_TABLE = (b"#gene\tChosenTranscript\tCanonicalTranscript\tAllTranscripts\n"
              b"RUNX1\t\tENST00000300305.7\tENST00000300305.7\n"
              b"AGENTTESTGENE1\tENST00000999999.1\tENST00000999998.1\tENST00000999999.1\n")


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
        cls.collection, _ = import_gene_table(cls.pipeline_user, cls.genome_build, GENE_TABLE, "agent_test_kit.tsv")

    def setUp(self):
        super().setUp()
        self.enrichment_kit = EnrichmentKit.objects.create(name="agent_test_kit_setup")


class EnrichmentKitSetupAPITest(EnrichmentKitSetupTestMixin, APITestCase):

    def setUp(self):
        super().setUp()
        self.client.force_authenticate(user=self.pipeline_user)
        self.url = reverse("api_enrichment_kit-detail", kwargs={"pk": self.enrichment_kit.pk})

    def test_canonical_transcripts_and_their_gene_list(self):
        response = self.client.patch(self.url, {"canonical_transcript_collection": self.collection.pk,
                                                "gene_list_from_canonical_transcripts": True}, format="json")
        self.assertEqual(response.status_code, 200, response.content)
        # RUNX1's transcript is on this server, the other gene's isn't
        self.assertEqual(response.data["canonical_transcripts_matched"],
                         {"rows": 2, "gene_symbols": 1, "transcripts": 1, "transcript_versions": 1})

        self.enrichment_kit.refresh_from_db()
        self.assertEqual(self.enrichment_kit.canonical_transcript_collection, self.collection)
        gene_list = self.enrichment_kit.gene_list
        self.assertEqual(response.data["gene_list"]["pk"], gene_list.pk)
        self.assertEqual(set(gene_list.genelistgenesymbol_set.values_list("original_name", flat=True)),
                         {"RUNX1", "AGENTTESTGENE1"})
        # The kit's, not the private list of whoever set it up
        self.assertNotEqual(gene_list.user, self.pipeline_user)
        self.assertTrue(GeneList.filter_for_user(self.reader).filter(pk=gene_list.pk).exists())

    def test_gene_list_needs_canonical_transcripts(self):
        response = self.client.patch(self.url, {"gene_list_from_canonical_transcripts": True}, format="json")
        self.assertEqual(response.status_code, 400)
        self.enrichment_kit.refresh_from_db()
        self.assertIsNone(self.enrichment_kit.gene_list)

    def test_settings(self):
        response = self.client.patch(self.url, {"enrichment_kit_type": "Capture", "sample_variants_type": "somatic_only",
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

    def test_gene_list_and_canonical_transcripts_must_be_readable(self):
        private_gene_list = GeneList.objects.create(name="agent_test_private_list", user=self.reader)
        private_collection, _ = import_gene_table(self.reader, self.genome_build, GENE_TABLE, "agent_test_private.tsv")
        for private_setting in [{"gene_list": private_gene_list.pk},
                                {"canonical_transcript_collection": private_collection.pk}]:
            response = self.client.patch(self.url, private_setting, format="json")
            self.assertEqual(response.status_code, 400, private_setting)

    def test_reader_cannot_change_settings(self):
        self.client.force_authenticate(user=self.reader)
        self.assertEqual(self.client.patch(self.url, {"obsolete": True}, format="json").status_code, 403)


class EnrichmentKitSetupPageTest(EnrichmentKitSetupTestMixin, TestCase):

    def setUp(self):
        super().setUp()
        self.url = reverse("view_enrichment_kit", kwargs={"pk": self.enrichment_kit.pk})

    def test_admin_sets_canonical_transcripts_and_their_gene_list(self):
        self.client.force_login(User.objects.create_superuser(username="kit_setup_admin"))
        response = self.client.post(self.url, {"canonical_transcript_collection": self.collection.pk,
                                               "gene_list_from_canonical_transcripts": "on",
                                               "sample_variants_type": VariantOrigin.UNKNOWN})
        self.assertEqual(response.status_code, 302, response.context and response.context["settings_form"].errors)
        self.enrichment_kit.refresh_from_db()
        self.assertEqual(self.enrichment_kit.canonical_transcript_collection, self.collection)
        self.assertEqual(self.enrichment_kit.gene_list.genelistgenesymbol_set.count(), 2)

    def test_only_admin_can_change_settings(self):
        self.client.force_login(self.pipeline_user)  # Writes kits through the API, not the page
        response = self.client.post(self.url, {"obsolete": "on"})
        self.assertEqual(response.status_code, 403)
        self.enrichment_kit.refresh_from_db()
        self.assertFalse(self.enrichment_kit.obsolete)

    def test_links_only_what_the_user_can_open(self):
        """ Anyone can view a kit, but its gene list and canonical transcripts have their own permissions """
        gene_list = GeneList.objects.create(name="agent_test_kit_list", user=self.pipeline_user)
        assign_permission_to_user_and_groups(self.pipeline_user, gene_list)
        self.enrichment_kit.gene_list = gene_list
        self.enrichment_kit.canonical_transcript_collection = self.collection
        self.enrichment_kit.save()

        for user, can_open in [(self.pipeline_user, True), (self.reader, False)]:
            self.client.force_login(user)
            response = self.client.get(self.url)
            for obj in [gene_list, self.collection]:
                with self.subTest(user=user.username, obj=str(obj)):
                    self.assertContains(response, escape(str(obj)))
                    self.assertEqual(f'href="{obj.get_absolute_url()}"' in response.content.decode(), can_open)
                    self.assertEqual(self.client.get(obj.get_absolute_url()).status_code, 200 if can_open else 403)
