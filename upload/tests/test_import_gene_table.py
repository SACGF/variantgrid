""" An uploaded GeneTable becomes a CanonicalTranscriptCollection (#3005) """
import os

from django.conf import settings
from django.contrib.auth.models import User
from django.core.files.uploadedfile import SimpleUploadedFile
from django.test import TestCase
from django.urls import reverse
from rest_framework.test import APIClient

from genes.fake_data import create_fake_transcript_version
from genes.models import CanonicalTranscriptCollection
from snpdb.enums import ImportSource, ProcessingStatus
from snpdb.models import GenomeBuild
from upload.enums import UploadedFileTypes
from upload.models import FileUpload, UploadedGeneTable, UploadPipeline
from upload.upload_processing import process_uploaded_file
from upload.uploaded_file_type import get_uploaded_file_type

GENE_TABLE_DIR = os.path.join(settings.BASE_DIR, "upload", "test_data", "gene_table")


def _gene_table_bytes(filename: str) -> bytes:
    with open(os.path.join(GENE_TABLE_DIR, filename), "rb") as f:
        return f.read()


class ImportGeneTableTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        create_fake_transcript_version(GenomeBuild.grch38())  # RUNX1 ENST00000300305.7
        cls.user = User.objects.create_user(username="gene_table_user")
        cls.other_user = User.objects.create_user(username="gene_table_other_user")

    def _upload(self, user, data: bytes, name="kit.tsv", genome_build="GRCh38") -> UploadPipeline:
        """ As the upload page and API do: the type comes off the file's contents """
        metadata = {"genome_build": genome_build} if genome_build else {}
        file_upload = FileUpload.objects.create(user=user, name=name, file_field=SimpleUploadedFile(name, data),
                                                import_source=ImportSource.WEB_UPLOAD, metadata=metadata)
        self.addCleanup(os.unlink, file_upload.get_filename())
        file_upload.file_type = get_uploaded_file_type(file_upload, name)
        file_upload.save()
        upload_pipeline, _ = process_uploaded_file(file_upload, run_async=False)
        return UploadPipeline.objects.get(pk=upload_pipeline.pk)

    @staticmethod
    def _collection(upload_pipeline: UploadPipeline) -> CanonicalTranscriptCollection:
        return UploadedGeneTable.objects.get(file_upload=upload_pipeline.file_upload).canonical_transcript_collection

    def test_gene_table_becomes_canonical_transcripts(self):
        upload_pipeline = self._upload(self.user, _gene_table_bytes("gene_table_ensembl.tsv"))
        # Not the gene list a tsv of gene symbols would otherwise be
        self.assertEqual(upload_pipeline.file_upload.file_type, UploadedFileTypes.GENE_TABLE)
        self.assertEqual(upload_pipeline.status, ProcessingStatus.SUCCESS, upload_pipeline.progress_status)

        collection = self._collection(upload_pipeline)
        self.assertEqual(collection.user, self.user)
        self.assertEqual(collection.genome_build, GenomeBuild.grch38())
        self.assertEqual(collection.annotation_consortium, "E")  # From the accessions
        # RUNX1's transcript (from CanonicalTranscript, as ChosenTranscript is blank) is on this server, the other isn't
        self.assertEqual(collection.get_match_counts().as_dict(),
                         {"rows": 2, "gene_symbols": 1, "transcripts": 1, "transcript_versions": 1})

    def test_collection_is_the_files_contents(self):
        """ The same file again is the same collection, a changed one is new - the one kits and analyses use stays """
        data = _gene_table_bytes("gene_table_ensembl.tsv")
        collection = self._collection(self._upload(self.user, data))
        self.assertEqual(self._collection(self._upload(self.user, data, name="renamed.tsv")), collection)

        changed = self._collection(self._upload(self.user, data.replace(b"AGENTTESTGENE1", b"AGENTTESTGENE2")))
        self.assertNotEqual(changed, collection)
        self.assertTrue(CanonicalTranscriptCollection.objects.filter(pk=collection.pk).exists())

    def test_any_logged_in_user_can_read_but_not_write(self):
        """ A user who shares no group with the uploader opens the collection, and the same file from them is it """
        data = _gene_table_bytes("gene_table_ensembl.tsv")
        collection = self._collection(self._upload(self.user, data))
        self.assertEqual(self._collection(self._upload(self.other_user, data)), collection)
        self.assertIn(collection, CanonicalTranscriptCollection.filter_for_user(self.other_user))
        self.assertFalse(collection.can_write(self.other_user))
        self.client.force_login(self.other_user)
        self.assertEqual(self.client.get(collection.get_absolute_url()).status_code, 200)

    def test_genome_build_from_file_name(self):
        upload_pipeline = self._upload(self.user, _gene_table_bytes("gene_table_ensembl.tsv"),
                                       name="kit_GRCh37.tsv", genome_build=None)
        self.assertEqual(self._collection(upload_pipeline).genome_build, GenomeBuild.grch37())

    def test_bad_uploads_fail_with_a_message(self):
        no_build = self._upload(self.user, _gene_table_bytes("gene_table_ensembl.tsv"), genome_build=None)
        mixed_consortia = self._upload(self.user, _gene_table_bytes("gene_table_mixed_consortia.tsv"))
        for upload_pipeline, message in [(no_build, "genome build"), (mixed_consortia, "RefSeq or all Ensembl")]:
            self.assertEqual(upload_pipeline.status, ProcessingStatus.ERROR)
            self.assertIn(message, upload_pipeline.progress_status)
        self.assertFalse(CanonicalTranscriptCollection.objects.exists())

    def test_upload_status_names_the_collection(self):
        """ What an API client reads to point a kit at its upload """
        upload_pipeline = self._upload(self.user, _gene_table_bytes("gene_table_ensembl.tsv"))
        client = APIClient()
        client.force_authenticate(user=self.user)
        response = client.get(reverse("api_upload_status", kwargs={"file_upload_id": upload_pipeline.file_upload.pk}))
        self.assertEqual(response.json()["data"],
                         {"type": "CanonicalTranscriptCollection", "pk": self._collection(upload_pipeline).pk})
