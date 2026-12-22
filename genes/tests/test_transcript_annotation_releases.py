"""
The transcript pages say which gene annotation releases have a transcript version, and which variant annotation
used each release (#635).
"""
from django.contrib.auth.models import User
from django.test import TestCase
from django.urls import reverse

from annotation.fake_data import get_fake_annotation_version
from genes.enums import AnnotationConsortium
from genes.fake_data import create_fake_transcript_version
from genes.models import (
    GeneAnnotationImport,
    GeneAnnotationRelease,
    ReleaseTranscriptVersion,
    TranscriptVersion,
)
from genes.transcript_annotation_releases import get_transcript_annotation_releases
from library.django_utils.unittest_utils import _make_test_client
from snpdb.models.models_genome import GenomeBuild


class TranscriptAnnotationReleasesTest(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.get_or_create(username="testuser")[0]
        cls.grch37 = GenomeBuild.grch37()
        cls.vav = get_fake_annotation_version(cls.grch37).variant_annotation_version
        cls.v7 = create_fake_transcript_version(cls.grch37)
        cls.transcript = cls.v7.transcript
        cls.v8 = cls._create_version(8)
        cls.v9_unreleased = cls._create_version(9)

        # Created newest first, and 100 sorts before 99 as text
        cls.release_100 = cls._create_release("newer", 100, cls.v8)
        cls.release_100_again = cls._create_release("newer reloaded", 100, cls.v8)
        cls.release_99 = cls._create_release("older", 99, cls.v7)
        cls.release_98 = cls._create_release("before the transcript", 98)
        cls.vav.gene_annotation_release = cls.release_100_again
        cls.vav.save()

    @classmethod
    def _create_version(cls, version: int) -> TranscriptVersion:
        return TranscriptVersion.objects.create(transcript=cls.transcript, version=version, genome_build=cls.grch37,
                                                gene_version=cls.v7.gene_version, contig=cls.v7.contig,
                                                import_source=cls.v7.import_source, data=cls.v7.data)

    @classmethod
    def _create_release(cls, label: str, number: int, transcript_version=None) -> GeneAnnotationRelease:
        url = f"https://ftp.ensembl.org/pub/release-{number}/gtf/homo_sapiens/Homo_sapiens.GRCh37.{number}.gtf.gz"
        gene_annotation_import = GeneAnnotationImport.objects.get_or_create(
            url=url, genome_build=cls.grch37, annotation_consortium=AnnotationConsortium.ENSEMBL)[0]
        release = GeneAnnotationRelease.objects.create(version=label, genome_build=cls.grch37,
                                                       annotation_consortium=AnnotationConsortium.ENSEMBL,
                                                       gene_annotation_import=gene_annotation_import)
        if transcript_version:
            ReleaseTranscriptVersion.objects.create(release=release, transcript_version=transcript_version)
        return release

    def _get(self, url_name: str, **kwargs):
        client = _make_test_client()
        client.force_login(self.user)
        return client.get(reverse(url_name, kwargs={"transcript_id": self.transcript.pk, **kwargs}))

    def test_version_in_each_release_oldest_first(self):
        """ The file loaded twice is one row, with the annotation that used either copy """
        releases = [r for r in get_transcript_annotation_releases(self.transcript) if r.name in {"98", "99", "100"}]
        self.assertEqual([("98", None, []), ("99", self.v7, []), ("100", self.v8, [self.vav])],
                         [(r.name, r.transcript_version, r.variant_annotation_versions) for r in releases])

    def test_version_page_lists_only_releases_with_that_version(self):
        for version, expected in [(7, ["99"]), (8, ["100"]), (9, [])]:
            with self.subTest(version=version):
                response = self._get("view_transcript_version", version=version)
                self.assertEqual(expected, [r.name for r in response.context["annotation_releases"]])

    def test_transcript_page_names_builds_without_releases(self):
        create_fake_transcript_version(GenomeBuild.grch38())
        # GRCh38 annotated with RefSeq, so nothing says which Ensembl versions were used
        GeneAnnotationRelease.objects.filter(genome_build=GenomeBuild.grch38()).update(
            annotation_consortium=AnnotationConsortium.REFSEQ)
        response = self._get("view_transcript")
        self.assertContains(response, "No Ensembl releases are loaded for GRCh38.")
