from django.test import TestCase

from annotation.fake_data import get_fake_annotation_version
from annotation.vcf_files.gene_transcript_lookup import GeneTranscriptLookup
from genes.fake_data import create_fake_transcript_version, insert_transcript_data
from snpdb.models.models_genome import GenomeBuild


class GeneTranscriptLookupTest(TestCase):
    """ #2963: a small run looks up IDs as it meets them, a large one preloads - both from the VAV's release """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.grch38()
        cls.vav = get_fake_annotation_version(cls.genome_build).variant_annotation_version
        cls.tv = create_fake_transcript_version(cls.genome_build, release=cls.vav.gene_annotation_release)
        # An older version, not in the VAV's release
        insert_transcript_data(cls.genome_build, cls.tv.data | {"id": f"{cls.tv.transcript_id}.6"},
                               cls.tv.gene_version)

    def _lookups(self):
        for preload in (False, True):
            lookup = GeneTranscriptLookup(self.vav.gene_annotation_release, preload=preload)
            lookup.fetch([self.tv.gene_version.gene_id, "ENSG_UNKNOWN"], [self.tv.transcript_id, "ENST_UNKNOWN"])
            yield preload, lookup

    def test_lazy_and_preload_agree(self):
        for preload, lookup in self._lookups():
            with self.subTest(preload=preload):
                self.assertTrue(lookup.has_gene(self.tv.gene_version.gene_id))
                self.assertFalse(lookup.has_gene("ENSG_UNKNOWN"))
                self.assertEqual({self.tv.version: self.tv.pk}, lookup.get_transcript_versions(self.tv.transcript_id))
                self.assertIsNone(lookup.get_transcript_versions("ENST_UNKNOWN"))
