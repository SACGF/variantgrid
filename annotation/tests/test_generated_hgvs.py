"""
#3002: where the SV pipeline can't make an HGVS the column is left empty - no message is stored in its place -
and a page asks VariantAnnotation why.
"""
from unittest.mock import patch

from django.test import TestCase
from django.test.utils import override_settings

from annotation.enums import VariantAnnotationPipelineType
from annotation.fake_data import get_fake_annotation_version
from annotation.models.models import VariantAnnotation
from annotation.models.models_annotation_run import AnnotationRangeLock, AnnotationRun
from annotation.vcf_files.bulk_vep_vcf_annotation_inserter import BulkVEPVCFAnnotationInserter
from genes.hgvs.hgvs_matcher import HGVSMatcher
from library.genomics.vcf_enums import VCFSymbolicAllele
from snpdb.models import GenomeBuild, VariantCoordinate
from snpdb.models.models_variant import HGVS_TOO_LONG_MESSAGE
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant_from_coordinate

MAX_LENGTH = 5
SNV = VariantCoordinate(chrom="1", position=100000, ref="A", alt="T")
CNV = VariantCoordinate(chrom="1", position=200000, ref="A", alt=VCFSymbolicAllele.CNV, svlen=20_000)
LONG_INSERTION = VariantCoordinate(chrom="1", position=300000, ref="A", alt="A" + "CGT" * MAX_LENGTH)


@override_settings(HGVS_MAX_SEQUENCE_LENGTH=MAX_LENGTH, HGVS_MAX_SEQUENCE_LENGTH_REPRESENTATIVE_TRANSCRIPT=MAX_LENGTH)
class GeneratedHGVSTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        vav = get_fake_annotation_version(cls.grch37).variant_annotation_version
        cls.variants = {vc: slowly_create_test_variant_from_coordinate(vc, cls.grch37)
                        for vc in (SNV, CNV, LONG_INSERTION)}
        lock = AnnotationRangeLock.objects.create(version=vav, min_variant=cls.variants[SNV],
                                                  max_variant=cls.variants[LONG_INSERTION], count=3)
        cls.sv_run = AnnotationRun.objects.create(annotation_range_lock=lock,
                                                  pipeline_type=VariantAnnotationPipelineType.STRUCTURAL_VARIANT)

    def _inserter(self) -> BulkVEPVCFAnnotationInserter:
        return BulkVEPVCFAnnotationInserter(self.sv_run, validate_columns=False, vep_skipped_only=True)

    def test_inserter_stores_g_hgvs_only_when_it_has_one(self):
        inserter = self._inserter()
        for variant_coordinate, has_hgvs in [(SNV, True), (CNV, False), (LONG_INSERTION, False)]:
            with self.subTest(variant_coordinate=variant_coordinate):
                variant_data = {}
                inserter._add_hgvs_g(variant_coordinate, variant_data)
                self.assertEqual(has_hgvs, bool(variant_data.get("hgvs_g")))

    def test_inserter_stores_nothing_when_g_hgvs_fails(self):
        inserter = self._inserter()
        variant_data = {}
        with patch.object(HGVSMatcher, "variant_coordinate_to_g_hgvs", side_effect=ValueError("no contig")):
            inserter._add_hgvs_g(SNV, variant_data)
        self.assertIsNone(variant_data.get("hgvs_g"))

    def test_inserter_stores_no_c_hgvs_over_the_length_limit(self):
        transcript_data = {}
        self._inserter()._add_hgvs_c(LONG_INSERTION, "NM_000001.1", transcript_data)
        self.assertIsNone(transcript_data.get("hgvs_c"))

    def test_page_gets_the_reason_in_place_of_a_g_hgvs(self):
        cnv = self.variants[CNV]
        self.assertIsNone(VariantAnnotation.get_hgvs_g(cnv))
        self.assertIn(VCFSymbolicAllele.CNV, VariantAnnotation.get_hgvs_g_missing_reason(cnv))

        long_insertion = self.variants[LONG_INSERTION]
        self.assertIsNone(VariantAnnotation.get_hgvs_g(long_insertion))
        self.assertEqual(HGVS_TOO_LONG_MESSAGE, VariantAnnotation.get_hgvs_g_missing_reason(long_insertion))

    def test_page_survives_a_g_hgvs_that_fails(self):
        """ An annotated row whose g.HGVS failed is recalculated for the page, and fails again """
        snv = self.variants[SNV]
        with patch.object(HGVSMatcher, "variant_coordinate_to_g_hgvs", side_effect=ValueError("no contig")):
            self.assertIsNone(VariantAnnotation.get_hgvs_g(snv))
        self.assertEqual(VariantAnnotation.HGVS_G_ERROR_MESSAGE, VariantAnnotation.get_hgvs_g_missing_reason(snv))
