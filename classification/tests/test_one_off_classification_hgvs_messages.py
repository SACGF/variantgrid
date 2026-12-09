from io import StringIO

from django.core.management import call_command
from django.test import TestCase, override_settings

from annotation.fake_data import get_fake_annotation_version
from classification.autopopulate_evidence_keys.autopopulate_evidence_keys import (
    link_allele_info_to_variant,
)
from classification.enums import ShareLevel, SpecialEKeys
from classification.models.classification import Classification
from classification.tests.models.test_utils import ClassificationTestUtils
from library.genomics.vcf_enums import VCFSymbolicAllele
from snpdb.models import GenomeBuild, VariantCoordinate
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant_from_coordinate

TOO_LONG = "HGVS not calculated due to length"


@override_settings(LIFTOVER_CLASSIFICATIONS=False, HGVS_VALIDATE_REFSEQ_TRANSCRIPT_LENGTH=False)
class OneOffClassificationHGVSMessagesTest(TestCase):
    """ Records made from a variant before #1571 carry annotation's message as their c./g.HGVS (#3009) """

    def setUp(self):
        ClassificationTestUtils.setUp()
        self.lab, self.user = ClassificationTestUtils.lab_and_user()
        self.grch37 = GenomeBuild.grch37()
        get_fake_annotation_version(self.grch37)

    def _variant(self, start: int, alt: str):
        """ 463 kb - past HGVS_MAX_SEQUENCE_LENGTH_REPRESENTATIVE_TRANSCRIPT, which pre-#1571 annotation applied """
        vc = VariantCoordinate.from_string(f"3:{start}-{start + 463493} {alt}", self.grch37)
        return slowly_create_test_variant_from_coordinate(vc, self.grch37)

    def _pre_1571_record(self, variant, publish: bool = True) -> Classification:
        """ As the variant page made one: the message autopopulated, the allele info keyed on it """
        classification = Classification.create(user=self.user, lab=self.lab, variant=variant, data={
            SpecialEKeys.GENOME_BUILD: {"value": self.grch37.name},
            SpecialEKeys.VARIANT_COORDINATE: {"value": variant.full_string},
            SpecialEKeys.C_HGVS: {"value": TOO_LONG},
            SpecialEKeys.G_HGVS: {"value": TOO_LONG},
        })
        link_allele_info_to_variant(classification, self.grch37)
        if publish:
            classification.publish_latest(self.user, share_level=ShareLevel.LAB)
        return classification

    def test_records_get_their_own_variants_hgvs(self):
        dup_a = self._variant(134514471, VCFSymbolicAllele.DUP)
        dup_b = self._variant(144514471, VCFSymbolicAllele.DUP)
        record_a = self._pre_1571_record(dup_a)
        record_b = self._pre_1571_record(dup_b)  # shares record_a's message-keyed allele info

        call_command("one_off_classification_hgvs_messages", stdout=StringIO())

        expected = {
            record_a.pk: (dup_a, "NC_000003.11:g.134514472_134977964dup"),
            record_b.pk: (dup_b, "NC_000003.11:g.144514472_144977964dup"),
        }
        for pk, (variant, g_hgvs) in expected.items():
            classification = Classification.objects.get(pk=pk)
            published = classification.last_published_version
            self.assertEqual(g_hgvs, published.get(SpecialEKeys.G_HGVS))
            self.assertIsNone(published.get(SpecialEKeys.C_HGVS))  # no transcript to write one on
            self.assertEqual(ShareLevel.LAB, published.share_level_enum)
            self.assertEqual(variant, classification.variant)
            self.assertEqual(variant, classification.allele_info.matched_variant)
            self.assertEqual(g_hgvs, classification.allele_info.imported_g_hgvs)

    def test_unpublished_edits_stay_unpublished(self):
        record = self._pre_1571_record(self._variant(134514471, VCFSymbolicAllele.DUP))
        record.patch_value({SpecialEKeys.CLINICAL_SIGNIFICANCE: "VUS"}, user=self.user, save=True)

        call_command("one_off_classification_hgvs_messages", stdout=StringIO())

        record = Classification.objects.get(pk=record.pk)
        self.assertEqual(TOO_LONG, record.last_published_version.get(SpecialEKeys.G_HGVS))
        self.assertEqual("NC_000003.11:g.134514472_134977964dup", record.get(SpecialEKeys.G_HGVS))

    def test_variant_with_no_hgvs_left_as_is(self):
        record = self._pre_1571_record(self._variant(134514471, VCFSymbolicAllele.CNV))

        call_command("one_off_classification_hgvs_messages", stdout=StringIO())

        record = Classification.objects.get(pk=record.pk)
        self.assertEqual(TOO_LONG, record.get(SpecialEKeys.G_HGVS))
        self.assertFalse(record.has_outstanding_changes())
