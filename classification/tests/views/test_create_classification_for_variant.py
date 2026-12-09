from django.test import TestCase, override_settings
from django.urls import reverse

from classification.models import Classification
from classification.tests.models.test_utils import ClassificationTestUtils
from library.genomics.vcf_enums import VCFSymbolicAllele
from snpdb.models import GenomeBuild, VariantCoordinate
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant_from_coordinate


@override_settings(CLASSIFICATION_WEB_FORM_CREATE=True, CLASSIFICATION_WEB_FORM_CREATE_BY_NON_ADMIN=True)
class CreateClassificationForVariantWithNoHGVSTest(TestCase):
    """ A record is identified by its HGVS, so a variant that has none is refused before anything is created """

    def setUp(self):
        ClassificationTestUtils.setUp()
        self.lab, self.user = ClassificationTestUtils.lab_and_user()
        self.client.force_login(self.user)
        self.grch37 = GenomeBuild.grch37()

    def _create_variant(self, alt: str):
        vc = VariantCoordinate(chrom="3", position=128200000, ref="A", alt=alt, svlen=20_000)
        return slowly_create_test_variant_from_coordinate(vc, self.grch37)

    def test_cnv_refused(self):
        cnv = self._create_variant(VCFSymbolicAllele.CNV)
        self.assertIsNotNone(Classification.variant_not_classifiable_reason(cnv))

        response = self.client.post(reverse("create_classification"), {
            "variant_id": cnv.pk,
            "genome_build_name": self.grch37.name,
            "lab": self.lab.pk,
        })
        self.assertEqual(response.status_code, 400)
        self.assertFalse(Classification.objects.filter(variant=cnv).exists())

        response = self.client.get(reverse("create_classification_for_variant",
                                           kwargs={"variant_id": cnv.pk, "genome_build_name": self.grch37.name}))
        self.assertEqual(response.status_code, 400)

    def test_symbolic_variant_with_hgvs_is_classifiable(self):
        deletion = self._create_variant(VCFSymbolicAllele.DEL)
        self.assertIsNone(Classification.variant_not_classifiable_reason(deletion))
