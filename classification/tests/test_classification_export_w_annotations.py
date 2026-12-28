import csv
from contextlib import chdir
from tempfile import TemporaryDirectory

from django.core.management import call_command
from django.test import TestCase

from annotation.fake_data import get_fake_annotation_version
from classification.models.classification import Classification
from classification.models.classification_variant_info_models import ImportedAlleleInfo
from classification.tests.models.test_utils import ClassificationTestUtils
from snpdb.models import GenomeBuild, GenomeBuildPatchVersion
from snpdb.tests.utils.vcf_testing_utils import create_mock_allele, slowly_create_test_variant


class ClassificationExportWithAnnotationsTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        ClassificationTestUtils.setUp()
        cls.genome_build = GenomeBuild.grch38()
        get_fake_annotation_version(cls.genome_build)

    def _create_classification(self, lab_record_id: str, g_hgvs: str) -> ImportedAlleleInfo:
        lab, user = ClassificationTestUtils.lab_and_user()
        patch_version = GenomeBuildPatchVersion.get_unspecified_patch_version_for(self.genome_build)
        allele_info = ImportedAlleleInfo.objects.create(imported_genome_build_patch_version=patch_version,
                                                        imported_g_hgvs=g_hgvs)
        Classification.objects.create(lab=lab, user=user, lab_record_id=lab_record_id, allele_info=allele_info)
        return allele_info

    def test_unmatched_record_after_a_matched_one_is_unresolved(self):
        variant = slowly_create_test_variant("13", 32316461, "G", "A", self.genome_build)
        create_mock_allele(variant, self.genome_build)
        matched = self._create_classification("matched", "NC_000013.11:g.32316461G>A")
        matched.set_variant_and_save(matched_variant=variant)
        self._create_classification("unmatched", "NC_000013.11:g.32316470G>A")

        with TemporaryDirectory() as export_dir, chdir(export_dir):
            call_command("classification_export_w_annotations")
            with open("annotation_export.tsv") as export_file:
                rows = list(csv.DictReader(export_file, delimiter="\t"))

        # The export is in allele order, so the record with no allele follows the matched one
        self.assertEqual(["matched", "unmatched"], [row["lab_record_id"] for row in rows])
        self.assertNotEqual("unresolved", rows[0]["status"])
        self.assertEqual("unresolved", rows[1]["status"])
