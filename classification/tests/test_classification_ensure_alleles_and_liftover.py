from django.test import TestCase

from annotation.fake_data import get_fake_annotation_version
from classification.management.commands.classification_ensure_alleles_and_liftover import Command
from classification.models.classification_variant_info_models import ImportedAlleleInfo
from snpdb.models import GenomeBuild, GenomeBuildPatchVersion, Variant
from snpdb.tests.utils.vcf_testing_utils import create_mock_allele, slowly_create_test_variant


class EnsureAllelesRelinkTest(TestCase):
    """ #2995 - an import that died at the ClinGen step had matched its variant before the variant had an allele """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.grch37()
        get_fake_annotation_version(cls.genome_build)
        cls.variant = slowly_create_test_variant("13", 32890572, "G", "A", cls.genome_build)

    def test_allele_info_matched_before_allele_existed_gets_allele(self):
        allele_info = ImportedAlleleInfo.objects.create(
            imported_genome_build_patch_version=GenomeBuildPatchVersion.get_unspecified_patch_version_for(
                self.genome_build),
            imported_g_hgvs="NC_000013.10:g.32890572G>A")
        allele_info.set_variant_and_save(matched_variant=self.variant)
        self.assertIsNone(allele_info.allele)

        allele = create_mock_allele(self.variant, self.genome_build)
        Command._relink_allele_infos_missing_allele_or_build(Variant.objects.filter(pk=self.variant.pk))

        allele_info.refresh_from_db()
        self.assertEqual(allele_info.allele, allele)
