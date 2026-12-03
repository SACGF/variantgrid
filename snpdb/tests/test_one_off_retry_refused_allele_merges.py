from io import StringIO

from django.core.management import call_command
from django.test import TestCase

from snpdb.enums import AlleleConversionTool, AlleleOrigin
from snpdb.models import Allele, AlleleMergeLog, GenomeBuild, VariantAllele
from snpdb.models.models_clingen_allele import ClinGenAllele
from snpdb.tests.utils.vcf_testing_utils import create_mock_allele, slowly_create_test_variant


class OneOffRetryRefusedAlleleMergesTest(TestCase):
    """ Liftover landed on another allele's variant, and the merge was refused as both had ClinGen Alleles (#2954) """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.grch37()
        cls.grch38 = GenomeBuild.grch38()
        cls.clingen_id = 0

        # Each half in one build only
        cls.split_38 = slowly_create_test_variant("15", 82540089, "A", "T", cls.grch38)
        cls.split_37 = slowly_create_test_variant("15", 83208840, "A", "T", cls.grch37)
        cls.split_allele_38 = cls._refused_pair(cls.split_38, cls.split_37)[0]

        # The GRCh38 allele was already lifted over somewhere else in GRCh37
        cls.conflict_38 = slowly_create_test_variant("1", 5_000_000, "C", "G", cls.grch38)
        cls.conflict_37 = slowly_create_test_variant("1", 5_100_000, "C", "G", cls.grch37)
        cls.conflict_allele_38, cls.conflict_allele_37 = cls._refused_pair(cls.conflict_38, cls.conflict_37)
        elsewhere_37 = slowly_create_test_variant("1", 5_200_000, "C", "G", cls.grch37)
        VariantAllele.objects.create(variant=elsewhere_37, genome_build=cls.grch37, allele=cls.conflict_allele_38,
                                     origin=AlleleOrigin.LIFTOVER,
                                     allele_linking_tool=AlleleConversionTool.CLINGEN_ALLELE_REGISTRY)

    @classmethod
    def _allele_with_clingen(cls, variant, genome_build) -> Allele:
        cls.clingen_id += 1
        allele = create_mock_allele(variant, genome_build)
        allele.clingen_allele = ClinGenAllele.objects.create(id=cls.clingen_id,
                                                             api_response={"id": f"CA{cls.clingen_id}"})
        allele.save()
        return allele

    @classmethod
    def _refused_pair(cls, variant_38, variant_37) -> tuple[Allele, Allele]:
        allele_38 = cls._allele_with_clingen(variant_38, cls.grch38)
        allele_37 = cls._allele_with_clingen(variant_37, cls.grch37)
        AlleleMergeLog.objects.create(old_allele=allele_37, new_allele=allele_38, success=False,
                                      allele_linking_tool=AlleleConversionTool.BCFTOOLS_LIFTOVER,
                                      message=f"Error performing {allele_37} merge into {allele_38}:"
                                              f" both have ClinGen Alleles!")
        return allele_38, allele_37

    @staticmethod
    def _run(**kwargs):
        call_command("one_off_retry_refused_allele_merges", stdout=StringIO(), **kwargs)

    def test_merges_halves_and_leaves_conflicts(self):
        self._run()

        self.assertEqual(self.split_37.variantallele_set.get().allele, self.split_allele_38)
        self.assertEqual(self.split_38.variantallele_set.get().allele, self.split_allele_38)
        self.assertEqual(self.conflict_37.variantallele_set.get().allele, self.conflict_allele_37)
        self.assertEqual(self.conflict_38.variantallele_set.get().allele, self.conflict_allele_38)

    def test_dry_run_changes_nothing(self):
        self._run(dry_run=True)

        self.assertNotEqual(self.split_37.variantallele_set.get().allele, self.split_allele_38)
