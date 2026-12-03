""" A liftover that lands on a variant another allele already has merges the two alleles, or records why it
    couldn't (#2954) """
from django.test import TestCase

from library.guardian_utils import admin_bot
from snpdb.enums import AlleleConversionTool, AlleleOrigin, ProcessingStatus
from snpdb.models import AlleleLiftover, LiftoverRun, VariantAllele
from snpdb.models.models_genome import GenomeBuild
from snpdb.tests.utils.vcf_testing_utils import create_mock_allele, slowly_create_test_variant
from upload.vcf.bulk_allele_linking_vcf_processor import BulkAlleleLinkingVCFProcessor


class BulkAlleleLinkingExistingAlleleTest(TestCase):

    def setUp(self):
        grch37 = GenomeBuild.grch37()
        grch38 = GenomeBuild.grch38()
        self.liftover = LiftoverRun.objects.create(user=admin_bot(),
                                                   conversion_tool=AlleleConversionTool.BCFTOOLS_LIFTOVER,
                                                   genome_build=grch38, source_genome_build=grch37)
        # Imported into GRCh38 first, then the same change imported into GRCh37 is lifted over onto its variant
        self.grch38_variant = slowly_create_test_variant("15", 82540089, "A", "T", grch38)
        self.existing_allele = create_mock_allele(self.grch38_variant, grch38)
        self.grch37_variant = slowly_create_test_variant("15", 83208840, "A", "T", grch37)
        self.lifted_allele = create_mock_allele(self.grch37_variant, grch37)
        self.allele_liftover = AlleleLiftover.objects.create(allele=self.lifted_allele, liftover=self.liftover,
                                                             status=ProcessingStatus.PROCESSING)
        # The processor is otherwise built from an upload pipeline, which linking to an existing allele doesn't use
        self.processor = BulkAlleleLinkingVCFProcessor.__new__(BulkAlleleLinkingVCFProcessor)
        self.processor.liftover = self.liftover

    def _link(self):
        self.processor.link_to_existing_allele(self.allele_liftover, self.grch38_variant.pk, self.existing_allele.pk)

    def test_merges_alleles(self):
        self._link()

        self.assertEqual(self.allele_liftover.status, ProcessingStatus.SKIPPED)
        self.assertEqual(self.grch37_variant.variantallele_set.get().allele, self.existing_allele)

    def test_refused_merge_is_a_failed_liftover(self):
        # The existing allele was already lifted over, to the other copy of a duplicated region
        other_copy = slowly_create_test_variant("15", 82824497, "A", "T", GenomeBuild.grch37())
        VariantAllele.objects.create(variant=other_copy, genome_build=GenomeBuild.grch37(),
                                     allele=self.existing_allele, origin=AlleleOrigin.LIFTOVER,
                                     allele_linking_tool=AlleleConversionTool.CLINGEN_ALLELE_REGISTRY)

        self._link()
        self.allele_liftover.save()

        self.assertEqual(self.allele_liftover.status, ProcessingStatus.ERROR)
        self.assertEqual(self.grch37_variant.variantallele_set.get().allele, self.lifted_allele)
        failed_tools = AlleleLiftover.get_failed_conversion_tools([self.lifted_allele.pk], self.liftover.genome_build)
        self.assertIn(AlleleConversionTool.BCFTOOLS_LIFTOVER, failed_tools[self.lifted_allele.pk])
