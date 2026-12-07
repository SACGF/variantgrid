import os

from django.conf import settings
from django.test import TestCase
from django.test.utils import override_settings

from annotation.annotation_versions import (
    get_annotation_range_lock_and_unannotated_count,
    get_or_create_variant_annotation_version_from_current_vep,
)
from annotation.enums import (
    ALoFTPrediction,
    AlphaMissensePrediction,
    NMDEscapeStatus,
    PathogenicityImpact,
    VariantAnnotationPipelineType,
)
from annotation.fake_data import (
    get_fake_annotation_settings_dict,
    link_fake_gene_annotation_release,
)
from annotation.models import VariantAnnotation
from annotation.models.models import VariantTranscriptAnnotation
from annotation.models.models_annotation_run import AnnotationRun
from annotation.models.models_version import VariantAnnotationVersion
from annotation.vcf_files.bulk_vep_vcf_annotation_inserter import BulkVEPVCFAnnotationInserter
from annotation.vcf_files.import_vcf_annotations import import_vcf_annotations
from annotation.vep_annotation import (
    VEPConfig,
    VEPVersionMismatchError,
    get_vep_version_from_vcf,
    vep_dict_to_variant_annotation_version_kwargs,
    vep_parse_version_line,
)
from annotation.vep_field_formatters import EMPTY_VALUES, get_clean_and_pick_single_value_func
from genes.enums import AnnotationConsortium
from snpdb.models.models_genome import GenomeBuild
from snpdb.tests.utils.vcf_testing_utils import slowly_create_loci_and_variants_for_vcf


@override_settings(**get_fake_annotation_settings_dict(columns_version=1))
class TestAnnotationVCF(TestCase):
    TEST_DATA_DIR = os.path.join(settings.BASE_DIR, "annotation/tests/test_data")
    TEST_ANNOTATION_VCF_GRCH37 = os.path.join(TEST_DATA_DIR, "test_columns_version1_grch37.vep_annotated.vcf")
    TEST_ANNOTATION_VCF_GRCH38 = os.path.join(TEST_DATA_DIR, "test_columns_version1_grch38.vep_annotated.vcf")

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()

        cls.variant_annotation_versions_by_build = {}

        VCFS = {
            "GRCh37": cls.TEST_ANNOTATION_VCF_GRCH37,
            "GRCh38": cls.TEST_ANNOTATION_VCF_GRCH38,
        }

        for genome_build_name, vcf in VCFS.items():
            genome_build = GenomeBuild.get_name_or_alias(genome_build_name)
            vep_config = VEPConfig(genome_build)
            vep_dict = get_vep_version_from_vcf(vcf)
            kwargs = vep_dict_to_variant_annotation_version_kwargs(vep_config, vep_dict)
            kwargs["genome_build"] = genome_build
            vav, created = VariantAnnotationVersion.objects.get_or_create(**kwargs)
            if not created:
                vav.truncate_related_objects()
            link_fake_gene_annotation_release(vav)
            cls.variant_annotation_versions_by_build[genome_build_name] = vav

            slowly_create_loci_and_variants_for_vcf(genome_build, vcf, get_variant_id_from_info=True)

    def test_version_mismatch(self):
        genome_build = GenomeBuild.get_name_or_alias('GRCh37')
        # Will be fake due to ANNOTATION_VEP_FAKE_VERSION
        vav, _ = get_or_create_variant_annotation_version_from_current_vep(genome_build)
        annotation_range_lock, _ = get_annotation_range_lock_and_unannotated_count(vav)
        annotation_range_lock.save()
        annotation_run = AnnotationRun.objects.create(annotation_range_lock=annotation_range_lock,
                                                      vcf_annotated_filename=self.TEST_ANNOTATION_VCF_GRCH38)

        with self.assertRaises(VEPVersionMismatchError):
            import_vcf_annotations(annotation_run, delete_temp_files=False)

    def test_import_variant_annotations_grch37(self):
        genome_build = GenomeBuild.get_name_or_alias('GRCh37')
        vav = self.variant_annotation_versions_by_build[genome_build.name]

        annotation_range_lock, _ = get_annotation_range_lock_and_unannotated_count(vav)
        annotation_range_lock.save()
        annotation_run = AnnotationRun.objects.create(annotation_range_lock=annotation_range_lock,
                                                      vcf_annotated_filename=self.TEST_ANNOTATION_VCF_GRCH37)
        import_vcf_annotations(annotation_run, delete_temp_files=False, vep_version_check=False)

        # Verify a few fields
        va = VariantAnnotation.objects.get(variant_id=13629762)
        self.assertEqual(va.impact, PathogenicityImpact.MODERATE)
        self.assertEqual(va.dbsnp_rs_id, "rs145886106")
        self.assertTrue("COSV" in va.cosmic_id)
        self.assertTrue("COSM" in va.cosmic_legacy_id)
        self.assertAlmostEqual(va.gnomad_af, 0.000145)

        va = VariantAnnotation.objects.get(variant_id=13638004)
        self.assertEqual(va.dbsnp_rs_id, "rs776172390")
        self.assertEqual(va.consequence, 'stop_gained')
        self.assertEqual(va.symbol, "ARHGAP11A")

        self._test_extra_grch37()

    def _test_extra_grch37(self):
        """ Columns_version specific tests """

        # This is testing columns_version 1
        va = VariantAnnotation.objects.get(variant_id=13629762)
        self.assertEqual(va.predictions_num_pathogenic, 2)
        self.assertEqual(va.predictions_num_benign, 3)

        va = VariantAnnotation.objects.get(variant_id=13638004)
        self.assertEqual(va.predictions_num_pathogenic, 1)
        self.assertEqual(va.predictions_num_benign, 0)

    def _test_24601_gnomad_grch38(self, va):
        # This is from gnomAD v3
        self.assertAlmostEqual(va.gnomad_af, 0.000354913)

    def test_import_variant_annotations_grch38(self):
        genome_build = GenomeBuild.get_name_or_alias('GRCh38')
        vav = self.variant_annotation_versions_by_build[genome_build.name]

        annotation_range_lock, _ = get_annotation_range_lock_and_unannotated_count(vav)
        annotation_range_lock.save()
        annotation_run = AnnotationRun.objects.create(annotation_range_lock=annotation_range_lock,
                                                      vcf_annotated_filename=self.TEST_ANNOTATION_VCF_GRCH38)
        import_vcf_annotations(annotation_run, delete_temp_files=False, vep_version_check=False)

        # Verify a few fields
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertEqual(va.impact, PathogenicityImpact.MODERATE)
        self.assertEqual(va.dbsnp_rs_id, "rs145886106")
        self.assertEqual(va.cosmic_legacy_id, "COSM7286401")  # Test it has collapsed dupes
        self._test_24601_gnomad_grch38(va)
        self.assertEqual(va.gnomad_filtered, False)  # Test it converted FILTER properly to bool

        va = VariantAnnotation.objects.get(variant_id=42)
        self.assertEqual(va.dbsnp_rs_id, "rs776172390")
        self.assertEqual(va.consequence, 'stop_gained')
        self.assertEqual(va.symbol, "ARHGAP11A")

        self._test_131165_spliceai_grch38()

        # RPE65:G197E | 1&1&1
        va = VariantAnnotation.objects.get(variant_id=131167)
        self._test_extra_grch38()

    def _test_131165_spliceai_grch38(self):
        """ Raw SpliceAI: 2 | 20 | -5 | 20 | 0.05 | 0.17 | 0.01 | 0.04 | OR4F5
            Subclasses override when fixture uses masked SpliceAI. """
        va = VariantAnnotation.objects.get(variant_id=131165)
        self.assertEqual(va.spliceai_pred_dp_ag, 2)
        self.assertEqual(va.spliceai_pred_dp_al, 20)
        self.assertEqual(va.spliceai_pred_dp_dg, -5)
        self.assertEqual(va.spliceai_pred_dp_dl, 20)
        self.assertAlmostEqual(va.spliceai_pred_ds_ag, 0.05)
        self.assertAlmostEqual(va.spliceai_pred_ds_al, 0.17)
        self.assertAlmostEqual(va.spliceai_pred_ds_dg, 0.01)
        self.assertAlmostEqual(va.spliceai_pred_ds_dl, 0.04)
        self.assertAlmostEqual(va.spliceai_max_ds, 0.17)
        self.assertEqual(va.spliceai_gene_symbol, "OR4F5")

    def _test_extra_grch38(self):
        """ Do columns_version specific stuff """
        # This is testing columns_version 1
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertEqual(va.predictions_num_pathogenic, 2)
        self.assertEqual(va.predictions_num_benign, 3)

        va = VariantAnnotation.objects.get(variant_id=42)
        self.assertEqual(va.predictions_num_pathogenic, 1)
        self.assertEqual(va.predictions_num_benign, 0)

        va = VariantAnnotation.objects.get(variant_id=131167)
        self.assertEqual(va.mastermind_count_1_cdna, 1)
        self.assertEqual(va.mastermind_count_2_cdna_prot, 1)
        self.assertEqual(va.mastermind_count_3_aa_change, 1)
        self.assertEqual(va.mastermind_mmid3, "RPE65:G197E")
        self.assertEqual(va.mutation_assessor_pred_most_damaging, 'M')
        self.assertEqual(va.polyphen2_hvar_pred_most_damaging, 'D')


@override_settings(**get_fake_annotation_settings_dict(columns_version=2))
class TestAnnotationVCF2(TestAnnotationVCF):
    TEST_DATA_DIR = os.path.join(settings.BASE_DIR, "annotation/tests/test_data")
    TEST_ANNOTATION_VCF_GRCH37 = os.path.join(TEST_DATA_DIR, "test_columns_version2_grch37.vep_annotated.vcf")
    TEST_ANNOTATION_VCF_GRCH38 = os.path.join(TEST_DATA_DIR, "test_columns_version2_grch38.vep_annotated.vcf")

    def _test_extra_grch37(self):
        # This is testing columns_version 2
        pass

    def _test_extra_grch38(self):
        # This is testing columns_version 2
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertAlmostEqual(va.metalr_rankscore, 0.80456)
        self.assertAlmostEqual(va.revel_rankscore, 0.69527)
        self.assertAlmostEqual(va.vest4_rankscore, 0.56662)
        self.assertAlmostEqual(va.bayesdel_noaf_rankscore, 0.63287)
        self.assertAlmostEqual(va.cadd_raw_rankscore, 0.41304)
        self.assertAlmostEqual(va.clinpred_rankscore, 0.15198)

        va = VariantAnnotation.objects.get(variant_id=42)
        self.assertEqual(va.aloft_high_confidence, True)
        self.assertEqual(va.aloft_pred, ALoFTPrediction.RECESSIVE)
        self.assertAlmostEqual(va.aloft_prob_dominant, 0.13585)
        self.assertAlmostEqual(va.aloft_prob_recessive, 0.81255)
        self.assertAlmostEqual(va.aloft_prob_tolerant, 0.0516)

        vta = VariantTranscriptAnnotation.objects.get(variant_id=42, hgvs_c='NM_199357.3:c.1417C>T')
        self.assertTrue(vta.nmd_escaping_variant)


@override_settings(**get_fake_annotation_settings_dict(columns_version=3))
class TestAnnotationVCF3(TestAnnotationVCF):
    TEST_DATA_DIR = os.path.join(settings.BASE_DIR, "annotation/tests/test_data")
    TEST_ANNOTATION_VCF_GRCH37 = os.path.join(TEST_DATA_DIR, "test_columns_version3_grch37.vep_annotated.vcf")
    TEST_ANNOTATION_VCF_GRCH38 = os.path.join(TEST_DATA_DIR, "test_columns_version3_grch38.vep_annotated.vcf")

    def _test_extra_grch37(self):
        # This is testing columns_version 2
        pass

    def _test_24601_gnomad_grch38(self, va):
        """ gnomAD v4 """
        # AF total copied from https://gnomad.broadinstitute.org/variant/13-95186748-C-T?dataset=gnomad_r4
        self.assertAlmostEqual(va.gnomad_af, 0.00006753, places=6)

    def _test_extra_grch38(self):
        # This is testing columns_version 2
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertAlmostEqual(va.metalr_rankscore, 0.80456)
        self.assertAlmostEqual(va.revel_rankscore, 0.69527)
        self.assertAlmostEqual(va.vest4_rankscore, 0.56662)
        self.assertAlmostEqual(va.bayesdel_noaf_rankscore, 0.63287)
        self.assertAlmostEqual(va.cadd_raw_rankscore, 0.41304)
        self.assertAlmostEqual(va.clinpred_rankscore, 0.15198)

        va = VariantAnnotation.objects.get(variant_id=42)
        self.assertEqual(va.aloft_high_confidence, True)
        self.assertEqual(va.aloft_pred, ALoFTPrediction.RECESSIVE)
        self.assertAlmostEqual(va.aloft_prob_dominant, 0.13585)
        self.assertAlmostEqual(va.aloft_prob_recessive, 0.81255)
        self.assertAlmostEqual(va.aloft_prob_tolerant, 0.0516)

        vta = VariantTranscriptAnnotation.objects.get(variant_id=42, hgvs_c='NM_199357.3:c.1417C>T')
        self.assertTrue(vta.nmd_escaping_variant)


@override_settings(**get_fake_annotation_settings_dict(columns_version=4))
class TestAnnotationVCF4(TestAnnotationVCF):
    """ columns_version 4 = VEP 115 + dbNSFP 5.3.1a + gnomAD 4.1 + masked SpliceAI + MaveDB 2026-04-30 """
    TEST_DATA_DIR = os.path.join(settings.BASE_DIR, "annotation/tests/test_data")
    TEST_ANNOTATION_VCF_GRCH37 = os.path.join(TEST_DATA_DIR, "test_columns_version4_grch37.vep_annotated.vcf")
    TEST_ANNOTATION_VCF_GRCH38 = os.path.join(TEST_DATA_DIR, "test_columns_version4_grch38.vep_annotated.vcf")

    def _test_131165_spliceai_grch38(self):
        """ Masked SpliceAI suppresses scores at common variants — ds_al / ds_dl drop to 0. """
        va = VariantAnnotation.objects.get(variant_id=131165)
        self.assertEqual(va.spliceai_pred_dp_ag, 2)
        self.assertEqual(va.spliceai_pred_dp_al, 20)
        self.assertEqual(va.spliceai_pred_dp_dg, -5)
        self.assertEqual(va.spliceai_pred_dp_dl, 20)
        self.assertAlmostEqual(va.spliceai_pred_ds_ag, 0.05)
        self.assertAlmostEqual(va.spliceai_pred_ds_al, 0.0)
        self.assertAlmostEqual(va.spliceai_pred_ds_dg, 0.01)
        self.assertAlmostEqual(va.spliceai_pred_ds_dl, 0.0)
        self.assertAlmostEqual(va.spliceai_max_ds, 0.05)
        self.assertEqual(va.spliceai_gene_symbol, "OR4F5")

    def _test_extra_grch37(self):
        # Per-variant rank scores still populate for dbNSFP 5.3.1a on GRCh37
        va = VariantAnnotation.objects.get(variant_id=13629762)
        self.assertAlmostEqual(va.metalr_rankscore, 0.80387)
        self.assertAlmostEqual(va.revel_rankscore, 0.69351)
        self.assertAlmostEqual(va.vest4_rankscore, 0.56432)
        self.assertAlmostEqual(va.bayesdel_noaf_rankscore, 0.62982)
        self.assertAlmostEqual(va.bayesdel_noaf_score, -0.101445)
        self.assertAlmostEqual(va.cadd_phred, 24.9)
        self.assertAlmostEqual(va.cadd_raw, 4.30771)
        self.assertAlmostEqual(va.cadd_raw_rankscore, 0.66503)
        self.assertAlmostEqual(va.alphamissense_rankscore, 0.21918)
        self.assertAlmostEqual(va.clinpred_rankscore, 0.14983)

    def _test_24601_gnomad_grch38(self, va):
        """ gnomAD v4.1 — uses FILTER column rather than gnomad_filtered=1 """
        # https://gnomad.broadinstitute.org/variant/13-95186748-C-T?dataset=gnomad_r4
        self.assertAlmostEqual(va.gnomad_af, 6.75316e-05, places=8)
        # New v4.1 fafmax fields
        self.assertAlmostEqual(va.gnomad_fafmax_faf95_max, 0.00096313, places=7)
        self.assertAlmostEqual(va.gnomad_fafmax_faf99_max, 0.00088981, places=7)
        # FILTER=PASS → not filtered (gnomad4_minor_version='4.1' triggers text parse)
        self.assertEqual(va.gnomad_filtered, False)
        self.assertEqual(va.gnomad_popmax, "AFR")  # formatter upper-cases 'afr'
        self.assertAlmostEqual(va.gnomad_popmax_af, 0.00115985, places=7)
        self.assertAlmostEqual(va.gnomad_afr_af, 0.00115985, places=7)
        self.assertEqual(va.gnomad_hom_alt, 0)

    def _test_extra_grch38(self):
        # ---- dbNSFP 5.3.1a per-variant rank scores ----
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertAlmostEqual(va.metalr_rankscore, 0.80387)
        self.assertAlmostEqual(va.revel_rankscore, 0.69351)
        self.assertAlmostEqual(va.vest4_rankscore, 0.56432)
        self.assertAlmostEqual(va.alphamissense_rankscore, 0.21918)
        self.assertAlmostEqual(va.bayesdel_noaf_rankscore, 0.62982)
        self.assertAlmostEqual(va.cadd_raw_rankscore, 0.66503)
        self.assertAlmostEqual(va.clinpred_rankscore, 0.14983)

        # ---- ALoFT (still per-transcript pick, dbNSFP 5.3.1a) ----
        va = VariantAnnotation.objects.get(variant_id=42)
        self.assertEqual(va.aloft_high_confidence, True)
        self.assertEqual(va.aloft_pred, ALoFTPrediction.RECESSIVE)
        self.assertAlmostEqual(va.aloft_prob_dominant, 0.13585)
        self.assertAlmostEqual(va.aloft_prob_recessive, 0.81255)
        self.assertAlmostEqual(va.aloft_prob_tolerant, 0.0516)

        # NMD (variant 42 picked transcript NM_014783.6 doesn't have NMD flag in v4 fixture,
        # but variant_id=42 NM_199357.3 transcript does — verify via VariantTranscriptAnnotation)
        vta = VariantTranscriptAnnotation.objects.get(variant_id=42, hgvs_c='NM_199357.3:c.1417C>T')
        self.assertTrue(vta.nmd_escaping_variant)

        # ---- New dbNSFP 5.3.1a score / pred fields (RPE65 G197E, single Ensembl transcript) ----
        va = VariantAnnotation.objects.get(variant_id=131167)
        # dbNSFP raw 'P' → PATHOGENIC (preserved separately from LIKELY_PATHOGENIC)
        self.assertEqual(va.alphamissense_pred, AlphaMissensePrediction.PATHOGENIC)
        self.assertAlmostEqual(va.alphamissense_score, 0.9466)
        self.assertAlmostEqual(va.cadd_phred, 27.5)
        self.assertAlmostEqual(va.cadd_raw, 4.923567)
        self.assertAlmostEqual(va.mpc_score, 0.393936689695)
        self.assertEqual(va.metarnn_pred, "D")
        self.assertAlmostEqual(va.metarnn_score, 0.9328449)
        self.assertAlmostEqual(va.mutpred2_score, 0.907)
        self.assertIn("Altered_Cytoplasmic_loop", va.mutpred2_top5_mechanisms)
        self.assertEqual(va.primateai_pred, "T")
        self.assertAlmostEqual(va.primateai_score, 0.798840403557)
        self.assertAlmostEqual(va.revel_score, 0.895)
        self.assertAlmostEqual(va.varity_er_score, 0.7558126)
        self.assertAlmostEqual(va.varity_r_score, 0.8022984)
        self.assertAlmostEqual(va.vest4_score, 0.946)
        self.assertAlmostEqual(va.bayesdel_noaf_score, 0.453759)
        self.assertEqual(va.clinpred_pred, "D")
        self.assertAlmostEqual(va.clinpred_score, 0.996512711048126)

        # ---- Masked SpliceAI (same fields, different source data — verify load) ----
        self.assertEqual(va.spliceai_pred_dp_ag, -35)
        self.assertEqual(va.spliceai_pred_dp_al, 43)
        self.assertEqual(va.spliceai_pred_dp_dg, 13)
        self.assertEqual(va.spliceai_pred_dp_dl, -49)
        self.assertAlmostEqual(va.spliceai_pred_ds_ag, 0.0)
        self.assertAlmostEqual(va.spliceai_pred_ds_al, 0.0)
        self.assertAlmostEqual(va.spliceai_pred_ds_dg, 0.01)
        self.assertAlmostEqual(va.spliceai_pred_ds_dl, 0.0)
        self.assertAlmostEqual(va.spliceai_max_ds, 0.01)
        self.assertEqual(va.spliceai_gene_symbol, "RPE65")

        # ---- denovo-db / MaveDB columns are present in CSQ but no overlapping data
        # for these test variants. Verify columns parse to NULL rather than crashing. ----
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertIsNone(va.denovo_db_studies)
        self.assertIsNone(va.denovo_db_case_count)
        self.assertIsNone(va.mavedb_score)
        self.assertIsNone(va.mavedb_urn)

        # ---- chrX PAR1 (SHOX intron) — non_par flag absent in gnomAD 4.1 ----
        va = VariantAnnotation.objects.get(variant_id=131168)
        self.assertIsNone(va.gnomad_non_par)
        self.assertEqual(va.gnomad_filtered, False)

        # ---- chrX non-PAR (DMD intron) — non_par flag set, FILTER=GENOMES_FILTERED ----
        va = VariantAnnotation.objects.get(variant_id=131169)
        self.assertEqual(va.gnomad_non_par, True)
        self.assertEqual(va.gnomad_filtered, True)


@override_settings(**get_fake_annotation_settings_dict(columns_version=5))
class TestAnnotationVCF5(TestAnnotationVCF4):
    """ columns_version 5 = VEP 116 + ProtVar (all builds) + OpenTargets / EVE / popEVE / PromoterAI (GRCh38).
        The v4 annotation data (dbNSFP 5.3.1a, masked SpliceAI, gnomAD 4.1, denovo-db) carries over. """
    TEST_DATA_DIR = os.path.join(settings.BASE_DIR, "annotation/tests/test_data")
    TEST_ANNOTATION_VCF_GRCH37 = os.path.join(TEST_DATA_DIR, "test_columns_version5_grch37.vep_annotated.vcf")
    TEST_ANNOTATION_VCF_GRCH38 = os.path.join(TEST_DATA_DIR, "test_columns_version5_grch38.vep_annotated.vcf")

    def _test_extra_grch37(self):
        super()._test_extra_grch37()

        # ProtVar is the only cv5 plugin on GRCh37 - picked transcript NM_005845.5 (ABCC4)
        va = VariantAnnotation.objects.get(variant_id=13629762)
        self.assertAlmostEqual(va.protvar_stability, 2.06209)
        self.assertTrue(va.protvar_pocket.startswith("P29&"))
        self.assertEqual(va.protvar_pocket_parsed["id"], "P29")
        self.assertIsNone(va.protvar_int)

    def _test_extra_grch38(self):
        super()._test_extra_grch38()

        # ---- ProtVar + popEVE (ABCC4, picked transcript NM_005845.5) ----
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertAlmostEqual(va.protvar_stability, 2.06209)
        self.assertEqual(va.protvar_pocket_parsed["id"], "P29")
        self.assertAlmostEqual(va.popeve_score, -2.936)
        self.assertIsNone(va.eve_score)  # no EVE data for this variant

        # ---- EVE / popEVE / ProtVar (RPE65 G197E, picked transcript NM_000329.3) ----
        va = VariantAnnotation.objects.get(variant_id=131167)
        self.assertAlmostEqual(va.eve_score, 0.5005820693662203)
        self.assertEqual(va.eve_class, "Uncertain")
        self.assertAlmostEqual(va.popeve_score, -3.442)
        self.assertAlmostEqual(va.protvar_stability, 2.57789)
        self.assertEqual(va.protvar_pocket_parsed["id"], "P7")

        # ---- popEVE on a variant with no ProtVar/EVE data (OR4F5) ----
        va = VariantAnnotation.objects.get(variant_id=131165)
        self.assertAlmostEqual(va.popeve_score, -3.958)
        self.assertIsNone(va.protvar_stability)

        # ---- PTC / PTC-aware NMD (#579). No frameshifts in the fixture, so every row should
        # record that the calculation ran and doesn't apply, rather than staying null. ----
        vta_qs = VariantTranscriptAnnotation.objects.filter(version=self.variant_annotation_versions_by_build["GRCh38"])
        self.assertFalse(vta_qs.filter(nmd_escape_status__isnull=True).exists())
        self.assertFalse(vta_qs.exclude(nmd_escape_status=NMDEscapeStatus.NOT_APPLICABLE).exists())
        self.assertFalse(vta_qs.filter(ptc_distance_codons__isnull=False).exists())

        # ---- OpenTargets / PromoterAI columns are in CSQ but no overlapping data for these
        # test variants. Verify they parse to NULL rather than crashing. ----
        va = VariantAnnotation.objects.get(variant_id=24601)
        self.assertIsNone(va.open_targets_gwas_l2g_score)
        self.assertIsNone(va.open_targets_gwas_gene_id)
        self.assertIsNone(va.open_targets_study_id)
        self.assertIsNone(va.promoter_ai_score)
        self.assertIsNone(va.promoter_ai_tss_pos)


class TestDBNSFPPerTranscriptPick(TestCase):
    """ Exercise BulkVEPVCFAnnotationInserter._pick_dbnsfp_per_transcript_values
        with a stub resolver — DBNSFPGeneAnnotation isn't populated in test DBs,
        so we can't drive this through a full import. """

    class _StubResolver:
        name = "stub"

        def __init__(self, mapping: dict[tuple[str, str], str]):
            self._mapping = mapping

        def refseq_to_ensembl(self, gene_symbol, refseq):
            return self._mapping.get((gene_symbol, refseq))

        def ensembl_to_refseq(self, gene_symbol, ensembl):
            return None

    def _make_inserter(self, resolver):
        inserter = BulkVEPVCFAnnotationInserter.__new__(BulkVEPVCFAnnotationInserter)
        inserter.transcript_resolver = resolver
        inserter.annotation_run = type("AR", (), {
            "annotation_consortium": AnnotationConsortium.REFSEQ,
            "pipeline_type": VariantAnnotationPipelineType.STANDARD,
        })()
        return inserter

    def test_pick_resolves_refseq_to_ensembl_index(self):
        """ ABCC4 NM_005845 -> ENST00000645237 is at index 2 of Ensembl_transcriptid array.
            Pick should rewrite per-transcript fields to the index-2 value. """
        inserter = self._make_inserter(
            self._StubResolver({("ABCC4", "NM_005845"): "ENST00000645237"}))
        td = {
            "Feature": "NM_005845.5",
            "SYMBOL": "ABCC4",
            "Ensembl_transcriptid": "ENST00000903574&ENST00000932204&ENST00000645237&ENST00000903573",
            "AlphaMissense_pred": ".&.&B&LB",
            "AlphaMissense_score": ".&.&0.1101&0.0946",
            "REVEL_score": ".&.&.&0.377",
        }
        inserter._pick_dbnsfp_per_transcript_values(td)
        self.assertEqual(td["AlphaMissense_pred"], "B")
        self.assertEqual(td["AlphaMissense_score"], "0.1101")
        self.assertEqual(td["REVEL_score"], ".")

    def test_pick_falls_through_when_resolver_returns_none(self):
        """ Resolver miss → arrays left unchanged so field formatters can collapse them. """
        inserter = self._make_inserter(self._StubResolver({}))
        td = {
            "Feature": "NM_005845.5",
            "SYMBOL": "ABCC4",
            "Ensembl_transcriptid": "ENST00000903574&ENST00000645237",
            "AlphaMissense_score": ".&0.1101",
        }
        inserter._pick_dbnsfp_per_transcript_values(td)
        self.assertEqual(td["AlphaMissense_score"], ".&0.1101")

    def test_pick_skips_when_no_array(self):
        """ Single Ensembl_transcriptid (no &) → no-op; fields are already single values. """
        inserter = self._make_inserter(
            self._StubResolver({("RPE65", "NM_000329"): "ENST00000262340"}))
        td = {
            "Feature": "NM_000329.3",
            "SYMBOL": "RPE65",
            "Ensembl_transcriptid": "ENST00000262340",
            "AlphaMissense_score": "0.9466",
        }
        inserter._pick_dbnsfp_per_transcript_values(td)
        self.assertEqual(td["AlphaMissense_score"], "0.9466")


class TestVEP(TestCase):
    """ Random VEP annotation methods """
    maxDiff = None

    def test_parse_vep_version(self):
        """ Quoted values keep their spaces, unquoted ones keep their '.' and '-', and an Ensembl header
            (no refseq= field) still yields the refseq key the version kwargs read """
        grch38_line = '##VEP="v97" time="2019-08-12 22:39:56" cache="/data/annotation/VEP/vep_cache/homo_sapiens/97_GRCh38" ensembl=97.378db18 ensembl-variation=97.26a059c ensembl-io=97.dc917e1 ensembl-funcgen=97.24f4d3c 1000genomes="phase3" COSMIC="88" ClinVar="201904" ESP="V2-SSA137" HGMD-PUBLIC="20184" assembly="GRCh38.p12" dbSNP="151" gencode="GENCODE 31" genebuild="2014-07" gnomAD="r2.1" polyphen="2.2.2" regbuild="1.0" sift="sift5.2.2"'
        grch37_line = '##VEP="v97" time="2019-08-08 13:51:20" cache="/media/dlawrence/SpinningIron/reference/VEP/vep_cache/homo_sapiens/97_GRCh37" ensembl=97 ensembl-funcgen=97 ensembl-variation=97 ensembl-io=97 1000genomes="phase3" COSMIC="86" ClinVar="201810" ESP="20141103" HGMD-PUBLIC="20174" assembly="GRCh37.p13" dbSNP="151" gencode="GENCODE 19" genebuild="2011-04" gnomAD="r2.1" polyphen="2.2.2" regbuild="1.0" sift="sift5.2.2"'

        grch38 = vep_parse_version_line(grch38_line)
        self.assertEqual(grch38["VEP"], "v97")
        self.assertEqual(grch38["time"], "2019-08-12 22:39:56")
        self.assertEqual(grch38["gencode"], "GENCODE 31")
        self.assertEqual(grch38["ensembl"], "97.378db18")
        self.assertEqual(grch38["ensembl-funcgen"], "97.24f4d3c")
        self.assertEqual(grch38["assembly"], "GRCh38.p12")
        self.assertEqual(grch38["gnomAD"], "r2.1")
        self.assertEqual(grch38["refseq"], "")

        grch37 = vep_parse_version_line(grch37_line)
        self.assertEqual(grch37["assembly"], "GRCh37.p13")
        self.assertEqual(grch37["ensembl"], "97")
        self.assertEqual(grch37["ESP"], "20141103")

    def test_open_targets_l2g_score_na(self):
        """ OpenTargets emits "NA" for missing and &-joins multiple GWAS entries (e.g. "NA&NA").
            The l2g score FloatField formatter must null those out and pick the highest real value. """
        format_l2g = get_clean_and_pick_single_value_func(max, float, empty_values=EMPTY_VALUES | {"NA"})
        self.assertIsNone(format_l2g("NA&NA"))
        self.assertIsNone(format_l2g("."))
        self.assertIsNone(format_l2g(""))
        self.assertEqual(format_l2g("0.85"), 0.85)
        self.assertEqual(format_l2g("0.85&NA"), 0.85)
        self.assertEqual(format_l2g("NA&0.42"), 0.42)
        self.assertEqual(format_l2g("0.1&0.9&NA"), 0.9)

    def test_aloft_pick_single(self):
        aloft_data = {
            "aloft_prob_tolerant": ".&0.0516&.&.&.&",
            "aloft_prob_recessive": ".&0.81255&.&.&.&",
            "aloft_prob_dominant": ".&0.13585&.&.&.&",
            "aloft_pred": ".&Recessive&.&.&.&",
            "aloft_high_confidence": ".&High&.&.&.&",
            "aloft_ensembl_transcript": "ENST00000565905&ENST00000361627&ENST00000567348&ENST00000563864&ENST00000543522",
        }
        BulkVEPVCFAnnotationInserter._pick_aloft_values(aloft_data)
        expected_aloft = {
            "aloft_prob_tolerant": "0.0516",
            "aloft_prob_recessive": "0.81255",
            "aloft_prob_dominant": "0.13585",
            "aloft_pred": "Recessive",
            "aloft_high_confidence": "High",
            "aloft_ensembl_transcript": "ENST00000361627",
        }
        self.assertDictEqual(aloft_data, expected_aloft)

    def test_aloft_pick_recessive_2_highs(self):
        aloft_data = {
            "aloft_prob_tolerant": "0.123&0.0516&.&.&.&",
            "aloft_prob_recessive": "0.123&0.81255&.&.&.&",
            "aloft_prob_dominant": "0.123&0.13585&.&.&.&",
            "aloft_pred": "Dominant&Recessive&.&.&.&",
            "aloft_high_confidence": "High&High&.&.&.&",
            "aloft_ensembl_transcript": "ENST00000565905&ENST00000361627&ENST00000567348&ENST00000563864&ENST00000543522",
        }
        BulkVEPVCFAnnotationInserter._pick_aloft_values(aloft_data)
        expected_aloft = {
            "aloft_prob_tolerant": "0.0516",
            "aloft_prob_recessive": "0.81255",
            "aloft_prob_dominant": "0.13585",
            "aloft_pred": "Recessive",
            "aloft_high_confidence": "High",
            "aloft_ensembl_transcript": "ENST00000361627",
        }
        self.assertDictEqual(aloft_data, expected_aloft)

    def test_aloft_pick_high_dominant(self):
        aloft_data = {
            "aloft_prob_tolerant": "0.123&0.0516&.&.&.&",
            "aloft_prob_recessive": "0.123&0.81255&.&.&.&",
            "aloft_prob_dominant": "0.123&0.13585&.&.&.&",
            "aloft_pred": "Dominant&Recessive&.&.&.&",
            "aloft_high_confidence": "High&Low&.&.&.&",
            "aloft_ensembl_transcript": "ENST00000565905&ENST00000361627&ENST00000567348&ENST00000563864&ENST00000543522",
        }
        BulkVEPVCFAnnotationInserter._pick_aloft_values(aloft_data)
        expected_aloft = {
            "aloft_prob_tolerant": "0.123",
            "aloft_prob_recessive": "0.123",
            "aloft_prob_dominant": "0.123",
            "aloft_pred": "Dominant",
            "aloft_high_confidence": "High",
            "aloft_ensembl_transcript": "ENST00000565905",
        }
        self.assertDictEqual(aloft_data, expected_aloft)
