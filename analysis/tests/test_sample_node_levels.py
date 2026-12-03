"""
variantgrid_private#223 - the analysis source node at patient / specimen / extraction level.

A TSO 500 specimen sends a DNA and an RNA arm, each arriving as several single sample VCFs (small
variant, CNV, exon CNV), so these build a patient with two specimens and pin:

  * each level resolving to its samples, once each, and the union of their calls out of one node
  * a single sample group degenerating to the alias path a sample level node produces
  * per sample filter overrides (sapath#301 - a different min_ad, zygosity or PASS per caller)
  * VCF FILTER: PASS is the node's default and a sample's to override, every other code belongs to
    the VCF that declared it
  * samples the group leaves out being reported rather than silently dropped
  * the card saying what the node is and what it reaches
  * the grid knowing which VCF each row came from
  * the analysis listed as related on the page of each sample the node reaches (#1889)
"""
import csv
import json
import pickle
from unittest.mock import patch

from django.contrib.auth.models import User
from django.template import Context, Template
from django.test import TestCase, override_settings
from django.urls.base import reverse
from django.utils import timezone

from analysis.analysis_templates import run_analysis_template
from analysis.enums import AnalysisTemplateRunTrigger, AnalysisTemplateType, NodeStatus, TagLocation
from analysis.forms.forms_nodes import SampleFiltersMixin, SampleNodeForm, ZygosityNodeForm
from analysis.grid_export import node_grid_get_export_iterator
from analysis.grids import VariantGrid
from analysis.models import (
    AlleleFrequencyNode,
    Analysis,
    AnalysisTemplate,
    AnalysisTemplateVersion,
    AnalysisVariable,
    CohortNode,
    GeneListNode,
    MOINode,
    NodeAlleleFrequencyFilter,
    VariantTag,
    ZygosityNode,
)
from analysis.models.nodes.node_vcf_filter import NodeVCFFilter
from analysis.models.nodes.node_version import NodeVersion
from analysis.models.nodes.sources.sample_node import SampleNode
from analysis.related_analyses import get_related_analysis_details_for_samples
from analysis.tasks.auto_analysis_tasks import update_node_warnings_for_replaced_vcfs
from analysis.templatetags.related_analyses_tags import analysis_templates_tag
from analysis.views.views import CreateClassificationForVariantTagView
from annotation.fake_data import get_fake_annotation_version
from annotation.tasks.calculate_sample_stats import calculate_cohort_stats
from genes.models import GeneList, SampleGeneList
from library.django_utils import FakeRequest
from library.django_utils.django_partition import temporary_db_table
from library.guardian_utils import assign_permission_to_user_and_groups
from patients.enums import NucleicAcid, SampleSourceLevel, Sex, Zygosity
from patients.models import Extraction, Patient, Specimen
from patients.sample_grouping import get_sample_group
from snpdb.enums import ImportStatus
from snpdb.models import (
    VCF,
    Cohort,
    CohortGenotype,
    CohortGenotypeCollection,
    CohortSample,
    GenomeBuild,
    Sample,
    Tag,
    VCFFilter,
)
from snpdb.models.models_variant import VariantCoordinate
from snpdb.tests.utils.vcf_testing_utils import (
    slowly_create_test_variant,
    slowly_create_test_variant_from_coordinate,
)
from snpdb.views.datatable_view import CellData


@override_settings(ANALYSIS_NODE_CACHE_Q=False)
class SampleNodeLevelsTestCase(TestCase):
    """ A patient with two specimens - a TSO 500 pair (DNA + RNA arms) and a blood draw - plus a
        sample linked straight to the patient with no extraction """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.get_or_create(username='testuser_p7_extraction')[0]
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        cls.grch38 = GenomeBuild.get_name_or_alias("GRCh38")
        get_fake_annotation_version(cls.grch37)

        cls.patient = Patient.objects.create(first_name="TSO", last_name="Fivehundred", sex=Sex.FEMALE)
        assign_permission_to_user_and_groups(cls.user, cls.patient)
        cls.specimen = Specimen.objects.create(reference_id="2600000001", patient=cls.patient)
        cls.extraction = Extraction.objects.create(specimen=cls.specimen, reference_id="2600000001C",
                                                   nucleic_acid_source=NucleicAcid.DNA)

        # The DNA arm's two callers, each its own VCF/sample, both on the one extraction
        cls.snv_sample, cls.snv_cgc = cls._create_vcf_sample("small_variants", cls.grch37, cls.extraction)
        cls.cnv_sample, cls.cnv_cgc = cls._create_vcf_sample("cnv", cls.grch37, cls.extraction)

        # The RNA arm of the same specimen - the fusion/splice calls only exist on this side
        cls.rna_extraction = Extraction.objects.create(specimen=cls.specimen, reference_id="2600000001R",
                                                       nucleic_acid_source=NucleicAcid.RNA)
        cls.rna_sample, cls.rna_cgc = cls._create_vcf_sample("splice", cls.grch37, cls.rna_extraction)

        # A second timepoint - the reason Patient is too coarse to be the only grouping level
        cls.blood_specimen = Specimen.objects.create(reference_id="2600000002", patient=cls.patient)
        cls.blood_extraction = Extraction.objects.create(specimen=cls.blood_specimen,
                                                         nucleic_acid_source=NucleicAcid.DNA)
        cls.blood_sample, cls.blood_cgc = cls._create_vcf_sample("blood_wgs", cls.grch37,
                                                                 cls.blood_extraction)

        # The patient CSV links straight to the patient, leaving extraction null
        cls.unlinked_sample, cls.unlinked_cgc = cls._create_vcf_sample("legacy_panel", cls.grch37, None)
        Sample.objects.filter(pk=cls.unlinked_sample.pk).update(patient=cls.patient)
        cls.unlinked_sample.refresh_from_db()

        # LowUniqueAlignments is declared by both VCFs, but with a different code in each - one node
        # level selection has to resolve into both
        VCFFilter.objects.create(vcf=cls.snv_sample.vcf, filter_code="A",
                                 filter_id="LowUniqueAlignments", description="Low unique alignments")
        VCFFilter.objects.create(vcf=cls.cnv_sample.vcf, filter_code="B",
                                 filter_id="LowUniqueAlignments", description="Low unique alignments")

        # Called by the small variant caller only
        cls.v_snv = slowly_create_test_variant("1", 1000, "A", "T", cls.grch37)
        cls._add_genotype(cls.snv_cgc, cls.v_snv, "E", ad=15, dp=40)
        # Called by the CNV caller only
        cls.v_cnv = slowly_create_test_variant("1", 2000, "A", "T", cls.grch37)
        cls._add_genotype(cls.cnv_cgc, cls.v_cnv, "E", ad=25, dp=50)
        # Called by both
        cls.v_both = slowly_create_test_variant("1", 3000, "A", "T", cls.grch37)
        cls._add_genotype(cls.snv_cgc, cls.v_both, "O", ad=5, dp=60)
        cls._add_genotype(cls.cnv_cgc, cls.v_both, "O", ad=35, dp=60, filters="B")
        # HOM_REF in the small variant VCF - outside the node's default zygosities
        cls.v_ref = slowly_create_test_variant("1", 4000, "A", "T", cls.grch37)
        cls._add_genotype(cls.snv_cgc, cls.v_ref, "R", ad=45, dp=70)

        # One variant each for the rest of the hierarchy, so a level's reach is what it returns
        cls.v_rna = slowly_create_test_variant("1", 5000, "A", "T", cls.grch37)
        cls._add_genotype(cls.rna_cgc, cls.v_rna, "E", ad=12, dp=30)
        cls.v_blood = slowly_create_test_variant("1", 6000, "A", "T", cls.grch37)
        cls._add_genotype(cls.blood_cgc, cls.v_blood, "E", ad=22, dp=44)
        cls.v_unlinked = slowly_create_test_variant("1", 7000, "A", "T", cls.grch37)
        cls._add_genotype(cls.unlinked_cgc, cls.v_unlinked, "E", ad=33, dp=55)

        cls.analysis = Analysis(genome_build=cls.grch37)
        cls.analysis.set_defaults_and_save(cls.user)

    @classmethod
    def _create_vcf_sample(cls, name, genome_build, extraction) -> tuple[Sample, CohortGenotypeCollection]:
        """ A single sample VCF, as each TSO 500 caller produces """
        vcf = VCF.objects.create(name=f"{name}_vcf", genotype_samples=1, genotype_field="GT", allele_depth_field="AD", genome_build=genome_build,
                                 import_status=ImportStatus.SUCCESS, user=cls.user, date=timezone.now())
        sample = Sample.objects.create(name=name, vcf=vcf, extraction=extraction,
                                       import_status=ImportStatus.SUCCESS)
        assign_permission_to_user_and_groups(cls.user, vcf)
        assign_permission_to_user_and_groups(cls.user, sample)

        cohort = Cohort.objects.create(name=f"{name}_cohort", user=cls.user, vcf=vcf,
                                       genome_build=genome_build, import_status=ImportStatus.SUCCESS)
        CohortSample.objects.create(cohort=cohort, sample=sample,
                                    cohort_genotype_packed_field_index=0, sort_order=0)
        assign_permission_to_user_and_groups(cls.user, cohort)
        cgc = CohortGenotypeCollection.objects.create(cohort=cohort, cohort_version=cohort.version,
                                                      num_samples=1)
        return sample, cgc

    @classmethod
    def _add_genotype(cls, cgc, variant, samples_zygosity, ad, dp, filters=None, af=0.5):
        """ Insert into the collection's partition table, as production inserts do """
        with temporary_db_table(CohortGenotype, cgc.get_partition_table()):
            CohortGenotype.objects.create(
                collection=cgc, variant=variant,
                ref_count=samples_zygosity.count('R'),
                het_count=samples_zygosity.count('E'),
                hom_count=samples_zygosity.count('O'),
                unk_count=samples_zygosity.count('U'),
                filters=filters,
                samples_zygosity=samples_zygosity,
                samples_allele_depth=[ad],
                samples_allele_frequency=[af],
                samples_read_depth=[dp],
                samples_genotype_quality=[30],
                samples_phred_likelihood=[0],
            )

    def _node(self, level: str, source, **kwargs) -> SampleNode:
        field = SampleNode.SOURCE_LEVEL_FIELDS[level]
        return SampleNode.objects.create(analysis=self.analysis, source_level=level,
                                         **{field: source}, **kwargs)

    def _extraction_node(self, **kwargs) -> SampleNode:
        return self._node(SampleSourceLevel.EXTRACTION, self.extraction, **kwargs)

    @staticmethod
    def _pks(node) -> set:
        return set(node.get_queryset().values_list("pk", flat=True))


class TestSampleNodeLevels(SampleNodeLevelsTestCase):
    # ── Resolving the samples ────────────────────────────────────────────────

    def test_resolves_both_arms_samples(self):
        node = self._extraction_node()
        self.assertEqual(node.get_source_samples(), [self.snv_sample, self.cnv_sample])
        self.assertEqual(node.get_sample_group().vcfs, [self.snv_sample.vcf, self.cnv_sample.vcf])

    def test_specimen_resolves_both_arms(self):
        node = self._node(SampleSourceLevel.SPECIMEN, self.specimen)
        self.assertEqual(node.get_source_samples(),
                         [self.snv_sample, self.cnv_sample, self.rna_sample])
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk, self.v_rna.pk})

    def test_patient_resolves_every_specimen_and_the_unlinked_sample_once_each(self):
        """ The two links are set independently, so the patient query is a union - a sample on both
            paths has to come back once """
        Sample.objects.filter(pk=self.blood_sample.pk).update(patient=self.patient)
        node = self._node(SampleSourceLevel.PATIENT, self.patient)
        self.assertEqual(node.get_source_samples(),
                         [self.snv_sample, self.cnv_sample, self.rna_sample,
                          self.blood_sample, self.unlinked_sample])
        self.assertEqual(self._pks(node),
                         {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk, self.v_rna.pk,
                          self.v_blood.pk, self.v_unlinked.pk})

    def test_no_extraction_selected_returns_nothing(self):
        node = SampleNode.objects.create(analysis=self.analysis,
                                          source_level=SampleSourceLevel.EXTRACTION)
        self.assertEqual(self._pks(node), set())
        self.assertIn("No extraction selected.", node._get_configuration_errors())

    # ── The query ────────────────────────────────────────────────────────────

    def test_group_returns_union_of_both_vcfs(self):
        node = self._extraction_node()
        # Both callers' variants in one node, and the HOM_REF one still excluded by zygosity
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

    def test_group_query_needs_no_distinct(self):
        """ The per-sample subqueries are UNIONed rather than joined, so v_both - called by both
            VCFs - comes back once (#1894) """
        node = self._extraction_node()
        pks = list(node.get_queryset().values_list("pk", flat=True))
        self.assertEqual(sorted(pks), sorted([self.v_snv.pk, self.v_cnv.pk, self.v_both.pk]))

    def test_group_query_survives_the_q_cache(self):
        """ The Q cache pickles arg_q_dict - the subqueries have to be SQL, not live querysets """
        node = self._extraction_node()
        arg_q_dict = pickle.loads(pickle.dumps(node.get_arg_q_dict()))
        pks = set(node.get_queryset(arg_q_dict=arg_q_dict).values_list("pk", flat=True))
        self.assertEqual(pks, {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

    def test_single_sample_group_short_circuits_to_alias_path(self):
        """ An extraction with one sample produces the query a sample level node produces """
        extraction = Extraction.objects.create(specimen=self.specimen, reference_id="single",
                                               nucleic_acid_source=NucleicAcid.DNA)
        sample, cgc = self._create_vcf_sample("single_caller", self.grch37, extraction)
        self._add_genotype(cgc, self.v_snv, "E", ad=10, dp=20)

        group_node = SampleNode.objects.create(analysis=self.analysis,
                                                source_level=SampleSourceLevel.EXTRACTION,
                                                extraction=extraction)
        sample_node = SampleNode.objects.create(analysis=self.analysis, sample=sample)
        self.assertEqual(str(group_node.get_arg_q_dict()), str(sample_node.get_arg_q_dict()))
        self.assertEqual(self._pks(group_node), {self.v_snv.pk})

    def test_zygosity_applies_to_every_sample(self):
        node = self._extraction_node(zygosity_het=False)  # HOM_ALT only
        self.assertEqual(self._pks(node), {self.v_both.pk})

    def test_nothing_ticked_is_no_zygosity_filter(self):
        node = self._extraction_node(zygosity_het=False, zygosity_hom=False)
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_ref.pk, self.v_cnv.pk, self.v_both.pk})

    def test_vcf_without_gt_shows_reference_genotypes_only_with_ref_ticked(self):
        """ A VCF without GT stores unknown zygosity, or HOM_REF where the importer wrote a reference genotype
            (#2915), so ref is the one zygosity choice that applies: everything else comes through whatever
            is ticked. Its AD threshold still applies """
        VCF.objects.filter(pk=self.snv_sample.vcf_id).update(genotype_field=None)
        self.snv_sample.vcf.refresh_from_db()
        self.assertFalse(self.snv_sample.has_genotype)
        self.assertTrue(self.snv_sample.has_depth)

        node = self._extraction_node(min_ad=10)  # HET + HOM_ALT
        self.assertEqual(node._get_zygosities(self.snv_sample), ["E", "O", "U"])
        # snv: v_ref (HOM_REF) is left out, v_both (AD=5) is dropped by depth and comes from the cnv caller
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

        node = self._extraction_node(min_ad=10, zygosity_ref=True, zygosity_het=False, zygosity_hom=False)
        self.assertEqual(node._get_zygosities(self.snv_sample), ["R", "E", "O", "U"])
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_ref.pk})

    # ── Per sample overrides ─────────────────────────────────────────────────

    def test_node_thresholds_apply_to_every_sample(self):
        node = self._extraction_node(min_ad=20)
        # snv: v_snv AD=15 (out), v_both AD=5 (out). cnv: v_cnv AD=25, v_both AD=35
        self.assertEqual(self._pks(node), {self.v_cnv.pk, self.v_both.pk})

    def test_per_sample_threshold_overrides_node_value(self):
        """ sapath#301 - a different cutoff per caller """
        node = self._extraction_node(min_ad=20)
        node.samplenodesamplefilter_set.create(sample=self.snv_sample, min_ad=10)

        self.assertEqual(node.get_sample_thresholds(self.snv_sample)["min_ad"], 10)
        self.assertEqual(node.get_sample_thresholds(self.cnv_sample)["min_ad"], 20)
        # snv now keeps v_snv (AD=15) as well
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

    def test_sample_without_a_row_gets_the_node_default(self):
        node = self._extraction_node(min_dp=45)
        node.samplenodesamplefilter_set.create(sample=self.snv_sample, min_dp=0)
        # cnv has no row, so the node's DP>=45 applies: v_cnv DP=50, v_both DP=60
        # snv's override drops the threshold, so it keeps v_snv (DP=40) too
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

    def test_per_sample_zygosity_overrides_the_node_set(self):
        """ The whole set is the override - one caller reporting a different genotype is what it's for """
        node = self._extraction_node()  # HET + HOM_ALT
        node.samplenodesamplefilter_set.create(sample=self.snv_sample, zygosity="R")

        self.assertEqual(node._get_zygosities(self.snv_sample), ["R"])
        self.assertEqual(node._get_zygosities(self.cnv_sample), ["E", "O"])
        # snv now brings its HOM_REF row instead of its HET/HOM ones
        self.assertEqual(self._pks(node), {self.v_ref.pk, self.v_cnv.pk, self.v_both.pk})

    def test_per_sample_pass_only_overrides_the_node(self):
        v_filtered = slowly_create_test_variant("1", 8000, "A", "T", self.grch37)
        self._add_genotype(self.snv_cgc, v_filtered, "E", ad=50, dp=50, filters="A")

        node = self._extraction_node()
        node.samplenodesamplefilter_set.create(sample=self.snv_sample, pass_only=True)

        self.assertTrue(node.get_sample_pass_only(self.snv_sample))
        self.assertFalse(node.get_sample_pass_only(self.cnv_sample))
        # Only the small variant caller is PASS only, so its LowUniqueAlignments row goes and the
        # CNV caller's stays
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

    def test_per_sample_allele_frequency_overrides_the_node_ranges(self):
        v_low_af = slowly_create_test_variant("1", 9000, "A", "T", self.grch37)
        self._add_genotype(self.snv_cgc, v_low_af, "E", ad=50, dp=50, af=0.1)

        node = self._extraction_node()
        self.assertIn(v_low_af.pk, self._pks(node))

        node.samplenodesamplefilter_set.create(sample=self.snv_sample, af_min=0.4)
        node = SampleNode.objects.get(pk=node.pk)  # The overrides are read once per node instance
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

    # ── VCF FILTER - PASS is the node default, every other code belongs to its own VCF ─

    def test_a_ticked_code_applies_only_to_the_vcf_that_declared_it(self):
        """ 'LowUniqueAlignments' in the CNV VCF is not the same call as in the small variant one,
            so ticking one never selects the other """
        node = self._extraction_node()
        self.assertTrue(node.has_filters)
        self.assertEqual(node.get_vcf_locus_filter_vcfs(), [self.snv_sample.vcf, self.cnv_sample.vcf])

        cnv_filter = VCFFilter.objects.get(vcf=self.cnv_sample.vcf, filter_id="LowUniqueAlignments")
        NodeVCFFilter.objects.create(node=node, vcf_filter=cnv_filter)

        self.assertEqual(NodeVCFFilter.get_filter_codes(node, self.cnv_sample.vcf), {"B"})
        self.assertEqual(NodeVCFFilter.get_filter_codes(node, self.snv_sample.vcf), set())
        # The CNV VCF reads only its LowUniqueAlignments row; the small variant VCF is unfiltered
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_both.pk})
        self.assertEqual(node.get_filter_code(), 2)

    def test_pass_is_global(self):
        node = self._extraction_node()
        NodeVCFFilter.objects.create(node=node, vcf_filter=None)  # PASS
        for vcf in (self.snv_sample.vcf, self.cnv_sample.vcf):
            self.assertEqual(NodeVCFFilter.get_filter_codes(node, vcf), {None})
        # v_both is only filtered in the CNV VCF - the small variant caller still passes it
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})
        self.assertEqual(node.get_filter_code(), 1)

    def test_pass_plus_one_vcfs_own_code(self):
        node = self._extraction_node()
        NodeVCFFilter.objects.create(node=node, vcf_filter=None)
        cnv_filter = VCFFilter.objects.get(vcf=self.cnv_sample.vcf, filter_id="LowUniqueAlignments")
        NodeVCFFilter.objects.create(node=node, vcf_filter=cnv_filter)

        self.assertEqual(NodeVCFFilter.get_filter_codes(node, self.cnv_sample.vcf), {None, "B"})
        self.assertEqual(NodeVCFFilter.get_filter_codes(node, self.snv_sample.vcf), {None})

    # ── What the node leaves out ─────────────────────────────────────────────

    def test_other_genome_build_excluded_and_warned(self):
        get_fake_annotation_version(self.grch38)
        other_build_sample, _ = self._create_vcf_sample("grch38_caller", self.grch38, self.extraction)

        node = self._extraction_node()
        self.assertNotIn(other_build_sample, node.get_source_samples())
        warnings = node.get_warnings()
        self.assertEqual(len(warnings), 1)
        self.assertIn("grch38_caller", warnings[0])
        self.assertIn("GRCh38", warnings[0])

    def test_archived_vcf_excluded_and_warned(self):
        vcf = self.cnv_sample.vcf
        vcf.data_archived_date = timezone.now()
        vcf.save()

        node = self._extraction_node()
        self.assertEqual(node.get_source_samples(), [self.snv_sample])
        self.assertTrue(any("archived" in w for w in node.get_warnings()))

    def test_replaced_vcf_warned_on_a_sample_node(self):
        """ #2929 - a hand picked sample keeps reading the earlier VCF, and says what replaced it """
        resent, _ = self._create_vcf_sample("cnv_resent", self.grch37, self.extraction)
        VCF.objects.filter(pk=self.cnv_sample.vcf_id).update(replaced_by=resent.vcf, replaced_date=timezone.now())

        node = self._node(SampleSourceLevel.SAMPLE, Sample.objects.get(pk=self.cnv_sample.pk))
        self.assertTrue(any(f"replaced by VCF '{resent.vcf}'" in w for w in node.get_warnings()))
        self.assertNotIn(self.cnv_sample, self._extraction_node().get_source_samples())

    def test_a_loaded_group_node_keeps_its_samples_until_it_reloads(self):
        """ #2929 - a VCF re-sent after the node loaded doesn't change what an analysis someone may be working
            from reads: the node keeps the earlier sample, says what replaced it, and switches on reload """
        node = self._extraction_node()
        node.load()
        resent, _ = self._create_vcf_sample("cnv_resent", self.grch37, self.extraction)
        VCF.objects.filter(pk=self.cnv_sample.vcf_id).update(replaced_by=resent.vcf, replaced_date=timezone.now())

        node = SampleNode.objects.get(pk=node.pk)
        self.assertEqual(node.get_source_samples(), [self.snv_sample, self.cnv_sample])
        cohorts, _ = node.get_cohorts_and_sample_visibility()
        self.assertNotIn(resent.vcf.cohort, cohorts)
        warnings = " ".join(node.get_warnings())
        self.assertIn(f"replaced by VCF '{resent.vcf}'", warnings)
        self.assertIn(f"VCF '{resent.vcf}' arrived after this node loaded", warnings)

        node.queryset_dirty = True
        node.save()
        node = SampleNode.objects.get(pk=node.pk)
        self.assertEqual(node.get_source_samples(), [self.snv_sample, resent])
        warnings = " ".join(node.get_warnings())
        self.assertIn(f"replaced by VCF '{resent.vcf}'", warnings)
        self.assertNotIn("arrived after this node loaded", warnings)

    def test_a_replaced_vcf_warns_on_the_card_of_a_node_left_reading_it(self):
        """ #2929 - the card draws the warnings the load wrote, and nothing reloads the node """
        sample_node = self._node(SampleSourceLevel.SAMPLE, self.cnv_sample)
        group_node = self._extraction_node()
        for node in (sample_node, group_node):
            node.load()
        resent, _ = self._create_vcf_sample("cnv_resent", self.grch37, self.extraction)
        VCF.objects.filter(pk=self.cnv_sample.vcf_id).update(replaced_by=resent.vcf, replaced_date=timezone.now())

        update_node_warnings_for_replaced_vcfs(resent.vcf_id)
        for node in (sample_node, group_node):
            with self.subTest(level=node.source_level):
                load_data = NodeVersion.objects.get(node=node, version=node.version).load_data
                self.assertTrue(any(f"replaced by VCF '{resent.vcf}'" in w for w in load_data["warnings"]))

    def test_a_second_resend_updates_the_card_of_a_node_reading_the_first_vcf(self):
        """ #2929 - nobody reads the middle VCF, so the card of the node on the first one must still move on """
        sample_node = self._node(SampleSourceLevel.SAMPLE, self.cnv_sample)
        sample_node.load()
        resent, _ = self._create_vcf_sample("cnv_resent", self.grch37, self.extraction)
        VCF.objects.filter(pk=self.cnv_sample.vcf_id).update(replaced_by=resent.vcf, replaced_date=timezone.now())
        update_node_warnings_for_replaced_vcfs(resent.vcf_id)
        resent_again, _ = self._create_vcf_sample("cnv_resent_again", self.grch37, self.extraction)
        VCF.objects.filter(pk=resent.vcf_id).update(replaced_by=resent_again.vcf, replaced_date=timezone.now())

        update_node_warnings_for_replaced_vcfs(resent_again.vcf_id)
        load_data = NodeVersion.objects.get(node=sample_node, version=sample_node.version).load_data
        self.assertTrue(any(f"replaced by VCF '{resent_again.vcf}'" in w for w in load_data["warnings"]))

    def test_exclusions_surface_at_specimen_and_patient_level(self):
        """ The failure mode a group has that a hand picked sample doesn't - a whole arm quietly
            dropping because its VCF was archived """
        vcf = self.rna_sample.vcf
        vcf.data_archived_date = timezone.now()
        vcf.save()

        for level, source in [(SampleSourceLevel.SPECIMEN, self.specimen),
                              (SampleSourceLevel.PATIENT, self.patient)]:
            with self.subTest(level=level):
                node = self._node(level, source)
                self.assertNotIn(self.rna_sample, node.get_source_samples())
                self.assertTrue(any("archived" in w for w in node.get_warnings()))

    def test_samples_the_user_cannot_see_are_counted_not_named(self):
        other_user = User.objects.get_or_create(username='testuser_p7_other')[0]
        group = get_sample_group(other_user, SampleSourceLevel.EXTRACTION, self.extraction, self.grch37)
        self.assertEqual(group.samples, [])
        self.assertEqual(group.hidden_count, 2)
        self.assertEqual(group.excluded, [])

    # ── What the rest of the analysis sees ───────────────────────────────────

    def test_both_cohorts_visible_to_the_grid(self):
        node = self._extraction_node()
        cohorts, visibility = node.get_cohorts_and_sample_visibility()
        self.assertEqual(set(cohorts), {self.snv_sample.vcf.cohort, self.cnv_sample.vcf.cohort})
        self.assertEqual(set(node.get_samples_with_genotype()), {self.snv_sample, self.cnv_sample})
        self.assertTrue(visibility[self.snv_sample])

    def test_cache_key_folds_in_every_samples_genotype_collection(self):
        node = self._extraction_node()
        cache_key = node._get_cache_key()
        for cgc in (self.snv_cgc, self.cnv_cgc):
            self.assertIn(str(cgc.pk), cache_key.split("_"))

    def test_proband_sample_is_ambiguous_across_callers(self):
        """ Downstream AncestorSampleMixin nodes give up rather than pick a caller """
        self.assertIsNone(self._extraction_node().get_proband_sample())

    def test_the_node_still_names_the_patient_when_the_sample_is_ambiguous(self):
        """ Two callers on the one extraction is still one person - what a tagging records (#1854) """
        self.assertEqual(self._extraction_node().get_proband_patient(), self.patient)

    def test_single_sample_group_gives_downstream_nodes_a_proband(self):
        extraction = Extraction.objects.create(specimen=self.specimen, reference_id="one_arm",
                                               nucleic_acid_source=NucleicAcid.DNA)
        sample, _ = self._create_vcf_sample("one_arm_caller", self.grch37, extraction)
        node = SampleNode.objects.create(analysis=self.analysis,
                                          source_level=SampleSourceLevel.EXTRACTION,
                                          extraction=extraction)
        self.assertEqual(node.get_proband_sample(), sample)

    def test_group_node_counts_are_live(self):
        """ There's no single cohort's stats row to read at group level """
        node = self._extraction_node()
        self.assertIsNone(node._get_cached_label_count("total"))

    def test_deleting_a_sample_bumps_the_group_node(self):
        """ A group node resolves its samples through the group, so deleting one changes its result
            without touching any of its FKs """
        node = self._extraction_node()
        version = node.version

        self.cnv_sample.delete()

        node = SampleNode.objects.get(pk=node.pk)
        self.assertGreater(node.version, version)
        self.assertEqual(node.get_source_samples(), [self.snv_sample])

    def test_deleting_a_sample_bumps_specimen_and_patient_nodes(self):
        specimen_node = self._node(SampleSourceLevel.SPECIMEN, self.specimen)
        patient_node = self._node(SampleSourceLevel.PATIENT, self.patient)
        versions = {node.pk: node.version for node in (specimen_node, patient_node)}

        self.cnv_sample.delete()

        for pk, version in versions.items():
            self.assertGreater(SampleNode.objects.get(pk=pk).version, version)

    def test_cloning_keeps_per_sample_overrides(self):
        node = self._extraction_node(min_ad=20)
        node.samplenodesamplefilter_set.create(sample=self.snv_sample, min_ad=10)

        original_pk = node.pk
        clone = node.save_clone()  # Mutates in place - the original stays in the DB
        self.assertNotEqual(clone.pk, original_pk)
        self.assertEqual(clone.extraction, self.extraction)
        original = SampleNode.objects.get(pk=original_pk)
        self.assertEqual(original.get_sample_thresholds(self.snv_sample)["min_ad"], 10)
        self.assertEqual(clone.get_sample_thresholds(self.snv_sample)["min_ad"], 10)
        self.assertEqual(clone.get_sample_thresholds(self.cnv_sample)["min_ad"], 20)

    def test_node_name_and_method_summary(self):
        node = self._extraction_node()
        self.assertIn("2600000001C", node.get_node_name())
        self.assertNotIn("samples", node.get_node_name())
        method_summary = node._get_method_summary()
        self.assertIn(str(self.snv_sample.vcf), method_summary)
        self.assertIn(str(self.cnv_sample.vcf), method_summary)

    # ── What the card says ───────────────────────────────────────────────────

    def test_pedigree_badge_and_strip_label_at_every_level(self):
        """ The badge has always drawn the patient and every level resolves to one, so what the node
            actually is goes on the class strip """
        for level, source, strip in [(SampleSourceLevel.SAMPLE, self.snv_sample, "Sample"),
                                     (SampleSourceLevel.EXTRACTION, self.extraction, "Extraction"),
                                     (SampleSourceLevel.SPECIMEN, self.specimen, "Specimen"),
                                     (SampleSourceLevel.PATIENT, self.patient, "Patient")]:
            with self.subTest(level=level):
                node = self._node(level, source)
                self.assertEqual(node.get_node_icon().symbol, "node-icon-sample-female")
                self.assertEqual(node.get_node_strip_label(), strip)

    def test_a_sample_with_no_hierarchy_falls_back_to_the_plain_badge(self):
        """ Deployments that never set up specimens/extractions still get the sample level node
            they had before - no patient means no pedigree shape to draw """
        loose, _ = self._create_vcf_sample("loose_sample", self.grch37, None)
        node = self._node(SampleSourceLevel.SAMPLE, loose)

        self.assertIsNone(node.get_patient())
        self.assertEqual(node.get_node_icon(), SampleNode.get_node_class_icon())
        self.assertEqual([(c.text, c.title) for c in node.get_node_chips() if not c.zygosities],
                         [("VCF", str(loose.vcf))])

    @staticmethod
    def _hierarchy_chips(node) -> list:
        return [c for c in node.get_node_chips() if not c.zygosities]

    def test_chips_are_the_hierarchy_from_the_picked_object_down(self):
        sample_chips = self._hierarchy_chips(self._node(SampleSourceLevel.SAMPLE, self.snv_sample))
        self.assertEqual([(c.text, c.title) for c in sample_chips],
                         [("VCF", str(self.snv_sample.vcf))])

        extraction_chips = self._hierarchy_chips(self._extraction_node())
        self.assertEqual([c.text for c in extraction_chips], ["DNA"])
        vcf_chip = extraction_chips[0].children[0]
        self.assertEqual((vcf_chip.text, vcf_chip.count), ("VCF", 2))

        specimen_chips = self._hierarchy_chips(self._node(SampleSourceLevel.SPECIMEN, self.specimen))
        self.assertEqual([c.text for c in specimen_chips], [self.specimen.reference_id])
        self.assertEqual([c.text for c in specimen_chips[0].children], ["DNA", "RNA"])

        patient_chips = self._hierarchy_chips(self._node(SampleSourceLevel.PATIENT, self.patient))
        self.assertEqual([c.text for c in patient_chips],
                         [self.specimen.reference_id, self.blood_specimen.reference_id, "VCF"])

    def test_zygosity_chip_draws_the_zygosities_kept(self):
        """ Keeping every zygosity isn't filtering, so it has no chip. A group lists the samples it filters
            differently - here a VCF without GT, whose calls are unknown zygosity or a reference genotype (#2915) """
        def zygosity_chips(node):
            return [c for c in node.get_node_chips() if c.zygosities]

        default_chips = zygosity_chips(self._node(SampleSourceLevel.SAMPLE, self.snv_sample))
        self.assertEqual([("HET", "HOM_ALT")], [c.zygosities for c in default_chips])
        every = {"zygosity_ref": True, "zygosity_unk": True}
        self.assertEqual([], zygosity_chips(self._node(SampleSourceLevel.SAMPLE, self.snv_sample, **every)))

        VCF.objects.filter(pk=self.snv_sample.vcf_id).update(genotype_field=None)
        self.snv_sample.vcf.refresh_from_db()
        no_gt_chips = zygosity_chips(self._node(SampleSourceLevel.SAMPLE, self.snv_sample))
        self.assertEqual([("?",)], [c.zygosities for c in no_gt_chips])
        self.assertEqual([], zygosity_chips(self._node(SampleSourceLevel.SAMPLE, self.snv_sample, zygosity_ref=True)))

        [group_chip] = zygosity_chips(self._extraction_node())
        self.assertEqual(("HET", "HOM_ALT"), group_chip.zygosities)
        self.assertEqual(["Zygosity HET, HOM_ALT", f"{self.snv_sample.name}: ?"],
                         group_chip.title.split("\n"))

    def test_vcf_chip_dots_tell_callers_with_the_same_sample_name_apart(self):
        """ #2759 - every DRAGEN VCF names the sample alike, so the dots say which caller's calls a node reads.
            Symbolic alts in a VCF with a copy number field are a CNV caller's """
        VCF.objects.filter(pk=self.cnv_sample.vcf_id).update(copy_number_field="CN")
        symbolic_del = slowly_create_test_variant_from_coordinate(
            VariantCoordinate(chrom="3", position=5000, ref="N", alt="<DEL>", svlen=-2000), self.grch37)
        self._add_genotype(self.cnv_cgc, symbolic_del, "E", ad=20, dp=40)
        # Before stats there is nothing to say
        self.assertEqual((), self._node(SampleSourceLevel.SAMPLE, self.cnv_sample).get_node_chips()[0].dots)

        annotation_version = get_fake_annotation_version(self.grch37)
        for sample in (self.snv_sample, self.cnv_sample):
            calculate_cohort_stats(sample.vcf.cohort, annotation_version)

        cnv_chip = self._node(SampleSourceLevel.SAMPLE, self.cnv_sample).get_node_chips()[0]
        self.assertEqual(["Small", "CNV"], [dot.text for dot in cnv_chip.dots])
        self.assertEqual("1 call", cnv_chip.dots[1].title)

        # Two VCFs on one chip: the dots are both files', the hover says which file holds what
        vcf_chip = self._extraction_node().get_node_chips()[0].children[0]
        self.assertEqual(["Small", "CNV"], [dot.text for dot in vcf_chip.dots])
        self.assertEqual({f"{self.snv_sample.vcf} - Small", f"{self.cnv_sample.vcf} - Small, CNV"},
                         set(vcf_chip.title.split("\n")))

        # A cohort spanning both callers' samples reads each one's contents from its original VCF
        cohort = Cohort.objects.create(name="agent_cohort_2759", user=self.user, genome_build=self.grch37,
                                       import_status=ImportStatus.SUCCESS)
        for i, sample in enumerate((self.snv_sample, self.cnv_sample)):
            CohortSample.objects.create(cohort=cohort, sample=sample, sort_order=i,
                                        cohort_genotype_packed_field_index=i)
        cohort_chip = CohortNode.objects.create(analysis=self.analysis, cohort=cohort).get_node_chips()[0]
        self.assertEqual(2, cohort_chip.count)
        self.assertEqual(["Small", "CNV"], [dot.text for dot in cohort_chip.dots])
        self.assertEqual(set(vcf_chip.title.split("\n")), set(cohort_chip.title.split("\n")))

    def test_warning_chip_counts_what_the_group_left_out(self):
        """ Six months later, why does this node return fewer rows - because a VCF was archived """
        vcf = self.cnv_sample.vcf
        vcf.data_archived_date = timezone.now()
        vcf.save()

        chips = self._extraction_node().get_node_chips()
        warning_chip = chips[-1]
        self.assertEqual(warning_chip.css_class, "node-chip-warning")
        self.assertEqual(warning_chip.count, 1)
        self.assertIn("archived", warning_chip.title)

    def test_chips_collapse_when_there_are_too_many_siblings(self):
        for i in range(SampleNode.MAX_GROUP_CHIPS):
            extraction = Extraction.objects.create(specimen=self.specimen, reference_id=f"extra_{i}",
                                                   nucleic_acid_source=NucleicAcid.DNA)
            self._create_vcf_sample(f"extra_caller_{i}", self.grch37, extraction)

        chips = self._node(SampleSourceLevel.SPECIMEN, self.specimen).get_node_chips()
        collapsed = chips[0].children[0]
        self.assertEqual((collapsed.text, collapsed.count), ("Extraction", SampleNode.MAX_GROUP_CHIPS + 2))

    # ── Which VCF a row came from ────────────────────────────────────────────

    def test_grid_source_column(self):
        node = self._extraction_node()
        node.count = node.get_queryset().count()
        node.status = NodeStatus.READY
        node.save()

        grid = VariantGrid(FakeRequest(user=self.user), node)
        source_column = grid.column(VariantGrid.SOURCE_COLUMN)

        renderer = source_column.renderer
        snv_packed = self.snv_cgc.get_packed_column_alias("samples_zygosity")
        cnv_packed = self.cnv_cgc.get_packed_column_alias("samples_zygosity")

        snv_only = CellData(all_data={snv_packed: "E", cnv_packed: "."}, key=None)
        both = CellData(all_data={snv_packed: "O", cnv_packed: "O"}, key=None)
        self.assertEqual(renderer(snv_only), str(self.snv_sample.vcf))
        self.assertEqual(renderer(both),
                         f"{self.snv_sample.vcf}, {self.cnv_sample.vcf}")

    def test_single_vcf_node_has_no_source_column(self):
        node = SampleNode.objects.create(analysis=self.analysis, sample=self.snv_sample)
        node.count = node.get_queryset().count()
        node.status = NodeStatus.READY
        node.save()
        grid = VariantGrid(FakeRequest(user=self.user), node)
        self.assertNotIn(VariantGrid.SOURCE_COLUMN, [rc.name for rc in grid.enabled_columns])

    def test_exported_rows_carry_their_source_and_each_vcfs_filters(self):
        """ End to end through the grid: each row says which VCF called it, and carries that VCF's
            own record level FILTER """
        node = self._extraction_node()
        node.count = node.get_queryset().count()
        node.status = NodeStatus.READY
        node.save()

        _filename, file_iterator = node_grid_get_export_iterator(FakeRequest(user=self.user), node, "csv")
        rows = list(csv.reader("".join(file_iterator).splitlines()))
        header, data_rows = rows[0], rows[1:]

        source_index = header.index("Source")
        source_by_position = {}
        position_index = header.index("Position")
        for row in data_rows:
            source_by_position[row[position_index]] = row[source_index]

        snv_vcf = str(self.snv_sample.vcf)
        cnv_vcf = str(self.cnv_sample.vcf)
        self.assertEqual(source_by_position["1000"], snv_vcf)
        self.assertEqual(source_by_position["2000"], cnv_vcf)
        self.assertEqual(source_by_position["3000"], f"{snv_vcf}, {cnv_vcf}")

        # Both VCFs declare filters, so each gets its own column
        self.assertIn(f"{snv_vcf} Filters", header)
        self.assertIn(f"{cnv_vcf} Filters", header)
        cnv_filters_index = header.index(f"{cnv_vcf} Filters")
        v_both_row = next(r for r in data_rows if r[position_index] == "3000")
        self.assertEqual(v_both_row[cnv_filters_index], "LowUniqueAlignments")


class TestSampleNodeForm(SampleNodeLevelsTestCase):
    """ One picker for all four levels - "<level>:<pk>" unpacks into source_level plus one FK """

    def _form_data(self, **kwargs) -> dict:
        data = {
            "source": f"{SampleSourceLevel.EXTRACTION}:{self.extraction.pk}",
            "min_ad": 20,
            "min_dp": 0,
            "min_gq": 0,
            "max_pl": "",
            "zygosity_het": "on",
            "zygosity_hom": "on",
            # Hidden fields the editor JS populates
            "allele_frequency": "{}",
            "vcf_locus_filters": "{}",
        }
        data.update(kwargs)
        return data

    def _form(self, node, **kwargs):
        return SampleNodeForm(self._form_data(**kwargs), instance=node, genome_build=self.grch37)

    def test_picking_a_specimen_sets_the_level_and_nulls_the_other_fks(self):
        node = self._extraction_node()
        form = self._form(node, source=f"{SampleSourceLevel.SPECIMEN}:{self.specimen.pk}")
        self.assertTrue(form.is_valid(), form.errors)
        node = form.save()

        self.assertEqual(node.source_level, SampleSourceLevel.SPECIMEN)
        self.assertEqual(node.specimen, self.specimen)
        self.assertIsNone(node.extraction)
        self.assertIsNone(node.sample)
        self.assertIsNone(node.patient)

    def test_saved_node_round_trips_through_the_picker(self):
        node = self._node(SampleSourceLevel.PATIENT, self.patient)
        form = SampleNodeForm(instance=node, genome_build=self.grch37)
        self.assertEqual(form.fields["source"].initial,
                         f"{SampleSourceLevel.PATIENT}:{self.patient.pk}")

    def test_a_source_the_user_cannot_view_is_a_form_error(self):
        other_patient = Patient.objects.create(first_name="Someone", last_name="Else")
        form = self._form(self._extraction_node(),
                          source=f"{SampleSourceLevel.PATIENT}:{other_patient.pk}")
        self.assertFalse(form.is_valid())
        self.assertIn("source", form.errors)

    def test_an_editor_keeps_the_current_source_but_only_picks_what_they_can_view(self):
        editor = User.objects.get_or_create(username="test_sample_node_form_editor")[0]
        for source, accepted in [(f"{SampleSourceLevel.EXTRACTION}:{self.extraction.pk}", True),
                                 (f"{SampleSourceLevel.SPECIMEN}:{self.specimen.pk}", False)]:
            with self.subTest(source=source):
                form = self._form(self._extraction_node(), source=source)
                form.restrict_choices_to_editor(editor)
                self.assertEqual(form.is_valid(), accepted, form.errors)

    @override_settings(ANALYSIS_SAMPLE_NODE_LEVELS=["S", "E"])
    def test_a_level_the_deployment_has_turned_off_is_a_form_error(self):
        form = self._form(self._extraction_node(),
                          source=f"{SampleSourceLevel.PATIENT}:{self.patient.pk}")
        self.assertFalse(form.is_valid())
        self.assertIn("source", form.errors)

    def test_group_level_form_hides_sample_level_fields(self):
        form = self._form(self._extraction_node())
        self.assertIn("source", form.fields)
        for field in ("sample_gene_list", "restrict_to_qc_gene_list"):
            self.assertNotIn(field, form.fields)

    def test_locked_input_template_drops_the_picker(self):
        form = SampleNodeForm({}, instance=self._extraction_node(), genome_build=self.grch37,
                              lock_input_sources=True)
        self.assertNotIn("source", form.fields)

    def test_only_overridden_fields_are_stored(self):
        node = self._extraction_node()
        # The editor only sends what the user typed - anything else inherits the node's own value
        sample_filters = {str(self.snv_sample.pk): {"min_ad": 10}}
        form = self._form(node, sample_filters=json.dumps(sample_filters))
        self.assertTrue(form.is_valid(), form.errors)
        node = form.save()

        sample_filters = node.samplenodesamplefilter_set.all()
        self.assertEqual([sf.sample for sf in sample_filters], [self.snv_sample])
        self.assertEqual(node.get_sample_thresholds(self.snv_sample)["min_ad"], 10)
        self.assertEqual(node.get_sample_thresholds(self.cnv_sample)["min_ad"], 20)

    def test_the_whole_override_set_round_trips(self):
        node = self._extraction_node()
        overrides = {"min_ad": 10, "zygosity": "R", "pass_only": True, "af_min": 0.2}
        form = self._form(node, sample_filters=json.dumps({str(self.snv_sample.pk): overrides}))
        self.assertTrue(form.is_valid(), form.errors)
        node = form.save()

        self.assertEqual(SampleFiltersMixin.get_saved_sample_filters(node), {self.snv_sample.pk: overrides})
        self.assertEqual(node._get_zygosities(self.snv_sample), ["R"])
        self.assertEqual(node._get_zygosities(self.cnv_sample), ["E", "O"])
        self.assertTrue(node.get_sample_pass_only(self.snv_sample))
        self.assertFalse(node.get_sample_pass_only(self.cnv_sample))

    def test_saving_replaces_previous_override_rows(self):
        node = self._extraction_node()
        node.samplenodesamplefilter_set.create(sample=self.cnv_sample, min_ad=99)
        form = self._form(node, sample_filters=json.dumps({str(self.snv_sample.pk): {"min_ad": 10}}))
        self.assertTrue(form.is_valid(), form.errors)
        node = form.save()
        self.assertEqual([sf.sample for sf in node.samplenodesamplefilter_set.all()], [self.snv_sample])

    def test_narrowing_to_one_sample_drops_its_overrides(self):
        """ Its settings are then the node's own, which is what the editor shows """
        node = self._extraction_node()
        node.samplenodesamplefilter_set.create(sample=self.snv_sample, min_ad=10)

        form = self._form(node, source=f"{SampleSourceLevel.SAMPLE}:{self.snv_sample.pk}",
                          sample_filters=json.dumps({str(self.snv_sample.pk): {"min_ad": 10}}))
        self.assertTrue(form.is_valid(), form.errors)
        node = form.save()
        self.assertFalse(node.samplenodesamplefilter_set.exists())
        self.assertEqual(node.get_sample_thresholds(self.snv_sample)["min_ad"], 20)

    def test_filters_are_stored_against_the_vcf_that_declared_them(self):
        node = self._extraction_node()
        vcf_locus_filters = {"pass": True,
                             "by_vcf": {str(self.cnv_sample.vcf_id): ["LowUniqueAlignments"]}}
        form = self._form(node, vcf_locus_filters=json.dumps(vcf_locus_filters))
        self.assertTrue(form.is_valid(), form.errors)
        node = form.save()

        self.assertEqual(NodeVCFFilter.get_filter_codes(node, self.cnv_sample.vcf), {None, "B"})
        self.assertEqual(NodeVCFFilter.get_filter_codes(node, self.snv_sample.vcf), {None})

    def test_editor_renders_at_every_level(self):
        self.client.force_login(self.user)
        for level, source in [(SampleSourceLevel.SAMPLE, self.snv_sample),
                              (SampleSourceLevel.EXTRACTION, self.extraction),
                              (SampleSourceLevel.SPECIMEN, self.specimen),
                              (SampleSourceLevel.PATIENT, self.patient)]:
            with self.subTest(level=level):
                node = self._node(level, source)
                url = reverse("node_view", kwargs={"analysis_id": self.analysis.pk,
                                                   "analysis_version": self.analysis.version,
                                                   "node_id": node.pk,
                                                   "node_version": node.version,
                                                   "extra_filters": "default"})
                response = self.client.get(url)
                self.assertEqual(response.status_code, 200)
                content = response.content.decode()
                # The picker round trips, and the tree is drawn from the saved level
                self.assertIn(f"{level}:{source.pk}", content)


class TestAnalysisTemplatesTag(SampleNodeLevelsTestCase):
    """ The extraction / specimen / patient pages launch templates the same way a sample page does """

    def _tag(self, **kwargs) -> dict:
        return analysis_templates_tag({"user": self.user}, self.grch37, **kwargs)

    def test_each_grouping_level_is_a_source(self):
        for key, source, class_name in [("extraction", self.extraction, "patients.Extraction"),
                                        ("specimen", self.specimen, "patients.Specimen"),
                                        ("patient", self.patient, "patients.Patient")]:
            with self.subTest(source=key):
                context = self._tag(**{key: source})
                self.assertEqual(context["hidden_inputs"], {key: source.pk})
                self.assertNotIn("source_archived", context)
                self.assertEqual(list(AnalysisTemplateVersion.filter_for_user(self.user, class_name=class_name)), [])

    def test_the_page_block_renders_once_per_build_the_source_reaches(self):
        """ The shared Create analysis block - one analysis_templates_tag per genome build """
        get_fake_annotation_version(self.grch38)
        self._create_vcf_sample("grch38_caller", self.grch38, self.extraction)

        self.client.force_login(self.user)
        url = reverse("view_extraction", kwargs={"extraction_id": self.extraction.pk})
        content = self.client.get(url).content.decode()
        self.assertIn("Create analysis", content)
        # A form per build, each posting to that build's create-from-template view
        for genome_build in (self.grch37, self.grch38):
            self.assertIn(reverse("create_analysis_from_template",
                                  kwargs={"genome_build_name": genome_build.name}), content)

    def test_a_group_whose_samples_are_all_archived_offers_nothing(self):
        """ One live arm is still worth analysing, so this only trips once every sample is gone """
        for sample in (self.snv_sample, self.cnv_sample):
            vcf = sample.vcf
            vcf.data_archived_date = timezone.now()
            vcf.save()

        self.assertTrue(self._tag(extraction=self.extraction)["source_archived"])
        # The RNA arm is live, so the specimen still offers its templates
        self.assertNotIn("source_archived", self._tag(specimen=self.specimen))


class TestSampleNodeAnalysisVariables(SampleNodeLevelsTestCase):
    """ A template's variable is keyed on the node field, not on the picker standing in for it -
        populate_arguments sets node fields by name """

    def _template_node_editor(self, level, source) -> str:
        analysis = Analysis(genome_build=self.grch37, template_type=AnalysisTemplateType.TEMPLATE)
        analysis.set_defaults_and_save(self.user)
        field = SampleNode.SOURCE_LEVEL_FIELDS[level]
        node = SampleNode.objects.create(analysis=analysis, source_level=level, **{field: source})

        self.client.force_login(self.user)
        url = reverse("node_view", kwargs={"analysis_id": analysis.pk,
                                           "analysis_version": analysis.version,
                                           "node_id": node.pk,
                                           "node_version": node.version,
                                           "extra_filters": "default"})
        response = self.client.get(url)
        self.assertEqual(response.status_code, 200)
        return response.content.decode()

    def test_the_variable_is_the_levels_own_fk(self):
        for level, source, field in [(SampleSourceLevel.SAMPLE, self.snv_sample, "sample"),
                                     (SampleSourceLevel.EXTRACTION, self.extraction, "extraction"),
                                     (SampleSourceLevel.SPECIMEN, self.specimen, "specimen"),
                                     (SampleSourceLevel.PATIENT, self.patient, "patient")]:
            with self.subTest(level=level):
                content = self._template_node_editor(level, source)
                self.assertRegex(content, f"field=['\"]{field}['\"]")

    def test_a_template_run_populates_the_levels_fk(self):
        analysis = Analysis(genome_build=self.grch37, template_type=AnalysisTemplateType.TEMPLATE)
        analysis.set_defaults_and_save(self.user)
        node = SampleNode.objects.create(analysis=analysis, source_level=SampleSourceLevel.SPECIMEN)
        AnalysisVariable.objects.create(node=node, field="specimen", class_name="patients.Specimen")

        template = AnalysisTemplate.objects.create(name="specimen template", user=self.user,
                                                   analysis=analysis)
        template.new_version().activate()
        template_run = run_analysis_template(template, self.grch37, AnalysisTemplateRunTrigger.USER, user=self.user,
                                             specimen=self.specimen)

        run_node = SampleNode.objects.get(analysis=template_run.analysis)
        self.assertEqual(run_node.source_level, SampleSourceLevel.SPECIMEN)
        self.assertEqual(run_node.specimen, self.specimen)
        self.assertEqual(run_node.get_source_samples(),
                         [self.snv_sample, self.cnv_sample, self.rna_sample])


class VariantTagPatientTest(SampleNodeLevelsTestCase):
    """ A tagging made above sample level names the patient rather than one of their VCFs (#1854) - what it
        is worth to the classify form, the Classify & Report tab and the grid pill """

    def setUp(self):
        super().setUp()
        assign_permission_to_user_and_groups(self.user, self.analysis)
        self.client.force_login(self.user)
        self.tag = Tag.objects.get_or_create(pk="ReviewMe")[0]
        self.patient_node = self._node(SampleSourceLevel.PATIENT, self.patient)

    def _other_patient(self) -> tuple[Patient, Sample]:
        """ A second person in the same analysis - the reason patient is part of a tagging's identity """
        patient = Patient.objects.create(first_name="Other", last_name="Person", sex=Sex.MALE)
        assign_permission_to_user_and_groups(self.user, patient)
        specimen = Specimen.objects.create(reference_id="2600000003", patient=patient)
        extraction = Extraction.objects.create(specimen=specimen, nucleic_acid_source=NucleicAcid.DNA)
        sample, _ = self._create_vcf_sample("other_patient", self.grch37, extraction)
        return patient, sample

    def _add_tag(self, node, variant=None) -> dict:
        response = self.client.post(reverse("set_variant_tag", kwargs={"location": TagLocation.ANALYSIS}),
                                    {"variant_id": (variant or self.v_snv).pk, "tag_id": self.tag.pk,
                                     "op": "add", "analysis_id": self.analysis.pk, "node_id": node.pk})
        self.assertEqual(response.status_code, 200)
        return json.loads(response.content)

    # ── Set at tag time ───────────────────────────────────────────────────────

    def test_tagging_a_patient_node_records_the_patient_and_no_sample(self):
        self._add_tag(self.patient_node)

        variant_tag = VariantTag.objects.get(analysis=self.analysis)
        self.assertEqual(variant_tag.patient, self.patient)
        self.assertIsNone(variant_tag.sample)

    def test_tagging_under_a_second_patient_adds_a_tagging_of_its_own(self):
        other_patient, _ = self._other_patient()
        other_node = self._node(SampleSourceLevel.PATIENT, other_patient)

        self._add_tag(self.patient_node)
        self.assertTrue(self._add_tag(other_node)["created"])

        self.assertEqual({vt.patient for vt in VariantTag.objects.filter(analysis=self.analysis)},
                         {self.patient, other_patient})

    def test_tagging_the_same_node_again_finds_the_one_tagging(self):
        self._add_tag(self.patient_node)
        self.assertFalse(self._add_tag(self.patient_node)["created"])
        self.assertEqual(VariantTag.objects.filter(analysis=self.analysis).count(), 1)

    def test_the_add_response_names_the_patient_for_the_pill(self):
        variant_tag_json = self._add_tag(self.patient_node)["variant_tag"]

        self.assertEqual(variant_tag_json["patient"], self.patient.pk)
        self.assertEqual(variant_tag_json["patient_name"], str(self.patient))
        self.assertIsNone(variant_tag_json["sample"])

    def test_the_grids_tag_dict_names_the_patient(self):
        self._add_tag(self.patient_node)

        rendered = Template("{% load tag_config_tags %}"
                            "{% render_variant_tags_dict analysis %}").render(
            Context({"analysis": self.analysis}))

        tagging = json.loads(rendered)[str(self.v_snv.pk)][0]
        self.assertEqual(tagging["patient"], self.patient.pk)
        self.assertEqual(tagging["patient_name"], str(self.patient))

    def _old_tagging(self, node=None, sample=None) -> VariantTag:
        """ A tagging from before the field existed - patient null """
        return VariantTag.objects.create(variant=self.v_snv, tag=self.tag, genome_build=self.grch37,
                                         analysis=self.analysis, node=node, sample=sample, user=self.user)

    # ── The classify form ─────────────────────────────────────────────────────

    def _sample_form(self, variant_tag):
        view = CreateClassificationForVariantTagView()
        view.request = FakeRequest(self.user)
        view.kwargs = {"variant_tag_id": variant_tag.pk}
        return view._get_sample_form()

    def _forwarded(self, form) -> dict:
        return {f.dst: f.val for f in form.fields["sample"].widget.forward}

    def test_the_classify_form_offers_only_the_patients_samples_that_called_the_variant(self):
        """ The RNA, CNV and blood arms don't have the SNV - picking one leaves the record without a zygosity """
        self._other_patient()
        variant_tag = self._old_tagging(node=self.patient_node)
        variant_tag.patient = self.patient
        variant_tag.save()

        form = self._sample_form(variant_tag)

        self.assertEqual(set(form.fields["sample"].queryset), {self.snv_sample})
        self.assertEqual(form.fields["sample"].initial, self.snv_sample.pk)
        # The options the user picks from come from the autocomplete, so it is forwarded the samples
        self.assertEqual(self._forwarded(form)["sample_ids"], [self.snv_sample.pk])

    def test_a_tagging_from_before_the_backfill_takes_its_samples_patient(self):
        """ The tagging's own sample is who it is about, whatever the graph looks like now """
        variant_tag = self._old_tagging(node=self.patient_node, sample=self.snv_sample)

        form = self._sample_form(variant_tag)

        self.assertEqual(set(form.fields["sample"].queryset), {self.snv_sample})

    def test_a_tagging_whose_node_was_deleted_falls_back_to_the_analysis_patient(self):
        variant_tag = self._old_tagging()

        form = self._sample_form(variant_tag)

        self.assertEqual(set(form.fields["sample"].queryset), {self.snv_sample})

    def test_the_autocomplete_only_serves_the_forwarded_patients_samples(self):
        _, other_sample = self._other_patient()

        response = self.client.get(reverse("sample_autocomplete"),
                                   {"forward": json.dumps({"patient": self.patient.pk})})

        self.assertEqual(response.status_code, 200)
        sample_ids = {int(r["id"]) for r in json.loads(response.content)["results"]}
        self.assertEqual(sample_ids, {s.pk for s in self.patient.get_samples()})
        self.assertNotIn(other_sample.pk, sample_ids)


@override_settings(ANALYSIS_NODE_CACHE_Q=False)
class FilterNodePatientScopeTest(SampleNodeLevelsTestCase):
    """ #1855 - a Zygosity / Allele Frequency / MOI / Gene List node under a group level source has
        no single sample to hang its genotype filter off, so it applies to the patient: every
        ancestor sample of theirs, OR'd """

    @staticmethod
    def _ready(node):
        """ Run the counts as the load pipeline would, so a child can compose the node """
        status, count = node.node_counts()
        node.update(status=status, count=count)
        node.status = status
        node.count = count
        return node

    def _child(self, node_class, parent, **kwargs):
        node = node_class.objects.create(analysis=self.analysis, **kwargs)
        node.add_parent(self._ready(parent))
        node._cached_parents = None  # Clear stale cache from create()'s save()
        node.version = 1  # Auto-set only clears fields on a node that has been saved
        node.save()
        return node

    def _other_patient_node(self) -> tuple[Patient, Sample, SampleNode]:
        patient = Patient.objects.create(first_name="Other", last_name="Person", sex=Sex.MALE)
        assign_permission_to_user_and_groups(self.user, patient)
        specimen = Specimen.objects.create(reference_id="2600000009", patient=patient)
        extraction = Extraction.objects.create(specimen=specimen, nucleic_acid_source=NucleicAcid.DNA)
        sample, _ = self._create_vcf_sample("other_patient", self.grch37, extraction)
        return patient, sample, SampleNode.objects.create(analysis=self.analysis, sample=sample)

    # ── What the node applies to ─────────────────────────────────────────────

    def test_ambiguous_proband_sample_sets_the_patient(self):
        node = self._child(ZygosityNode, self._extraction_node())
        self.assertIsNone(node.sample)
        self.assertEqual(node.patient, self.patient)
        self.assertEqual(node.get_filter_samples(), [self.snv_sample, self.cnv_sample])

    def test_single_sample_ancestor_still_sets_the_sample(self):
        sample_node = SampleNode.objects.create(analysis=self.analysis, sample=self.snv_sample)
        node = self._child(ZygosityNode, sample_node, zygosity=Zygosity.HET)
        self.assertEqual(node.sample, self.snv_sample)
        self.assertIsNone(node.patient)
        # Sample mode is the query it has always been - keyed on the sample's own alias
        self.assertEqual(list(node._get_node_arg_q_dict()), [self.snv_sample.zygosity_alias])

    def test_a_patient_no_longer_in_reach_is_cleared(self):
        node = self._child(ZygosityNode, self._extraction_node())
        _, other_sample, other_node = self._other_patient_node()

        node.remove_parent(node.get_single_parent())
        node.add_parent(self._ready(other_node))
        node._cached_parents = None
        node.save()

        self.assertIsNone(node.patient)
        self.assertEqual(node.sample, other_sample)

    def test_a_patient_with_no_ancestor_samples_is_a_configuration_error(self):
        other_patient, _, _ = self._other_patient_node()
        node = self._child(ZygosityNode, self._extraction_node())
        node.patient = other_patient
        errors = node._get_configuration_errors()
        self.assertTrue(any("has no samples in any ancestors" in e for e in errors), errors)

    # ── Zygosity, per sample ─────────────────────────────────────────────────

    def test_zygosity_filters_every_caller_of_the_extraction(self):
        node = self._child(ZygosityNode, self._extraction_node(), zygosity=Zygosity.HET)
        # Both callers' HET calls - v_both is HOM_ALT in both, so it goes
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk})

    def test_exclude_is_applied_inside_each_samples_filter(self):
        parent = self._extraction_node(zygosity_ref=True)
        node = self._child(ZygosityNode, parent, zygosity=Zygosity.HET, exclude=True)
        # Each caller's rows that aren't HET - the other caller's HET rows are not dragged back in,
        # and v_both (HOM_ALT in both callers) comes back once
        pks = list(node.get_queryset().values_list("pk", flat=True))
        self.assertEqual(sorted(pks), sorted([self.v_both.pk, self.v_ref.pk]))

    def test_the_patients_other_samples_are_only_in_reach_at_patient_level(self):
        extraction_node = self._child(ZygosityNode, self._extraction_node(), zygosity=Zygosity.HET)
        self.assertEqual(self._pks(extraction_node), {self.v_snv.pk, self.v_cnv.pk})

        patient_node = self._child(ZygosityNode, self._node(SampleSourceLevel.PATIENT, self.patient),
                                   zygosity=Zygosity.HET)
        self.assertEqual(patient_node.get_filter_samples(),
                         sorted([self.snv_sample, self.cnv_sample, self.rna_sample,
                                 self.blood_sample, self.unlinked_sample], key=lambda s: s.pk))
        self.assertEqual(self._pks(patient_node),
                         {self.v_snv.pk, self.v_cnv.pk, self.v_rna.pk,
                          self.v_blood.pk, self.v_unlinked.pk})

    def test_a_caller_without_genotype_passes_its_rows_through(self):
        """ A fusion caller reports read support and no GT, so it has no zygosity to filter on """
        VCF.objects.filter(pk=self.cnv_sample.vcf_id).update(genotype_field=None)
        node = self._child(ZygosityNode, self._extraction_node(), zygosity=Zygosity.HET)
        # snv's HET call, plus every CNV row rather than none of them
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})
        self.assertIn(self.cnv_sample.name, node._get_method_summary())

    # ── Allele frequency, per sample ─────────────────────────────────────────

    def _af_node(self, parent, af_min, af_max) -> AlleleFrequencyNode:
        node = self._child(AlleleFrequencyNode, parent)
        naff = NodeAlleleFrequencyFilter.objects.get(node=node)
        naff.nodeallelefrequencyrange_set.all().delete()
        naff.nodeallelefrequencyrange_set.create(min=af_min, max=af_max)
        return node

    def test_allele_frequency_applies_to_each_sample(self):
        v_low_snv = slowly_create_test_variant("1", 11000, "A", "T", self.grch37)
        self._add_genotype(self.snv_cgc, v_low_snv, "E", ad=50, dp=50, af=0.1)

        node = self._af_node(self._extraction_node(), 0.4, 1)
        self.assertTrue(node.modifies_parents())
        # Every 0.5 row of both callers, and not the small variant caller's 0.1 one
        self.assertEqual(self._pks(node), {self.v_snv.pk, self.v_cnv.pk, self.v_both.pk})

    def test_a_caller_without_allele_frequency_passes_its_rows_through(self):
        v_low_cnv = slowly_create_test_variant("1", 12000, "A", "T", self.grch37)
        self._add_genotype(self.cnv_cgc, v_low_cnv, "E", ad=50, dp=50, af=0.1)
        VCF.objects.filter(pk=self.cnv_sample.vcf_id).update(allele_depth_field=None)

        node = self._af_node(self._extraction_node(), 0.4, 1)
        self.assertIn(v_low_cnv.pk, self._pks(node))
        self.assertIn(self.cnv_sample.name, node._get_method_summary())

    # ── The picker ───────────────────────────────────────────────────────────

    def test_the_picker_round_trips_a_patient(self):
        node = self._child(ZygosityNode, self._extraction_node())
        form = ZygosityNodeForm(instance=ZygosityNode.objects.get(pk=node.pk))

        self.assertEqual(form.fields["sample_source"].initial, f"patient:{self.patient.pk}")
        self.assertIn((f"patient:{self.patient.pk}", f"{self.patient} (all 2 samples)"),
                      form.fields["sample_source"].choices)
        self.assertEqual(form.get_analysis_variable_field("sample_source"), "patient")

    def test_the_picker_saves_a_sample(self):
        node = self._child(ZygosityNode, self._extraction_node())
        form = ZygosityNodeForm({"sample_source": f"sample:{self.snv_sample.pk}",
                                 "zygosity": Zygosity.HET},
                                instance=ZygosityNode.objects.get(pk=node.pk))
        self.assertTrue(form.is_valid(), form.errors)
        node = form.save()

        self.assertEqual(node.sample, self.snv_sample)
        self.assertIsNone(node.patient)
        self.assertEqual(ZygosityNodeForm(instance=node).get_analysis_variable_field("sample_source"),
                         "sample")

    def test_a_sample_out_of_reach_is_a_form_error(self):
        _, other_sample, _ = self._other_patient_node()
        node = self._child(ZygosityNode, self._extraction_node())
        form = ZygosityNodeForm({"sample_source": f"sample:{other_sample.pk}", "zygosity": Zygosity.HET},
                                instance=ZygosityNode.objects.get(pk=node.pk))
        self.assertFalse(form.is_valid())

    def test_the_editors_render_in_patient_mode(self):
        self.client.force_login(self.user)
        for node_class in (ZygosityNode, AlleleFrequencyNode, MOINode, GeneListNode):
            with self.subTest(node_class=node_class.__name__):
                node = self._child(node_class, self._extraction_node())
                url = reverse("node_view", kwargs={"analysis_id": self.analysis.pk,
                                                   "analysis_version": self.analysis.version,
                                                   "node_id": node.pk,
                                                   "node_version": node.version,
                                                   "extra_filters": "default"})
                response = self.client.get(url)
                self.assertEqual(response.status_code, 200)
                self.assertIn(f"patient:{self.patient.pk}", response.content.decode())

    # ── MOI and Gene List read the patient ───────────────────────────────────

    def test_moi_patient_panel_terms_come_from_the_nodes_patient(self):
        node = self._child(MOINode, self._extraction_node(), accordion_panel=MOINode.PANEL_PATIENT)
        self.assertEqual(node.get_filter_patient(), self.patient)
        with patch.object(Patient, "get_ontology_term_ids", return_value=["MONDO:0000001"]):
            self.assertEqual(node._get_all_ontology_term_ids(), ["MONDO:0000001"])

    def test_gene_list_sample_qc_panel_unions_the_patients_sample_gene_lists(self):
        gene_lists = []
        for sample in (self.snv_sample, self.cnv_sample):
            gene_list = GeneList.objects.create(name=f"{sample.name} QC", user=self.user,
                                                import_status=ImportStatus.SUCCESS)
            # A sample's only gene list becomes its active one @see sample_gene_list_created
            SampleGeneList.objects.create(sample=sample, gene_list=gene_list)
            gene_lists.append(gene_list)

        node = self._child(GeneListNode, self._extraction_node(),
                           accordion_panel=GeneListNode.SAMPLE_GENE_LIST)
        self.assertIsNone(node.sample_gene_list)
        self.assertEqual(node.get_gene_lists(), gene_lists)


class TestRelatedAnalysesForGroupLevels(SampleNodeLevelsTestCase):
    """ A group level node leaves sample null - the sample and patient pages still list its analysis """

    def _related(self, sample) -> dict[Analysis, str]:
        return dict(get_related_analysis_details_for_samples(self.user, [sample]))

    def _group_node(self, level, source) -> SampleNode:
        analysis = Analysis(genome_build=self.grch37)
        analysis.set_defaults_and_save(self.user)
        field = SampleNode.SOURCE_LEVEL_FIELDS[level]
        return SampleNode.objects.create(analysis=analysis, source_level=level, **{field: source})

    def test_patient_node_relates_through_both_patient_paths(self):
        node = self._group_node(SampleSourceLevel.PATIENT, self.patient)
        for sample in [self.snv_sample, self.unlinked_sample]:
            self.assertEqual(self._related(sample), {node.analysis: f"Patient: {self.patient}"})

    def test_specimen_node_relates_only_to_its_own_specimens_samples(self):
        node = self._group_node(SampleSourceLevel.SPECIMEN, self.blood_specimen)
        self.assertIn(node.analysis, self._related(self.blood_sample))
        self.assertNotIn(node.analysis, self._related(self.snv_sample))

    def test_sample_and_group_nodes_in_one_analysis_are_labelled_by_level(self):
        node = self._group_node(SampleSourceLevel.EXTRACTION, self.extraction)
        SampleNode.objects.create(analysis=node.analysis, sample=self.snv_sample)
        expected = f"Sample: {self.snv_sample.name}, Extraction: {self.extraction}"
        self.assertEqual(self._related(self.snv_sample), {node.analysis: expected})
