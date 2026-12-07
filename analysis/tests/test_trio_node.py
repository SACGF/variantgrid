from unittest import mock

from django.contrib.auth.models import User
from django.test import TestCase, override_settings

from analysis.enums import TrioInheritance
from analysis.models import Analysis, TrioNode
from analysis.tests.inheritance_node_mixin import InheritanceNodeTestsMixin
from annotation.fake_data import get_fake_annotation_version
from patients.enums import ZygosityRequirement
from snpdb.enums import BuiltInFilters
from snpdb.fake_data import DEFAULT_GENOTYPE_VALUES, create_fake_trio, make_cohort_genotype
from snpdb.models import GenomeBuild
from snpdb.models.models_cohort import CohortGenotypeCollection
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant


@override_settings(ANALYSIS_NODE_CACHE_Q=False)
class TestTrioNodeInheritance(InheritanceNodeTestsMixin, TestCase):
    """
    End-to-end tests for TrioNode inheritance filters.

    Creates real Variant + CohortGenotype records and verifies that the correct
    variants are returned (and wrong ones are excluded) for each inheritance mode.
    The modes shared with QuadNode come from InheritanceNodeTestsMixin; what's here is
    trio-specific - DOMINANT (the trio fixture is the one with an affected parent) and
    the compound-het count cache.

    Trio sample layout (from create_fake_trio → create_fake_cohort):
        packed_field_index 0 → proband
        packed_field_index 1 → mother  (mother_affected=True)
        packed_field_index 2 → father  (father_affected=False)

    samples_zygosity encoding: E=HET, R=HOM_REF, O=HOM_ALT, U=UNKNOWN, .=MISSING
    """
    INHERITANCE = TrioInheritance
    NODE_CLASS = TrioNode
    PARENT_ZYGOSITY_REQUIREMENT = "parent_zygosity_requirement"
    # samples_zygosity index: [proband, mother, father]
    SHARED_ZYGOSITIES = {
        "recessive_v": "OEE",                # proband=HOM_ALT, both parents=HET
        "denovo_v": "ERR",                   # proband=HET, both parents=HOM_REF
        "denovo_father_no_record_v": "ER.",  # de novo, but the father's VCF had no record there
        "control_v": "RRR",                  # matches no inheritance mode
        "unknown_father_v": "OEU",           # recessive but father is a no-call
        "xlinked_v": "OER",                  # proband=HOM_ALT, mother=HET, on chrX
        "xlinked_unknown_mother_v": "OUR",   # XLR but mother is a no-call
    }

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        user = User.objects.get_or_create(username='testuser_trio')[0]
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(cls.grch37)

        # mother_affected=True, father_affected=False
        cls.trio = create_fake_trio(user, cls.grch37)
        cls.cgc = CohortGenotypeCollection.objects.get(cohort=cls.trio.cohort)

        cls.analysis = Analysis(genome_build=cls.grch37)
        cls.analysis.set_defaults_and_save(user)

        cls.create_shared_variants(cls.cgc)

        # Dominant (mother affected): proband=HET, mother=HET, father=HOM_REF
        cls.dominant_v = cls._make_variant(3000, "EER")
        # Proband-only variant: proband=HET, mother=HOM_REF, father=HOM_REF
        cls.proband_only_v = cls._make_variant(6000, "ERR")
        # Mother-only variant: proband=HOM_REF, mother=HET, father=HOM_REF
        cls.mother_only_v = cls._make_variant(6100, "RER")
        # Father-only variant: proband=HOM_REF, mother=HOM_REF, father=HET
        cls.father_only_v = cls._make_variant(6200, "RRE")

        # Mosaic parent (#1830) - AD/AF matter as much as the call. [proband, mother, father]
        # Mother called HOM_REF but with 3 alt reads at 6%
        cls.mosaic_mother_v = cls._make_variant(8000, "ERR", [15, 3, 0], [0.5, 0.06, 0.0])
        # Father called HET, but at 15% - too low to be constitutional
        cls.mosaic_father_v = cls._make_variant(8100, "ERE", [15, 0, 4], [0.5, 0.0, 0.15])
        # Father is a full HET - inherited dominant, not mosaic
        cls.inherited_het_v = cls._make_variant(8200, "ERE", [15, 0, 14], [0.5, 0.0, 0.48])
        # A single alt read in each parent - below the evidence threshold
        cls.single_alt_read_v = cls._make_variant(8300, "ERR", [15, 1, 1], [0.5, 0.02, 0.02])
        # Reads in both parents - noise rather than one mosaic parent
        cls.both_parents_reads_v = cls._make_variant(8400, "ERR", [15, 3, 3], [0.5, 0.06, 0.06])
        # Mosaic mother, but the proband doesn't carry it
        cls.mother_mosaic_no_proband_v = cls._make_variant(8500, "RRR", [0, 3, 0], [0.0, 0.06, 0.0])
        # AF FORMAT field present but no value for this record - the missing number
        cls.mosaic_missing_af_v = cls._make_variant(8600, "ERR", [15, 3, 0], [-1, -1, -1])
        # VCF had no AF FORMAT field at all, so the whole column is NULL
        cls.mosaic_null_af_v = cls._make_variant(8700, "ERR", [15, 3, 0], allele_frequency=None)

    @classmethod
    def _make_variant(cls, position, samples_zygosity, allele_depth=DEFAULT_GENOTYPE_VALUES,
                      allele_frequency=DEFAULT_GENOTYPE_VALUES):
        variant = slowly_create_test_variant("3", position, "A", "T", cls.grch37)
        make_cohort_genotype(cls.cgc, variant, samples_zygosity, allele_depth, allele_frequency)
        return variant

    def _make_node(self, inheritance, **kwargs):
        return TrioNode.objects.create(
            analysis=self.analysis, trio=self.trio,
            inheritance=inheritance, **kwargs
        )

    def _get_inheritance_errors(self, inheritance):
        return TrioNode.get_trio_inheritance_errors(self.trio, inheritance)

    # ── Dominant ──────────────────────────────────────────────────────────────

    def test_dominant_matches_dominant_variant(self):
        # trio has mother_affected=True, so dominant expects mother=HAS_VARIANT
        node = self._make_node(TrioInheritance.DOMINANT)
        self.assertIn(self.dominant_v.pk, self._filter_variants(node))

    def test_dominant_excludes_other_variants(self):
        node = self._make_node(TrioInheritance.DOMINANT)
        ids = self._filter_variants(node)
        self.assertNotIn(self.recessive_v.pk, ids)
        self.assertNotIn(self.denovo_v.pk, ids)
        self.assertNotIn(self.control_v.pk, ids)

    def test_recessive_excludes_dominant_variant(self):
        node = self._make_node(TrioInheritance.RECESSIVE)
        self.assertNotIn(self.dominant_v.pk, self._filter_variants(node))

    def test_denovo_excludes_dominant_variant(self):
        node = self._make_node(TrioInheritance.DENOVO)
        self.assertNotIn(self.dominant_v.pk, self._filter_variants(node))

    def test_xlinked_excludes_dominant_variant(self):
        node = self._make_node(TrioInheritance.XLINKED_RECESSIVE)
        self.assertNotIn(self.dominant_v.pk, self._filter_variants(node))

    # ── Dominant (mosaic parent) ──────────────────────────────────────────────

    def test_mosaic_matches_alt_reads_in_a_hom_ref_called_mother(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_mother_v.pk, self._filter_variants(node))

    def test_mosaic_matches_low_vaf_het_called_father(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_father_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_full_het_parent(self):
        """ A parent at 48% is a constitutional het - that's plain dominant, not mosaic """
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.inherited_het_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_parent_below_min_alt_reads(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.single_alt_read_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_alt_reads_in_both_parents(self):
        """ Only one parent can be the mosaic one - reads in both is noise """
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.both_parents_reads_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_variants_the_proband_lacks(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.mother_mosaic_no_proband_v.pk, self._filter_variants(node))

    def test_mosaic_matches_when_the_allele_frequency_is_missing(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_missing_af_v.pk, self._filter_variants(node))

    def test_mosaic_matches_when_the_vcf_has_no_allele_frequency_field(self):
        """ AD carries the mode on its own - AF is only stored when the VCF has the FORMAT field """
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_null_af_v.pk, self._filter_variants(node))

    def test_mosaic_min_alt_reads_raises_the_bar(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT, mosaic_min_alt_reads=4)
        self.assertNotIn(self.mosaic_mother_v.pk, self._filter_variants(node))

    def test_mosaic_max_af_lets_a_higher_vaf_parent_in(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT, mosaic_max_af=0.6)
        self.assertIn(self.inherited_het_v.pk, self._filter_variants(node))

    def test_mosaic_is_a_source_node(self):
        self.assertEqual(self._make_node(TrioInheritance.MOSAIC_PARENT).max_inputs, 0)

    def test_mosaic_always_warns_about_the_data_it_needs(self):
        node = self._make_node(TrioInheritance.MOSAIC_PARENT)
        self.assertTrue(node.get_warnings())
        self.assertEqual(self._make_node(TrioInheritance.DOMINANT).get_warnings(), [])

    def test_mosaic_needs_no_affected_parent(self):
        self.assertEqual(self._get_inheritance_errors(TrioInheritance.MOSAIC_PARENT), [])

    # ── Validation ────────────────────────────────────────────────────────────

    def test_dominant_with_affected_mother_no_errors(self):
        # trio has mother_affected=True
        self.assertEqual(self._get_inheritance_errors(TrioInheritance.DOMINANT), [])

    def test_dominant_no_affected_parent_raises_error(self):
        self.trio.mother_affected = False
        self.trio.father_affected = False
        errors = self._get_inheritance_errors(TrioInheritance.DOMINANT)
        self.assertGreater(len(errors), 0)
        self.assertIn("affected parent", errors[0].lower())
        self.trio.mother_affected = True  # restore
        self.trio.save()

    def test_xlinked_affected_mother_raises_error(self):
        # trio has mother_affected=True — xlinked requires unaffected mother
        errors = self._get_inheritance_errors(TrioInheritance.XLINKED_RECESSIVE)
        self.assertGreater(len(errors), 0)
        self.assertIn("mother", errors[0].lower())

    # ── ANY_AFFECTED ──────────────────────────────────────────────────────────

    def test_any_affected_includes_variant_in_proband_only(self):
        # Trio fixture has mother_affected=True; proband is always affected.
        node = self._make_node(TrioInheritance.ANY_AFFECTED)
        self.assertIn(self.proband_only_v.pk, self._filter_variants(node))

    def test_any_affected_includes_variant_in_affected_mother(self):
        node = self._make_node(TrioInheritance.ANY_AFFECTED)
        self.assertIn(self.mother_only_v.pk, self._filter_variants(node))

    def test_any_affected_excludes_variant_in_unaffected_father_only(self):
        node = self._make_node(TrioInheritance.ANY_AFFECTED)
        self.assertNotIn(self.father_only_v.pk, self._filter_variants(node))

    def test_any_affected_collapses_when_no_affected_parent(self):
        # Flip the trio so only the proband is affected; variant in mother
        # alone should be excluded.
        self.trio.mother_affected = False
        self.trio.save()
        try:
            node = self._make_node(TrioInheritance.ANY_AFFECTED)
            ids = self._filter_variants(node)
            self.assertIn(self.proband_only_v.pk, ids)
            self.assertNotIn(self.mother_only_v.pk, ids)
        finally:
            self.trio.mother_affected = True
            self.trio.save()

    # ── SHARED_BY_ALL_AFFECTED (#2921) ────────────────────────────────────────

    def test_shared_by_all_affected_wants_the_affected_mother_to_carry_it(self):
        """ [proband, mother, father] - the trio's mother is affected, the father isn't """
        ids = self._filter_variants(self._make_node(TrioInheritance.SHARED_BY_ALL_AFFECTED))
        self.assertIn(self.dominant_v.pk, ids)   # EER
        self.assertIn(self.recessive_v.pk, ids)  # OEE - HET and HOM_ALT both count
        self.assertNotIn(self.proband_only_v.pk, ids)
        self.assertNotIn(self.mother_only_v.pk, ids)
        self.assertNotIn(self.father_only_v.pk, ids)

    def test_shared_by_all_affected_ignores_the_unaffected_father(self):
        """ Dominant drops what the unaffected father carries - this doesn't look at him at all """
        father_carrier_v = self._make_variant(6300, "EEE")
        father_hom_alt_v = self._make_variant(6400, "EOO")
        father_no_call_v = self._make_variant(6500, "EEU")
        father_no_record_v = self._make_variant(6600, "EE.")
        variants = [self.dominant_v, father_carrier_v, father_hom_alt_v, father_no_call_v, father_no_record_v]
        for requirement in ZygosityRequirement:
            node = self._make_node(TrioInheritance.SHARED_BY_ALL_AFFECTED, parent_zygosity_requirement=requirement)
            ids = self._filter_variants(node)
            for variant in variants:
                self.assertIn(variant.pk, ids, requirement)
        dominant_ids = self._filter_variants(self._make_node(TrioInheritance.DOMINANT))
        self.assertNotIn(father_carrier_v.pk, dominant_ids)

    def test_shared_by_all_affected_holds_an_affected_parent_to_the_zygosity_requirement(self):
        mother_no_call_v = self._make_variant(6700, "EUR")
        node = self._make_node(TrioInheritance.SHARED_BY_ALL_AFFECTED,
                               parent_zygosity_requirement=ZygosityRequirement.CALL_REQUIRED)
        self.assertNotIn(mother_no_call_v.pk, self._filter_variants(node))
        node = self._make_node(TrioInheritance.SHARED_BY_ALL_AFFECTED,
                               parent_zygosity_requirement=ZygosityRequirement.ALLOW_NO_CALL)
        ids = self._filter_variants(node)
        self.assertIn(mother_no_call_v.pk, ids)
        self.assertNotIn(self.proband_only_v.pk, ids)  # a called REF is still not carrying it

    def test_shared_by_all_affected_collapses_to_the_proband_when_no_parent_is_affected(self):
        self.trio.mother_affected = False
        self.trio.save()
        try:
            node = self._make_node(TrioInheritance.SHARED_BY_ALL_AFFECTED)
            ids = self._filter_variants(node)
            self.assertIn(self.proband_only_v.pk, ids)
            self.assertIn(self.dominant_v.pk, ids)
            self.assertNotIn(self.mother_only_v.pk, ids)
            self.assertEqual("Proband: HET, HOM_ALT", node._get_method_summary())
        finally:
            self.trio.mother_affected = True
            self.trio.save()

    def test_shared_by_all_affected_method_names_the_affected_members(self):
        node = self._make_node(TrioInheritance.SHARED_BY_ALL_AFFECTED)
        self.assertEqual("Proband: HET, HOM_ALT, Mother: HET, HOM_ALT", node._get_method_summary())

    def test_shared_by_all_affected_counts_live(self):
        """ No precomputed trio stats bucket is this mode """
        node = self._make_node(TrioInheritance.SHARED_BY_ALL_AFFECTED)
        with mock.patch(
                "analysis.models.nodes.sources.cohort_node.get_cached_label_count_for_cohort",
                return_value=999999):
            self.assertIsNone(node._get_cached_label_count(BuiltInFilters.TOTAL))

    # ── RECESSIVE_ONE_CARRIER_PARENT (#321) ──────────────────────────────────

    def test_recessive_one_carrier_parent_needs_a_het_parent(self):
        """ [proband, mother, father] - either parent can be the carrier, not neither """
        father_carrier_v = self._make_variant(9000, "ORE")
        no_carrier_v = self._make_variant(9100, "ORR")
        ids = self._filter_variants(self._make_node(TrioInheritance.RECESSIVE_ONE_CARRIER_PARENT))
        self.assertIn(father_carrier_v.pk, ids)
        self.assertNotIn(no_carrier_v.pk, ids)

    def test_recessive_one_carrier_parent_ref_call_required_drops_a_parent_with_no_record(self):
        """ A cohort merged from separate VCFs stores no record as MISSING - only a called REF is a deletion lead """
        father_no_record_v = self._make_variant(9200, "OE.")
        mode = TrioInheritance.RECESSIVE_ONE_CARRIER_PARENT
        node = self._make_node(mode, parent_zygosity_requirement=ZygosityRequirement.CALL_REQUIRED)
        self.assertIn(father_no_record_v.pk, self._filter_variants(node))
        node = self._make_node(mode, parent_zygosity_requirement=ZygosityRequirement.REF_CALL_REQUIRED)
        self.assertNotIn(father_no_record_v.pk, self._filter_variants(node))

    def test_recessive_one_carrier_parent_counts_live(self):
        """ No precomputed trio stats bucket is this mode """
        node = self._make_node(TrioInheritance.RECESSIVE_ONE_CARRIER_PARENT)
        with mock.patch(
                "analysis.models.nodes.sources.cohort_node.get_cached_label_count_for_cohort",
                return_value=999999):
            self.assertIsNone(node._get_cached_label_count(BuiltInFilters.TOTAL))

    # ── Cached label counts vs parent restriction ──────────────────────────────

    def test_only_compound_het_takes_a_parent(self):
        """Compound het is the only inheritance mode with an input; the rest are source nodes
        whose cohort-wide cached counts are valid (no parent restriction)."""
        self.assertTrue(self._make_node(TrioInheritance.COMPOUND_HET).has_input())
        for mode in (TrioInheritance.RECESSIVE, TrioInheritance.DENOVO, TrioInheritance.DOMINANT,
                     TrioInheritance.XLINKED_RECESSIVE, TrioInheritance.ALL_RECESSIVE,
                     TrioInheritance.ANY_AFFECTED):
            self.assertFalse(self._make_node(mode).has_input(), f"{mode} should be a source node")

    def test_compound_het_does_not_use_cohort_label_cache(self):
        """Compound het intersects its parent's queryset, so the cohort-wide stats cache (which
        ignores the parent) must NOT be consulted - otherwise it over-counts and trips the
        single-parent check in node_counts(). Regression for comp-het count > parent count."""
        node = self._make_node(TrioInheritance.COMPOUND_HET)
        with mock.patch(
                "analysis.models.nodes.sources.cohort_node.get_cached_label_count_for_cohort",
                return_value=999999):
            self.assertIsNone(node._get_cached_label_count(BuiltInFilters.TOTAL))

    def test_cache_miss_recomputes_the_trio_not_the_cohort(self):
        """ Trio buckets are written by calculate_trio_stats, so a miss has to enqueue that - a cohort
            recompute is fresh without them and would never write them """
        node = self._make_node(TrioInheritance.DENOVO)
        with (mock.patch("analysis.models.nodes.sources.trio_node.enqueue_trio_stats_recompute") as trio_enqueue,
              mock.patch("analysis.models.nodes.stats_cache.enqueue_cohort_stats_recompute") as cohort_enqueue):
            self.assertIsNone(node._get_cached_label_count(BuiltInFilters.TOTAL))
        trio_enqueue.assert_called_once_with(self.trio, self.analysis.annotation_version)
        cohort_enqueue.assert_not_called()

    # ── Zygosity table ────────────────────────────────────────────────────────

    def test_zygosity_table_mosaic_thresholds_are_on_the_parent_rows_only(self):
        """ Both parents carry the threshold template the editor fills in; the proband row is
            about the proband, so it says nothing about parental read support """
        entry = TrioNode.get_zygosity_table_data()[TrioInheritance.MOSAIC_PARENT]
        for key in ("other_filters_mother", "other_filters_father"):
            self.assertIn("{alt_reads}", entry[key])
            self.assertIn("{af}", entry[key])
        self.assertNotIn("other_filters_proband", entry)
