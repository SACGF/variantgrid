from unittest.mock import patch

from django.contrib.auth.models import User
from django.test import TestCase, override_settings

from analysis.enums import QuadInheritance
from analysis.models import Analysis, QuadNode
from analysis.models.nodes.sources.quad_node import QuadCompHet
from analysis.tests.inheritance_node_mixin import InheritanceNodeTestsMixin
from annotation.fake_data import get_fake_annotation_version
from patients.enums import Zygosity, ZygosityRequirement
from snpdb.fake_data import DEFAULT_GENOTYPE_VALUES, create_fake_quad, make_cohort_genotype
from snpdb.models import GenomeBuild
from snpdb.models.models_cohort import CohortGenotypeCollection
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant


@override_settings(ANALYSIS_NODE_CACHE_Q=False)
class TestQuadNodeInheritance(InheritanceNodeTestsMixin, TestCase):
    """
    End-to-end tests for QuadNode inheritance filters.

    The inheritance modes shared with TrioNode come from InheritanceNodeTestsMixin (run here
    over the 4-sample layout); what's here is the sibling constraint that distinguishes Quad
    from Trio, plus the compound-het foreign-sample regression.

    Sample layout (from create_fake_quad) - both parents are unaffected:
        packed_field_index 0 → proband
        packed_field_index 1 → mother
        packed_field_index 2 → father
        packed_field_index 3 → sibling

    samples_zygosity encoding: E=HET, R=HOM_REF, O=HOM_ALT, U=UNKNOWN, .=MISSING
    """
    INHERITANCE = QuadInheritance
    NODE_CLASS = QuadNode
    PARENT_ZYGOSITY_REQUIREMENT = "parent_zygosity_requirement"
    # samples_zygosity index: [proband, mother, father, sibling]
    SHARED_ZYGOSITIES = {
        "recessive_v": "OEER",               # sibling=HOM_REF - a carrier is ok, not affected
        "denovo_v": "ERRR",
        "denovo_father_no_record_v": "ER.R",
        "control_v": "RRRR",
        "unknown_father_v": "OEUR",
        "xlinked_v": "OERR",
        "xlinked_unknown_mother_v": "OURR",
    }

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        user = User.objects.get_or_create(username='testuser_quad')[0]
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(cls.grch37)

        cls.analysis = Analysis(genome_build=cls.grch37)
        cls.analysis.set_defaults_and_save(user)

        # ── Quad with unaffected sibling ─────────────────────────────────────
        cls.quad = create_fake_quad(user, cls.grch37, sibling_affected=False)
        cls.cgc = CohortGenotypeCollection.objects.get(cohort=cls.quad.cohort)
        cls.create_shared_variants(cls.cgc)

        # ── Quad with affected sibling ────────────────────────────────────────
        cls.quad_aff = create_fake_quad(user, cls.grch37, sibling_affected=True)
        cls.cgc_aff = CohortGenotypeCollection.objects.get(cohort=cls.quad_aff.cohort)

        # Recessive (affected sibling): sibling must be HOM_ALT like the proband
        cls.recessive_aff_v = cls._make_variant(cls.cgc_aff, 5000, "OEEO")
        # ...so a sibling who is only a carrier rules the variant out
        cls.recessive_sib_het_v = cls._make_variant(cls.cgc_aff, 5500, "OEEE")
        # Same pattern as unaffected-sibling recessive — sibling has HOM_REF, not HAS_VARIANT
        cls.recessive_sib_ref_v = cls._make_variant(cls.cgc_aff, 6000, "OEER")
        # Proband-only variant: proband=HET, others HOM_REF
        cls.proband_only_v = cls._make_variant(cls.cgc_aff, 8000, "ERRR")
        # Sibling-only variant: sibling=HET, everyone else HOM_REF
        cls.sibling_only_v = cls._make_variant(cls.cgc_aff, 8100, "RRRE")
        # Mother-only variant: mother=HET, everyone else HOM_REF
        cls.mother_only_v = cls._make_variant(cls.cgc_aff, 8200, "RERR")
        # Recessive w/ unknown sibling: proband=HOM_ALT, parents=HET, sibling=UNKNOWN.
        # On the affected-sibling quad the sibling must be HOM_ALT, so this only passes
        # when sibling zygosity is not required.
        cls.recessive_sib_unknown_v = cls._make_variant(cls.cgc_aff, 8300, "OEEU")

        # Mosaic parent (#1830) - AD/AF matter as much as the call. [proband, mother, father, sibling]
        # Unaffected-sibling quad: mother called HOM_REF with 3 alt reads at 6%, sibling clean
        cls.mosaic_mother_v = cls._make_variant(cls.cgc, 8000, "ERRR", [15, 3, 0, 0],
                                                [0.5, 0.06, 0.0, 0.0])
        # Father called HET, but at 15% - too low to be constitutional
        cls.mosaic_father_v = cls._make_variant(cls.cgc, 8100, "ERER", [15, 0, 4, 0],
                                                [0.5, 0.0, 0.15, 0.0])
        # Father is a full HET - inherited dominant, not mosaic
        cls.inherited_het_v = cls._make_variant(cls.cgc, 8200, "ERER", [15, 0, 14, 0],
                                                [0.5, 0.0, 0.48, 0.0])
        # A single alt read in each parent - below the evidence threshold
        cls.single_alt_read_v = cls._make_variant(cls.cgc, 8300, "ERRR", [15, 1, 1, 0],
                                                  [0.5, 0.02, 0.02, 0.0])
        # Reads in both parents - noise rather than one mosaic parent
        cls.both_parents_reads_v = cls._make_variant(cls.cgc, 8400, "ERRR", [15, 3, 3, 0],
                                                     [0.5, 0.06, 0.06, 0.0])
        # Mosaic mother, but the proband doesn't carry it
        cls.mother_mosaic_no_proband_v = cls._make_variant(cls.cgc, 8500, "RRRR", [0, 3, 0, 0],
                                                           [0.0, 0.06, 0.0, 0.0])
        # AF FORMAT field present but no value for this record - the missing number
        cls.mosaic_missing_af_v = cls._make_variant(cls.cgc, 8600, "ERRR", [15, 3, 0, 0],
                                                    [-1, -1, -1, -1])
        # VCF had no AF FORMAT field at all, so the whole column is NULL
        cls.mosaic_null_af_v = cls._make_variant(cls.cgc, 8700, "ERRR", [15, 3, 0, 0],
                                                 allele_frequency=None)
        # Mosaic mother with the sibling carrying it too - the two-affected-sibs case
        cls.mosaic_sibling_het_v = cls._make_variant(cls.cgc, 8800, "ERRE", [15, 3, 0, 15],
                                                     [0.5, 0.06, 0.0, 0.5])
        # ...and the same, in the affected-sibling quad
        cls.mosaic_aff_sibling_het_v = cls._make_variant(cls.cgc_aff, 8800, "ERRE", [15, 3, 0, 15],
                                                         [0.5, 0.06, 0.0, 0.5])
        # Mosaic mother, sibling HOM_REF, in the affected-sibling quad
        cls.mosaic_aff_sibling_ref_v = cls._make_variant(cls.cgc_aff, 8900, "ERRR", [15, 3, 0, 0],
                                                         [0.5, 0.06, 0.0, 0.0])
        # Mosaic mother, sibling is a no-call
        cls.mosaic_sibling_unknown_v = cls._make_variant(cls.cgc, 9200, "ERRU", [15, 3, 0, 0],
                                                         [0.5, 0.06, 0.0, 0.0])

    @classmethod
    def _make_variant(cls, cgc, position, samples_zygosity, allele_depth=DEFAULT_GENOTYPE_VALUES,
                      allele_frequency=DEFAULT_GENOTYPE_VALUES):
        variant = slowly_create_test_variant("3", position, "A", "T", cls.grch37)
        make_cohort_genotype(cgc, variant, samples_zygosity, allele_depth, allele_frequency)
        return variant

    def _make_node(self, inheritance, quad=None, **kwargs):
        return QuadNode.objects.create(
            analysis=self.analysis,
            quad=quad or self.quad,
            inheritance=inheritance,
            **kwargs
        )

    def _get_inheritance_errors(self, inheritance):
        return QuadNode.get_quad_inheritance_errors(self.quad, inheritance)

    # ── Sibling constraint (key distinction vs Trio) ──────────────────────────

    def test_affected_sibling_recessive_needs_sibling_homozygous(self):
        """ An affected sibling has the proband's own genotype - a carrier or REF sibling rules it out """
        node = self._make_node(QuadInheritance.RECESSIVE, quad=self.quad_aff)
        ids = self._filter_variants(node)
        self.assertIn(self.recessive_aff_v.pk, ids)
        self.assertNotIn(self.recessive_sib_het_v.pk, ids)
        self.assertNotIn(self.recessive_sib_ref_v.pk, ids)

    def test_affected_sibling_denovo_needs_sibling_to_share_it(self):
        """ Two affected children sharing a variant neither parent has (#2920) """
        node = self._make_node(QuadInheritance.DENOVO, quad=self.quad_aff)
        ids = self._filter_variants(node)
        self.assertIn(self.mosaic_aff_sibling_het_v.pk, ids)  # ERRE
        self.assertNotIn(self.proband_only_v.pk, ids)  # ERRR

    def test_unaffected_sibling_denovo_excludes_sibling_carrying_it(self):
        node = self._make_node(QuadInheritance.DENOVO, quad=self.quad)
        self.assertNotIn(self.mosaic_sibling_het_v.pk, self._filter_variants(node))  # ERRE

    def test_comp_het_only_filters_an_affected_sibling(self):
        """ An unaffected sibling may carry either hit, so they aren't held to HET for each (#2920) """
        for quad, sibling_zyg in [(self.quad, set()), (self.quad_aff, {Zygosity.HET})]:
            handler = QuadCompHet(self._make_node(QuadInheritance.COMPOUND_HET, quad=quad))
            self.assertEqual(handler._mum_but_not_dad()[3], sibling_zyg)
            self.assertEqual(handler._dad_but_not_mum()[3], sibling_zyg)

    def test_unaffected_sibling_recessive_includes_sibling_as_carrier(self):
        """With sibling_affected=False, sibling can be a carrier (HOM_REF or HET)."""
        node = self._make_node(QuadInheritance.RECESSIVE, quad=self.quad)
        self.assertIn(self.recessive_v.pk, self._filter_variants(node))  # sibling='R' is allowed

    # ── sibling_zygosity_requirement ──────────────────────────────────────────

    def test_sibling_call_required_excludes_unknown_sibling(self):
        node = self._make_node(QuadInheritance.RECESSIVE, quad=self.quad_aff,
                               sibling_zygosity_requirement=ZygosityRequirement.CALL_REQUIRED)
        self.assertNotIn(self.recessive_sib_unknown_v.pk, self._filter_variants(node))

    def test_sibling_allow_no_call_includes_unknown_sibling(self):
        node = self._make_node(QuadInheritance.RECESSIVE, quad=self.quad_aff,
                               sibling_zygosity_requirement=ZygosityRequirement.ALLOW_NO_CALL)
        self.assertIn(self.recessive_sib_unknown_v.pk, self._filter_variants(node))

    def test_sibling_requirement_independent_of_parent_requirement(self):
        """Requiring a sibling call but not a parent call still excludes a no-call sibling."""
        node = self._make_node(QuadInheritance.RECESSIVE, quad=self.quad_aff,
                               parent_zygosity_requirement=ZygosityRequirement.ALLOW_NO_CALL,
                               sibling_zygosity_requirement=ZygosityRequirement.CALL_REQUIRED)
        self.assertNotIn(self.recessive_sib_unknown_v.pk, self._filter_variants(node))

    # ── Dominant (mosaic parent) ──────────────────────────────────────────────

    def test_mosaic_matches_alt_reads_in_a_hom_ref_called_mother(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_mother_v.pk, self._filter_variants(node))

    def test_mosaic_matches_low_vaf_het_called_father(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_father_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_full_het_parent(self):
        """ A parent at 48% is a constitutional het - that's plain dominant, not mosaic """
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.inherited_het_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_parent_below_min_alt_reads(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.single_alt_read_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_alt_reads_in_both_parents(self):
        """ Only one parent can be the mosaic one - reads in both is noise """
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.both_parents_reads_v.pk, self._filter_variants(node))

    def test_mosaic_excludes_variants_the_proband_lacks(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertNotIn(self.mother_mosaic_no_proband_v.pk, self._filter_variants(node))

    def test_mosaic_matches_when_the_allele_frequency_is_missing(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_missing_af_v.pk, self._filter_variants(node))

    def test_mosaic_matches_when_the_vcf_has_no_allele_frequency_field(self):
        """ AD carries the mode on its own - AF is only stored when the VCF has the FORMAT field """
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertIn(self.mosaic_null_af_v.pk, self._filter_variants(node))

    def test_mosaic_min_alt_reads_raises_the_bar(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT, mosaic_min_alt_reads=4)
        self.assertNotIn(self.mosaic_mother_v.pk, self._filter_variants(node))

    def test_mosaic_max_af_lets_a_higher_vaf_parent_in(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT, mosaic_max_af=0.6)
        self.assertIn(self.inherited_het_v.pk, self._filter_variants(node))

    def test_mosaic_always_warns_about_the_data_it_needs(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT)
        self.assertTrue(node.get_warnings())
        self.assertEqual(self._make_node(QuadInheritance.RECESSIVE).get_warnings(), [])

    def test_mosaic_needs_no_affected_parent(self):
        # Both quads have unaffected parents - the mosaic one usually is
        self.assertEqual(self._get_inheritance_errors(QuadInheritance.MOSAIC_PARENT), [])

    # ── Dominant (mosaic parent) - the sibling ────────────────────────────────

    def test_mosaic_unaffected_sibling_excluded_when_carrying_the_variant(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT, quad=self.quad)
        self.assertNotIn(self.mosaic_sibling_het_v.pk, self._filter_variants(node))

    def test_mosaic_affected_sibling_matches_when_carrying_the_variant(self):
        """ Two affected sibs sharing a variant both parents were called 0/0 for - the case
            that motivates the mode """
        node = self._make_node(QuadInheritance.MOSAIC_PARENT, quad=self.quad_aff)
        self.assertIn(self.mosaic_aff_sibling_het_v.pk, self._filter_variants(node))

    def test_mosaic_affected_sibling_excluded_without_the_variant(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT, quad=self.quad_aff)
        self.assertNotIn(self.mosaic_aff_sibling_ref_v.pk, self._filter_variants(node))

    def test_mosaic_sibling_call_required_excludes_unknown_sibling(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT,
                               sibling_zygosity_requirement=ZygosityRequirement.CALL_REQUIRED)
        self.assertNotIn(self.mosaic_sibling_unknown_v.pk, self._filter_variants(node))

    def test_mosaic_sibling_allow_no_call_includes_unknown_sibling(self):
        node = self._make_node(QuadInheritance.MOSAIC_PARENT,
                               sibling_zygosity_requirement=ZygosityRequirement.ALLOW_NO_CALL)
        self.assertIn(self.mosaic_sibling_unknown_v.pk, self._filter_variants(node))

    # ── Validation ────────────────────────────────────────────────────────────

    def test_dominant_no_affected_parent_raises_error(self):
        # Both quads have mother_affected=False, father_affected=False
        errors = self._get_inheritance_errors(QuadInheritance.DOMINANT)
        self.assertGreater(len(errors), 0)

    def test_xlinked_affected_mother_raises_error(self):
        self.quad.mother_affected = True
        self.quad.save()
        try:
            errors = self._get_inheritance_errors(QuadInheritance.XLINKED_RECESSIVE)
            self.assertGreater(len(errors), 0)
        finally:
            self.quad.mother_affected = False
            self.quad.save()

    # ── CompHet node type ─────────────────────────────────────────────────────

    def test_quality_filter_ignores_foreign_ancestor_samples(self):
        """Regression: COMPOUND_HET is the only mode with a parent input, so get_sample_ids_with_genotype()
        includes ancestor samples that may not belong to this node's cohort. Per-sample quality
        filters must skip those rather than raising KeyError in get_array_index_for_sample_id."""
        node = self._make_node(QuadInheritance.COMPOUND_HET, min_dp=30)

        quad_sample_ids = list(self.quad.cohort.get_sample_ids())
        # A sample from the *other* quad's cohort - simulates a parent node feeding a foreign sample
        foreign_sample_id = self.quad_aff.proband.sample_id
        self.assertNotIn(foreign_sample_id, quad_sample_ids)

        with patch.object(node, "get_sample_ids_with_genotype", return_value=quad_sample_ids + [foreign_sample_id]):
            cohort, arg_q_dict = node.get_cohort_and_arg_q_dict()  # Must not raise KeyError

        self.assertEqual(cohort, self.quad.cohort)
        # min_dp filter is still applied (to the quad's own samples)
        self.assertIn(self.cgc.cohortgenotype_alias, arg_q_dict)

    # ── ANY_AFFECTED ──────────────────────────────────────────────────────────

    def test_any_affected_sibling_affected_includes_proband_only_variant(self):
        # quad_aff has sibling_affected=True
        node = self._make_node(QuadInheritance.ANY_AFFECTED, quad=self.quad_aff)
        self.assertIn(self.proband_only_v.pk, self._filter_variants(node))

    def test_any_affected_sibling_affected_includes_sibling_only_variant(self):
        node = self._make_node(QuadInheritance.ANY_AFFECTED, quad=self.quad_aff)
        self.assertIn(self.sibling_only_v.pk, self._filter_variants(node))

    def test_any_affected_sibling_affected_excludes_mother_only_variant(self):
        # mother is unaffected on quad_aff
        node = self._make_node(QuadInheritance.ANY_AFFECTED, quad=self.quad_aff)
        self.assertNotIn(self.mother_only_v.pk, self._filter_variants(node))

    def test_any_affected_sibling_unaffected_excludes_sibling_only_variant(self):
        # cls.quad has sibling_affected=False
        # sibling_only_v lives in cgc_aff; create one in the unaffected quad's cgc
        sib_only_unaff_v = self._make_variant(self.cgc, 9000, "RRRE")
        node = self._make_node(QuadInheritance.ANY_AFFECTED, quad=self.quad)
        self.assertNotIn(sib_only_unaff_v.pk, self._filter_variants(node))

    def test_any_affected_sibling_unaffected_includes_proband_only_variant(self):
        proband_only_unaff_v = self._make_variant(self.cgc, 9100, "ERRR")
        node = self._make_node(QuadInheritance.ANY_AFFECTED, quad=self.quad)
        self.assertIn(proband_only_unaff_v.pk, self._filter_variants(node))

    def test_any_affected_with_affected_mother_includes_mother_only(self):
        self.quad_aff.mother_affected = True
        self.quad_aff.save()
        try:
            node = self._make_node(QuadInheritance.ANY_AFFECTED, quad=self.quad_aff)
            self.assertIn(self.mother_only_v.pk, self._filter_variants(node))
        finally:
            self.quad_aff.mother_affected = False
            self.quad_aff.save()

    # ── SHARED_BY_ALL_AFFECTED (#2921) ────────────────────────────────────────

    def test_shared_by_all_affected_two_affected_children_keeps_what_a_parent_carries(self):
        """ [proband, mother, father, sibling] - the list two affected siblings have in common.
            Dominant wants the unaffected parents REF, so it drops everything inherited """
        from_mother_v = self._make_variant(self.cgc_aff, 9300, "EERE")
        from_both_v = self._make_variant(self.cgc_aff, 9400, "OEEO")
        mixed_zygosity_v = self._make_variant(self.cgc_aff, 9500, "EOEO")
        parents_ref_v = self._make_variant(self.cgc_aff, 9600, "ERRE")
        node = self._make_node(QuadInheritance.SHARED_BY_ALL_AFFECTED, quad=self.quad_aff)
        ids = self._filter_variants(node)
        for variant in (from_mother_v, from_both_v, mixed_zygosity_v, parents_ref_v):
            self.assertIn(variant.pk, ids)
        self.assertEqual("Proband: HET, HOM_ALT, Sibling: HET, HOM_ALT", node._get_method_summary())

        dominant_ids = self._filter_variants(self._make_node(QuadInheritance.DOMINANT, quad=self.quad_aff))
        self.assertIn(parents_ref_v.pk, dominant_ids)
        for variant in (from_mother_v, from_both_v, mixed_zygosity_v):
            self.assertNotIn(variant.pk, dominant_ids)

    def test_shared_by_all_affected_excludes_what_only_one_affected_child_carries(self):
        ids = self._filter_variants(self._make_node(QuadInheritance.SHARED_BY_ALL_AFFECTED, quad=self.quad_aff))
        self.assertNotIn(self.proband_only_v.pk, ids)
        self.assertNotIn(self.recessive_sib_ref_v.pk, ids)  # OEER
        self.assertNotIn(self.sibling_only_v.pk, ids)
        self.assertNotIn(self.mother_only_v.pk, ids)

    def test_shared_by_all_affected_unaffected_sibling_is_the_probands_variants(self):
        sibling_carrier_v = self._make_variant(self.cgc, 9300, "ERRE")
        sibling_only_v = self._make_variant(self.cgc, 9400, "RRRE")
        node = self._make_node(QuadInheritance.SHARED_BY_ALL_AFFECTED, quad=self.quad)
        ids = self._filter_variants(node)
        self.assertIn(self.denovo_v.pk, ids)     # ERRR
        self.assertIn(self.recessive_v.pk, ids)  # OEER
        self.assertIn(sibling_carrier_v.pk, ids)
        self.assertNotIn(sibling_only_v.pk, ids)
        self.assertEqual("Proband: HET, HOM_ALT", node._get_method_summary())

    def test_shared_by_all_affected_every_affected_member_counts(self):
        """ An affected mother joins the two children - the father stays unfiltered """
        mother_too_v = self._make_variant(self.cgc_aff, 9700, "EEEE")
        children_only_v = self._make_variant(self.cgc_aff, 9800, "EREE")
        self.quad_aff.mother_affected = True
        self.quad_aff.save()
        try:
            node = self._make_node(QuadInheritance.SHARED_BY_ALL_AFFECTED, quad=self.quad_aff)
            ids = self._filter_variants(node)
            self.assertIn(mother_too_v.pk, ids)
            self.assertNotIn(children_only_v.pk, ids)
        finally:
            self.quad_aff.mother_affected = False
            self.quad_aff.save()

    def test_shared_by_all_affected_zygosity_requirements_reach_only_the_affected(self):
        """ quad_aff: sibling affected, parents not - so the sibling's requirement decides a sibling
            no call, and no parent requirement touches a parent's no call or missing record """
        sibling_no_call_v = self.recessive_sib_unknown_v  # OEEU
        parent_no_call_v = self._make_variant(self.cgc_aff, 9900, "EU.E")
        mode = QuadInheritance.SHARED_BY_ALL_AFFECTED
        for parent_requirement in ZygosityRequirement:
            node = self._make_node(mode, quad=self.quad_aff, parent_zygosity_requirement=parent_requirement)
            ids = self._filter_variants(node)
            self.assertIn(parent_no_call_v.pk, ids, parent_requirement)
            self.assertNotIn(sibling_no_call_v.pk, ids, parent_requirement)

        node = self._make_node(mode, quad=self.quad_aff,
                               sibling_zygosity_requirement=ZygosityRequirement.ALLOW_NO_CALL)
        ids = self._filter_variants(node)
        self.assertIn(sibling_no_call_v.pk, ids)
        self.assertNotIn(self.proband_only_v.pk, ids)  # ERRR - a called REF sibling doesn't share it

        # With the sibling unaffected nothing is asked of their call either
        unaffected_sibling_no_call_v = self._make_variant(self.cgc, 9900, "ERRU")
        for sibling_requirement in ZygosityRequirement:
            node = self._make_node(mode, quad=self.quad, sibling_zygosity_requirement=sibling_requirement)
            self.assertIn(unaffected_sibling_no_call_v.pk, self._filter_variants(node), sibling_requirement)

    # ── Method summary ────────────────────────────────────────────────────────

    def test_method_summary_names_each_members_zygosities(self):
        """ Every mode reads like the Trio's - zygosity names per member, not Python sets (#2933) """
        proband_name = self.quad_aff.proband.sample.name
        sibling_name = self.quad_aff.sibling.sample.name
        mosaic = ("Proband: HET, HOM_ALT, and either parent (HET, REF) with ≥2 alt reads at AF ≤ 0.35 "
                  "while the other (REF) has <2 alt reads; Sibling: HET, HOM_ALT")
        expected = {
            QuadInheritance.RECESSIVE: "Proband: HOM_ALT, Mother: HET, Father: HET, Sibling: HOM_ALT",
            QuadInheritance.ALL_RECESSIVE: ("AR (Proband: HOM_ALT, Mother: HET, Father: HET, Sibling: HOM_ALT) "
                                            "OR XLR (Proband: HOM_ALT, Mother: HET, Sibling: HOM_ALT; chrX only)"),
            QuadInheritance.COMPOUND_HET: "Proband: HET, >=2 hits in gene from (mum OR dad), sibling HET for each hit",
            QuadInheritance.DOMINANT: "Proband: HET, HOM_ALT, Mother: REF, Father: REF, Sibling: HET, HOM_ALT",
            QuadInheritance.MOSAIC_PARENT: mosaic,
            QuadInheritance.DENOVO: "Proband: HET, HOM_ALT, Mother: REF, Father: REF, Sibling: HET, HOM_ALT",
            QuadInheritance.XLINKED_RECESSIVE: "Proband: HOM_ALT, Mother: HET, Sibling: HOM_ALT and contig name = 'X'",
            QuadInheritance.ANY_AFFECTED: ("Variant present in at least one affected family member "
                                           f"({proband_name}, {sibling_name})"),
            QuadInheritance.SHARED_BY_ALL_AFFECTED: "Proband: HET, HOM_ALT, Sibling: HET, HOM_ALT",
        }
        self.assertEqual(set(QuadInheritance), set(expected))
        for mode, method in expected.items():
            handler = QuadNode.INHERITANCE_CLASSES[mode](QuadNode(quad=self.quad_aff, inheritance=mode))
            self.assertEqual(method, handler.get_method(), mode)

    # ── Zygosity table ────────────────────────────────────────────────────────

    def test_zygosity_table_unfiltered_member_is_blank(self):
        """ A member a mode asks nothing of is blank, which the editor draws as '--' in every mode """
        table = QuadNode.get_zygosity_table_data()
        for mode in (QuadInheritance.ANY_AFFECTED, QuadInheritance.SHARED_BY_ALL_AFFECTED):
            self.assertEqual("", table[mode]["mother_unaffected"], mode)

    def test_zygosity_table_all_recessive_sibling_varies_with_affected_status(self):
        """ Both branches read the sibling's affected status, so the cell is split like the modes it ORs """
        entry = QuadNode.get_zygosity_table_data()[QuadInheritance.ALL_RECESSIVE]
        self.assertEqual(entry['sibling_unaffected'], "AR: HET, REF\nXLR: HET, REF")
        self.assertEqual(entry['sibling_affected'], "AR: HOM_ALT\nXLR: HOM_ALT")

    def test_zygosity_table_mosaic_sibling_varies_with_affected_status(self):
        entry = QuadNode.get_zygosity_table_data()[QuadInheritance.MOSAIC_PARENT]
        self.assertNotEqual(entry['sibling_affected'], entry['sibling_unaffected'])
        self.assertIn('alt reads', entry['other_filters_mother'])

    def test_zygosity_table_mosaic_thresholds_are_on_the_parent_rows_only(self):
        """ Both parents carry the threshold template the editor fills in; the proband and sibling
            rows are constitutional calls, so they say nothing about parental read support """
        entry = QuadNode.get_zygosity_table_data()[QuadInheritance.MOSAIC_PARENT]
        for key in ("other_filters_mother", "other_filters_father"):
            self.assertIn("{alt_reads}", entry[key])
            self.assertIn("{af}", entry[key])
        self.assertNotIn("other_filters_proband", entry)
        self.assertNotIn("other_filters_sibling", entry)
