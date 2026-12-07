"""
A single-input node's grid inherits its parent's columns, so its queryset has to carry the parent's
annotations even when the parent is empty (#2973). A sub-cohort CohortNode's count columns are
annotations the node adds itself - the grid's own cohort genotype join doesn't provide them.
"""
from django.contrib.auth.models import User
from django.test import TestCase, override_settings

from analysis.grids import VariantGrid
from analysis.models import Analysis, CohortNode
from analysis.models.nodes.filters.population_node import PopulationNode
from annotation.fake_data import get_fake_annotation_version
from library.django_utils import FakeRequest
from snpdb.fake_data import create_fake_trio
from snpdb.models import GenomeBuild
from snpdb.models.models_cohort import CohortGenotype, CohortGenotypeCollection
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant


@override_settings(ANALYSIS_NODE_CACHE_Q=False, ANALYSIS_NODE_STORE_ID_SIZE_MAX=0)
class TestGridInheritedColumns(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.get_or_create(username='testuser_2973_inherited_columns')[0]
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(grch37)
        trio = create_fake_trio(cls.user, grch37)
        cls.sub_cohort = trio.cohort.create_sub_cohort(cls.user, list(trio.cohort.get_samples()[:2]))

        cgc = CohortGenotypeCollection.objects.get(cohort=trio.cohort)
        variant = slowly_create_test_variant("3", 1000, "A", "T", grch37)
        CohortGenotype.objects.create(collection=cgc, variant=variant, samples_zygosity="EER",
                                      ref_count=1, het_count=2, hom_count=0,
                                      samples_allele_depth=[20] * 3, samples_allele_frequency=[50] * 3,
                                      samples_read_depth=[30] * 3, samples_genotype_quality=[30] * 3,
                                      samples_phred_likelihood=[0] * 3)

        cls.analysis = Analysis(genome_build=grch37)
        cls.analysis.set_defaults_and_save(cls.user)

    @staticmethod
    def _ready(node):
        status, count = node.node_counts()
        node.update(status=status, count=count)
        node.status = status
        node.count = count
        return node

    def _grid_rows(self, cohort_node_kwargs) -> tuple[CohortNode, list[dict]]:
        cohort_node = self._ready(CohortNode.objects.create(analysis=self.analysis, cohort=self.sub_cohort,
                                                            accordion_panel=CohortNode.COUNT,
                                                            **cohort_node_kwargs))
        population_node = PopulationNode.objects.create(analysis=self.analysis)
        population_node.add_parent(cohort_node)
        population_node._cached_parents = None
        population_node.save()
        self._ready(population_node)

        grid = VariantGrid(FakeRequest(user=self.user), population_node)
        self.assertIn(cohort_node.ref_count_column, grid.value_columns())
        return cohort_node, list(grid.get_initial_queryset().values(*grid.value_columns()))

    def test_child_of_sub_cohort_node(self):
        cohort_node, rows = self._grid_rows({})
        self.assertEqual([2], [row[cohort_node.het_count_column] for row in rows])

    def test_child_of_empty_sub_cohort_node(self):
        # Both sub-cohort samples are HET, so requiring a HOM leaves the Cohort node empty
        _, rows = self._grid_rows({"min_hom_count": 1, "max_hom_count": 2})
        self.assertEqual([], rows)
