"""
Building a custom cohort from VCFs whose genotypes are split between common and uncommon partitions differently, or
not at all: each variant ends up with one row holding every sample's genotype (#3085).
"""
from io import StringIO
from typing import Optional
from unittest import mock

from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase, override_settings
from django.utils import timezone

from annotation.fake_data import get_fake_annotation_version
from library.django_utils.django_partition import bulk_create_in_partition, temporary_db_table
from snpdb.enums import CohortGenotypeCollectionType
from snpdb.fake_data import create_fake_cohort
from snpdb.models import (
    Cohort,
    CohortGenotype,
    CohortGenotypeCollection,
    CohortGenotypeCommonFilterVersion,
    CohortGenotypeTaskVersion,
    CommonVariantClassified,
    GenomeBuild,
)
from snpdb.tasks import cohort_genotype_tasks
from snpdb.tasks.cohort_genotype_tasks import create_cohort_genotype_and_launch_task
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant

COMMON_FILTER_SETTINGS = {"gnomad_version": "2.1.1", "gnomad_af_min": 0.05, "clinical_significance_max": "3"}


@override_settings(CELERY_TASK_ALWAYS_EAGER=True, VCF_IMPORT_COMMON_FILTERS={"GRCh37": COMMON_FILTER_SETTINGS})
class CustomCohortBuildTest(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.get_or_create(username="testuser")[0]
        cls.genome_build = GenomeBuild.grch37()
        get_fake_annotation_version(cls.genome_build)
        cls.common_filter = CohortGenotypeCommonFilterVersion.objects.create(genome_build=cls.genome_build,
                                                                            **COMMON_FILTER_SETTINGS)
        cls.variant = slowly_create_test_variant("3", 128198980, 'G', 'C', cls.genome_build)

    def _create_vcf_cohort(self, name: str, zygosity: str,
                           held_as_common_by: Optional[CohortGenotypeCommonFilterVersion]) -> Cohort:
        """ A VCF where every sample has the variant, in its common partition if given a filter. Without one the VCF
            has a single partition, as if imported before the split """
        cohort = create_fake_cohort(self.user, self.genome_build, name=name)
        cgc = cohort.cohort_genotype_collection
        if held_as_common_by:
            cgc.common_collection = CohortGenotypeCollection.objects.create(
                cohort=cohort, cohort_version=cohort.version, num_samples=cgc.num_samples,
                collection_type=CohortGenotypeCollectionType.COMMON, common_filter=held_as_common_by)
            cgc.save()
            cgc = cgc.common_collection
        self._write_genotype(cgc, zygosity * cgc.num_samples)
        return cohort

    def _write_genotype(self, cgc: CohortGenotypeCollection, samples_zygosity: str):
        bulk_create_in_partition(cgc, CohortGenotype, "snpdb_cohortgenotype", [
            CohortGenotype(collection=cgc, variant=self.variant, samples_zygosity=samples_zygosity,
                           samples_read_depth=[20] * len(samples_zygosity))])

    def _create_custom_cohort(self, *vcf_cohorts: Cohort) -> Cohort:
        cohort = Cohort.objects.create(name="custom", user=self.user, genome_build=self.genome_build)
        cohort.set_samples([vcf_cohort.get_samples().first().pk for vcf_cohort in vcf_cohorts])
        return cohort

    def _build(self, *vcf_cohorts: Cohort) -> Cohort:
        cohort = self._create_custom_cohort(*vcf_cohorts)
        create_cohort_genotype_and_launch_task(cohort, run_async=False)
        return cohort

    def _zygosities(self, cohort: Cohort) -> dict[str, list[str]]:
        cgc = Cohort.objects.get(pk=cohort.pk).cohort_genotype_collection  # Cached on the cohort
        zygosities = {}
        for name, partition_cgc in {"uncommon": cgc, "common": cgc.common_collection}.items():
            with temporary_db_table(CohortGenotype, partition_cgc.get_partition_table()):
                zygosities[name] = list(CohortGenotype.objects.values_list("samples_zygosity", flat=True))
        return zygosities

    def test_common_in_every_vcf(self):
        cohort = self._build(self._create_vcf_cohort("a", "E", self.common_filter),
                             self._create_vcf_cohort("b", "O", self.common_filter))
        self.assertEqual(self._zygosities(cohort), {"uncommon": [], "common": ["EO"]})

    def test_common_in_one_vcf_and_uncommon_in_another(self):
        vcf_cohorts = [self._create_vcf_cohort("split", "E", self.common_filter),
                       self._create_vcf_cohort("before_split", "O", None)]
        cohort = self._build(*vcf_cohorts)
        self.assertEqual(self._zygosities(cohort), {"uncommon": ["EO"], "common": []})
        cgc = cohort.cohort_genotype_collection
        for vcf_cohort, zygosity in zip(vcf_cohorts, "EO"):
            sample_genotype = cgc.get_sample_genotype(vcf_cohort.get_samples().first(), self.variant)
            self.assertEqual((sample_genotype.zygosity, sample_genotype.read_depth), (zygosity, 20))

    def test_common_only_by_another_gnomad_version(self):
        """ It may be rare in the gnomAD version the cohort's common partition is skipped for """
        other_filter = CohortGenotypeCommonFilterVersion.objects.create(
            genome_build=self.genome_build, **COMMON_FILTER_SETTINGS | {"gnomad_version": "2.0"})
        cohort = self._build(self._create_vcf_cohort("a", "E", self.common_filter),
                             self._create_vcf_cohort("b", "O", other_filter))
        self.assertEqual(self._zygosities(cohort), {"uncommon": ["EO"], "common": []})

    def test_classified_while_building(self):
        """ Recorded after the build read which variants to keep out of common """
        vcf_cohorts = [self._create_vcf_cohort(name, "E", self.common_filter) for name in "ab"]

        def _classified_after_read(common_filter):
            CommonVariantClassified.objects.create(variant=self.variant, common_filter=common_filter)
            return set()

        with mock.patch.object(cohort_genotype_tasks, "get_uncommon_variant_ids", _classified_after_read):
            cohort = self._build(*vcf_cohorts)
        self.assertEqual(self._zygosities(cohort), {"uncommon": ["EE"], "common": []})

    def test_one_off_rebuilds_cohorts_from_the_earlier_build(self):
        split = self._create_vcf_cohort("split", "E", self.common_filter)
        cohorts = {}
        for name in ("available", "archived"):
            source = self._create_vcf_cohort(name, "O", None)
            cohorts[name] = cohort = self._build(split, source)
            cgc = cohort.cohort_genotype_collection
            earlier_version = CohortGenotypeTaskVersion.objects.get_or_create(name="earlier")[0]
            CohortGenotypeCollection.objects.filter(cohort=cohort).update(task_version=earlier_version)
            cgc.truncate_related_objects()
            self._write_genotype(cgc, ".O")
            self._write_genotype(cgc.common_collection, "E.")
        source.vcf.data_archived_date = timezone.now()
        source.vcf.save()

        two_rows = {"uncommon": [".O"], "common": ["E."]}
        command = "one_off_rebuild_custom_cohorts"
        call_command(command, "--dry-run", stdout=StringIO())
        self.assertEqual(self._zygosities(cohorts["available"]), two_rows)
        call_command(command, stdout=StringIO())
        self.assertEqual(self._zygosities(cohorts["available"]), {"uncommon": ["EO"], "common": []})
        self.assertEqual(self._zygosities(cohorts["archived"]), two_rows)
