from django.contrib.auth.models import User
from django.test import TestCase
from guardian.shortcuts import remove_perm

from library.guardian_utils import (
    DjangoPermission,
    add_all_users_group_read_permission,
    add_public_group_read_permission,
    public_group,
)
from patients.enums import Zygosity
from snpdb.fake_data import create_fake_cohort, make_cohort_genotype
from snpdb.models import GenomeBuild, Sample
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant
from variantopedia.public_access import public_observations


class PublicAccessTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.grch37()
        user = User.objects.get_or_create(username="public_access_user")[0]
        cls.public_cohort = create_fake_cohort(user, cls.grch37, name="public_access_open")
        cls.private_cohort = create_fake_cohort(user, cls.grch37, name="public_access_private")
        for sample in Sample.objects.filter(vcf=cls.public_cohort.vcf):
            add_public_group_read_permission(sample)
        # Shared with every logged-in user, which a visitor without a login is not
        for sample in Sample.objects.filter(vcf=cls.private_cohort.vcf):
            remove_perm(DjangoPermission.perm(sample, DjangoPermission.READ), public_group(), sample)
            add_all_users_group_read_permission(sample)

    def _variant(self, position: int):
        return slowly_create_test_variant("3", position, "A", "T", self.grch37)

    def test_counts_only_public_samples(self):
        variant = self._variant(5000)
        # Cohort sample order is proband, mother, father
        make_cohort_genotype(self.public_cohort.cohort_genotype_collection, variant,
                             Zygosity.HET + Zygosity.HOM_ALT + Zygosity.HOM_REF)
        make_cohort_genotype(self.private_cohort.cohort_genotype_collection, variant,
                             Zygosity.HOM_ALT + Zygosity.HOM_ALT + Zygosity.HET)

        observations = public_observations(variant)
        self.assertEqual((1, 1), (observations.het, observations.hom_alt))

