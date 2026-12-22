from django.contrib.auth.models import User
from django.test import TestCase

from annotation.fake_data import get_fake_annotation_version
from patients.enums import Sex
from patients.models import Patient
from patients.patient_sex_check import PatientSexCheck
from snpdb.enums import VariantOrigin
from snpdb.fake_data import create_fake_cohort
from snpdb.models import (
    CohortGenotypeCollection,
    CohortGenotypeStats,
    GenomeBuild,
    SampleStatsCodeVersion,
)
from snpdb.models.models_vcf import SamplePloidy


class TestPatientSexCheck(TestCase):
    """ Each sample of a patient is judged on its own DNA, so a chrX guess and another sample's ploidy
        result are compared rather than one taking the other's value (#3064) """
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.get_or_create(username='testuser_patient_sex_check', is_superuser=True)[0]
        cls.genome_build = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(cls.genome_build)
        cohort = create_fake_cohort(cls.user, cls.genome_build)
        samples = {cs.sample.name: cs.sample for cs in cohort.cohortsample_set.select_related("sample")}
        cls.small_variant_sample = samples["proband"]
        cls.ploidy_sample = samples["father"]
        cls.tumour_sample = samples["mother"]
        cls.patient = Patient.objects.create(patient_code="PATIENT_SEX_CHECK", sex=Sex.MALE)
        for sample in samples.values():
            sample.patient = cls.patient
            sample.save()
        cls.tumour_sample.variants_type = VariantOrigin.SOMATIC_ONLY
        cls.tumour_sample.save()
        code_version = SampleStatsCodeVersion.objects.create(name="SampleStats", version=1)
        cgc = CohortGenotypeCollection.objects.get(cohort=cohort)
        cls.small_variant_stats = CohortGenotypeStats.objects.create(cohort_genotype_collection=cgc,
                                                                     sample=cls.small_variant_sample,
                                                                     code_version=code_version)
        CohortGenotypeStats.objects.create(cohort_genotype_collection=cgc, sample=cls.tumour_sample,
                                           code_version=code_version, x_hom_count=200, x_het_count=200)
        cls.ploidy = SamplePloidy.objects.create(sample=cls.ploidy_sample, sex_karyotype="XY")

    def _check(self, small_variant_sex: Sex, karyotype="XY", patient_sex=Sex.MALE) -> PatientSexCheck:
        x_counts = {Sex.MALE: (200, 10), Sex.FEMALE: (200, 200), Sex.UNKNOWN: (0, 0)}[small_variant_sex]
        self.small_variant_stats.x_hom_count, self.small_variant_stats.x_het_count = x_counts
        self.small_variant_stats.save()
        self.ploidy.sex_karyotype = karyotype
        self.ploidy.save()
        self.patient.sex = patient_sex
        self.patient.save()
        return PatientSexCheck.for_patient(self.user, self.patient)

    def test_samples_disagree(self):
        check = self._check(Sex.FEMALE)
        self.assertTrue(check.samples_disagree)
        self.assertEqual({self.small_variant_sample, self.ploidy_sample}, {s.sample for s in check.germline})

    def test_agreement_has_no_message(self):
        """ The female tumour is somatic, so it's information rather than a disagreement """
        check = self._check(Sex.MALE)
        self.assertFalse(check.has_disagreement)
        self.assertEqual([self.tumour_sample], [s.sample for s in check.somatic_differing])

    def test_record_disagrees(self):
        check = self._check(Sex.MALE, patient_sex=Sex.FEMALE)
        self.assertFalse(check.samples_disagree)
        self.assertTrue(check.record_disagrees)

    def test_unknown_sample_not_compared(self):
        self.assertFalse(self._check(Sex.UNKNOWN).has_disagreement)

    def test_xxy_is_a_finding_not_a_disagreement(self):
        check = self._check(Sex.MALE, karyotype="XXY")
        self.assertFalse(check.has_disagreement)
        self.assertEqual(["XXY"], [s.sex_karyotype for s in check.sex_karyotype_findings])
