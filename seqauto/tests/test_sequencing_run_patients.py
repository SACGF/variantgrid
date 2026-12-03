"""
Sequencing run page Patients tab - sample sheet rows grouped patient -> extraction
"""
from django.contrib.auth.models import User
from django.test import TestCase
from django.urls import reverse
from django.utils import timezone

from patients.enums import MatchStatus
from patients.models import Extraction, Patient, Specimen
from seqauto.models import DragenTSO500CombinedVariantOutput, SampleFromSequencingSample
from seqauto.tests.test_extraction_link import make_sample_sheet, make_sequencing_run
from seqauto.views import _get_sequencing_run_patients
from snpdb.models import VCF, Sample


class SequencingRunPatientsTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.create_superuser(username="run_patients_user")
        cls.sequencing_run = sequencing_run = make_sequencing_run("RUN_PATIENTS")
        cls.sample_sheet, (cls.ss_claimed, cls.ss_hand_set, cls.ss_unmatched) = make_sample_sheet(
            sequencing_run, ["CLAIMED", "HAND_SET", "UNMATCHED"])

        cls.patient = Patient.objects.create(first_name="RUN", last_name="PATIENT")
        specimen = Specimen.objects.create(patient=cls.patient, reference_id="S1")
        cls.extraction = Extraction.objects.create(specimen=specimen, reference_id="S1A")

        # Extraction only claimed by the sequencing sample, not yet carried down to the Sample
        cls.ss_claimed.extraction = cls.extraction
        cls.ss_claimed.save()
        cls._make_sample(cls.ss_claimed)
        # Patient set by hand on the Sample, no extraction
        cls._make_sample(cls.ss_hand_set, patient=cls.patient)
        cls.ss_unmatched.extraction_match_status = MatchStatus.PENDING
        cls.ss_unmatched.save()

    @classmethod
    def _make_sample(cls, sequencing_sample, patient=None):
        vcf = VCF.objects.create(name=sequencing_sample.sample_name, date=timezone.now(), user=cls.user,
                                 genotype_samples=1)
        sample = Sample.objects.create(vcf=vcf, name=sequencing_sample.sample_name,
                                       vcf_sample_name=sequencing_sample.sample_name, patient=patient)
        SampleFromSequencingSample.objects.create(sample=sample, sequencing_sample=sequencing_sample)
        return sample

    def test_grouping(self):
        data = _get_sequencing_run_patients(self.sample_sheet, self.user)
        (run_patient,) = data["run_patients"]
        self.assertEqual(run_patient["patient"], self.patient)
        rows_by_extraction = dict(run_patient["extractions"])
        self.assertEqual([r.sequencing_sample for r in rows_by_extraction[self.extraction]], [self.ss_claimed])
        self.assertEqual([r.sequencing_sample for r in rows_by_extraction[None]], [self.ss_hand_set])

        (unmatched,) = data["unmatched_run_samples"]
        self.assertIsNone(unmatched.sample)
        self.assertEqual(unmatched.match_record.extraction_match_status, MatchStatus.PENDING)

    def test_tso500_pair_linked_by_its_arm_rows(self):
        cvo = DragenTSO500CombinedVariantOutput.objects.create(sequencing_run_name=self.sequencing_run.name,
                                                               pair_id="1_C0000001_X_2600000001", user=self.user,
                                                               dna_sequencing_sample=self.ss_claimed,
                                                               rna_sequencing_sample=self.ss_hand_set)
        (run_patient,) = _get_sequencing_run_patients(self.sample_sheet, self.user)["run_patients"]
        self.assertEqual(run_patient["tso500_pairs"], [(cvo.pair_id, cvo.get_absolute_url())])

    def test_a_replaced_vcf_is_labelled_on_the_patients_and_sample_sheet_tabs(self):
        """ #2929 - a re-sent sample keeps its sample sheet row beside the new one, with the same name """
        earlier = Sample.objects.get(samplefromsequencingsample__sequencing_sample=self.ss_hand_set)
        resent = self._make_sample(self.ss_hand_set, patient=self.patient)
        VCF.objects.filter(pk=earlier.vcf_id).update(replaced_by=resent.vcf, replaced_date=timezone.now())

        self.client.force_login(self.user)
        response = self.client.get(reverse("view_sequencing_run",
                                           kwargs={"sequencing_run_id": self.sequencing_run.pk}))
        self.assertEqual(response.status_code, 200)
        # Patients tab: the earlier sample and its VCF. SampleSheet tab: the earlier sample
        self.assertEqual(response.content.decode().count(">replaced</span>"), 3)
