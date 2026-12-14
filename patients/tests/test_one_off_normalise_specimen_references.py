"""
one_off_normalise_specimen_references: rows saved before PATIENT_SPECIMEN_REFERENCE_NORMALIZER was set are renamed,
or folded into the canonical twin a later post made (SACGF/variantgrid_sapath#464)
"""
from datetime import datetime
from io import StringIO

from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase, override_settings
from django.utils import timezone

from patients.enums import NucleicAcid, SpecimenMeasureType
from patients.models import Extraction, Patient, Specimen, SpecimenMeasure
from patients.tests.test_external_references import DASHED_ACCESSION_NORMALIZER
from snpdb.enums import ImportStatus
from snpdb.models import VCF, GenomeBuild, Sample


class TestOneOffNormaliseSpecimenReferences(TestCase):

    def setUp(self):
        user = User.objects.create_user("normalise_one_off_user")
        self.patient = Patient.objects.create(patient_code="PATIENT-ONEOFF")
        # Saved before the setting was switched on
        self.old_specimen = Specimen.objects.create(reference_id="2600000010", patient=self.patient,
                                                    description="from the LIMS")
        self.old_dna = Extraction.objects.create(specimen=self.old_specimen, reference_id="2600000010C",
                                                 nucleic_acid_source=NucleicAcid.DNA, extraction_date=timezone.make_aware(datetime(2026, 1, 1)))
        self.old_rna = Extraction.objects.create(specimen=self.old_specimen, reference_id="2600000010B")
        self.old_measure = SpecimenMeasure.objects.create(specimen=self.old_specimen,
                                                          measure_type=SpecimenMeasureType.TUMOUR_FRACTION, value=40)
        vcf = VCF.objects.create(name="normalise_one_off.vcf", genotype_samples=1,
                                 genome_build=GenomeBuild.get_name_or_alias("GRCh37"),
                                 import_status=ImportStatus.SUCCESS, user=user, date=timezone.now())
        self.sample = Sample.objects.create(name="dna_arm", vcf=vcf, patient=self.patient, extraction=self.old_dna)

    def _run(self, *args):
        with override_settings(PATIENT_SPECIMEN_REFERENCE_NORMALIZER=DASHED_ACCESSION_NORMALIZER):
            call_command("one_off_normalise_specimen_references", *args, stdout=StringIO())

    def _make_twins(self, extraction_date=None):
        """ A re-post after the setting was switched on """
        with override_settings(PATIENT_SPECIMEN_REFERENCE_NORMALIZER=DASHED_ACCESSION_NORMALIZER):
            specimen = Specimen.objects.create(reference_id="26-000-00010", patient=self.patient)
            dna = Extraction.objects.create(specimen=specimen, reference_id="26-000-00010C",
                                            nucleic_acid_source=NucleicAcid.DNA, extraction_date=extraction_date)
            SpecimenMeasure.objects.create(specimen=specimen, measure_type=SpecimenMeasureType.TUMOUR_FRACTION,
                                           value=60)
        return specimen, dna

    def test_without_a_twin_rows_are_renamed(self):
        self._run()
        self.old_specimen.refresh_from_db()
        self.assertEqual("26-000-00010", self.old_specimen.reference_id)
        self.assertEqual({"26-000-00010B", "26-000-00010C"},
                         set(self.old_specimen.extraction_set.values_list("reference_id", flat=True)))

    def test_folded_into_the_canonical_twin(self):
        specimen, dna = self._make_twins()
        self._run()

        self.assertFalse(Specimen.objects.filter(pk=self.old_specimen.pk).exists())
        self.assertEqual([specimen], list(self.patient.specimen_set.all()))
        specimen.refresh_from_db()
        self.assertEqual("from the LIMS", specimen.description, "a field set only on the old row is kept")
        self.assertEqual({"26-000-00010B", "26-000-00010C"},
                         set(specimen.extraction_set.values_list("reference_id", flat=True)))
        self.sample.refresh_from_db()
        self.assertEqual(dna, self.sample.extraction)
        self.assertEqual([60], list(specimen.specimenmeasure_set.values_list("value", flat=True)),
                         "the newer measure stands")

    def test_conflicting_extraction_leaves_the_specimen(self):
        self._make_twins(extraction_date=timezone.make_aware(datetime(2026, 2, 2)))
        self._run()
        self.old_specimen.refresh_from_db()
        self.assertEqual("2600000010", self.old_specimen.reference_id, "left for a person to decide")
        self.sample.refresh_from_db()
        self.assertEqual(self.old_specimen, self.sample.extraction.specimen)

    def test_dry_run_changes_nothing(self):
        self._make_twins()
        self._run("--dry-run")
        self.old_specimen.refresh_from_db()
        self.assertEqual("2600000010", self.old_specimen.reference_id)
