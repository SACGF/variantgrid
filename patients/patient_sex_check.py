""" Patient-wide sex check (#3064): compares the sex detected from each of a patient's samples with the others
    and with the patient record. A disagreement is a sign of a sample swap or a sample linked to the wrong patient.

    Each sample is judged on its own DNA - its own ploidy caller's sex karyotype, else its own chrX genotypes - not
    the karyotype Sample.ploidy borrows from another sample of the same extraction, so a small variant VCF and the
    ploidy VCF from the same DNA are compared rather than made to agree.

    Entry point: PatientSexCheck.for_patient, shown by the patient_sex_check template tag (patients/templatetags/patient_tags.py)
    on the patient and sample pages and in the Duo / Trio / Quad wizard.
"""
from dataclasses import dataclass, field
from typing import Optional

from django.contrib.auth.models import User
from django.core.exceptions import ObjectDoesNotExist

from patients.enums import Sex
from patients.models.models_patient import Patient
from snpdb.models.models_vcf import Sample


@dataclass
class SampleDetectedSex:
    sample: Sample
    sex: Sex
    source: str  # What it was detected from - "sex karyotype XY" / "chrX genotypes"
    sex_karyotype: Optional[str] = None  # Set when it isn't XX or XY
    somatic: bool = False


def get_own_detected_sex(sample: Sample) -> SampleDetectedSex:
    """ The sample's own ploidy result, else its own chrX hom/het guess (@see Sample.get_detected_sex, which also
        takes a ploidy result from another sample of the same DNA) """
    try:
        ploidy = sample.sampleploidy
    except ObjectDoesNotExist:
        ploidy = None
    if ploidy and ploidy.sex != Sex.UNKNOWN:
        sex_karyotype = ploidy.sex_karyotype if ploidy.is_sex_chromosome_aneuploidy else None
        return SampleDetectedSex(sample, ploidy.sex, f"sex karyotype {ploidy.sex_karyotype}",
                                 sex_karyotype=sex_karyotype, somatic=sample.is_somatic)
    if stats := sample.get_genotype_stats():
        return SampleDetectedSex(sample, stats.chrx_sex_guess, "chrX genotypes", somatic=sample.is_somatic)
    return SampleDetectedSex(sample, Sex.UNKNOWN, "", somatic=sample.is_somatic)


@dataclass
class PatientSexCheck:
    patient: Patient
    samples: list[SampleDetectedSex] = field(default_factory=list)  # Only those with a detected sex

    @staticmethod
    def for_patient(user: User, patient: Patient) -> 'PatientSexCheck':
        """ Over the patient's samples the user can see """
        samples_qs = Sample.filter_for_user(user, queryset=patient.get_samples()).select_related("sampleploidy")
        detected = [get_own_detected_sex(sample) for sample in samples_qs]
        return PatientSexCheck(patient, [d for d in detected if d.sex != Sex.UNKNOWN])

    @property
    def patient_sex(self) -> Sex:
        return Sex(self.patient.sex)

    @property
    def germline(self) -> list[SampleDetectedSex]:
        """ A tumour that has lost chrY can honestly differ from the patient's germline, so somatic samples are
            left out of the comparison """
        return [s for s in self.samples if not s.somatic]

    @property
    def samples_disagree(self) -> bool:
        return len({s.sex for s in self.germline}) > 1

    @property
    def record_disagrees(self) -> bool:
        return self.patient_sex != Sex.UNKNOWN and any(s.sex != self.patient_sex for s in self.germline)

    @property
    def has_disagreement(self) -> bool:
        return self.samples_disagree or self.record_disagrees

    @property
    def somatic_differing(self) -> list[SampleDetectedSex]:
        """ Somatic samples whose sex differs from the record or the germline samples - information, not a warning """
        expected = {s.sex for s in self.germline}
        if self.patient_sex != Sex.UNKNOWN:
            expected.add(self.patient_sex)
        return [s for s in self.samples if s.somatic and expected and s.sex not in expected]

    @property
    def sex_karyotype_findings(self) -> list[SampleDetectedSex]:
        """ XXY, X0 etc - "male" / "female" alone would hide them """
        return [s for s in self.samples if s.sex_karyotype]

    @property
    def has_message(self) -> bool:
        return bool(self.has_disagreement or self.sex_karyotype_findings or self.somatic_differing)
