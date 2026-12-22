""" Patient template tags: patient_sex_check, the patient-wide detected sex warning (patients/patient_sex_check.py) """
from typing import Optional

from django.template import Library

from patients.models.models_patient import Patient
from patients.patient_sex_check import PatientSexCheck

register = Library()


@register.inclusion_tag("patients/tags/patient_sex_check.html", takes_context=True)
def patient_sex_check(context, patient: Optional[Patient], show_agreement: bool = False):
    """ Warns when the patient's samples disagree on detected sex, with each other or the patient record, and
        lists sex karyotypes other than XX / XY. show_agreement says so in a line when nothing disagrees """
    check = PatientSexCheck.for_patient(context.request.user, patient) if patient else None
    return {"check": check, "show_agreement": show_agreement}
