""" Patient template tags: patient_sex_check, the patient-wide detected sex warning (patients/patient_sex_check.py)
    and patient_link, a sample's patient for a user who may only have access to the sample """
from typing import Optional

from django.template import Library
from django.utils.html import format_html

from library.guardian_utils import no_access_label
from patients.models.models_patient import Patient
from patients.patient_sex_check import PatientSexCheck

register = Library()


@register.inclusion_tag("patients/tags/patient_sex_check.html", takes_context=True)
def patient_sex_check(context, patient: Optional[Patient], show_agreement: bool = False):
    """ Warns when the patient's samples disagree on detected sex, with each other or the patient record, and
        lists sex karyotypes other than XX / XY. show_agreement says so in a line when nothing disagrees.
        The warning names the patient and their recorded sex, so it is only for users who can view them """
    user = context.request.user
    check = PatientSexCheck.for_patient(user, patient) if patient and patient.can_view(user) else None
    return {"check": check, "show_agreement": show_agreement}


@register.simple_tag(takes_context=True)
def patient_link(context, patient: Optional[Patient]):
    """ Links a sample's patient, or says there is one the user can't open. Nothing if there is no patient """
    if patient is None:
        return ""
    if not patient.can_view(context.request.user):
        return format_html('<span class="text-muted">{}</span>', no_access_label(patient))
    return format_html('<a href="{}">{}</a>', patient.get_absolute_url(), patient)
