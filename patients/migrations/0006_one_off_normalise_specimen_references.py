from django.db import migrations

from manual.operations.manual_operations import ManualOperation
from patients.external_references import normalize_specimen_reference


def _test_has_unnormalised_references(apps):
    """ Specimen / Extraction rows saved before PATIENT_SPECIMEN_REFERENCE_NORMALIZER was set
        (only deployments that set it have any) """
    for model_name in ("Specimen", "Extraction"):
        model = apps.get_model("patients", model_name)
        qs = model.objects.exclude(reference_id__isnull=True).exclude(reference_id__regex=r"^\s*$")
        for reference_id in qs.values_list("reference_id", flat=True):
            if normalize_specimen_reference(reference_id) != reference_id:
                return True
    return False


class Migration(migrations.Migration):

    dependencies = [
        ('manual', '0001_initial'),
        ('patients', '0005_patient_has_code_or_last_name'),
    ]

    operations = [
        ManualOperation.operation_manage(["one_off_normalise_specimen_references"],
                                         test=_test_has_unnormalised_references),
    ]
