from django.db import migrations
from django.db.models import Q

from manual.operations.manual_operations import ManualOperation

HGVS_MESSAGES = ("HGVS not calculated due to length", "Error creating HGVS",
                 "HGVSnotcalculatedduetolength", "ErrorcreatingHGVS")


def _test_classifications_with_hgvs_messages(apps):
    """ Records whose c./g.HGVS evidence holds an annotation message (#3009) """
    Classification = apps.get_model("classification", "Classification")
    return Classification.objects.filter(
        Q(evidence__c_hgvs__value__in=HGVS_MESSAGES) | Q(evidence__g_hgvs__value__in=HGVS_MESSAGES),
        lab__external=False, withdrawn=False).exists()


class Migration(migrations.Migration):

    dependencies = [
        ('classification', '0015_ensure_alleles_after_clingen_outage'),
        ('manual', '0001_initial'),
    ]

    operations = [
        ManualOperation.operation_manage(["one_off_classification_hgvs_messages"],
                                         test=_test_classifications_with_hgvs_messages),
    ]
