from django.db import migrations

from manual.operations.manual_operations import ManualOperation


def _test_has_merges_refused_for_clingen(apps):
    """ The refused merges one_off_retry_refused_allele_merges retries """
    AlleleMergeLog = apps.get_model("snpdb", "AlleleMergeLog")
    return AlleleMergeLog.objects.filter(success=False, message__contains="both have ClinGen Alleles").exists()


class Migration(migrations.Migration):

    dependencies = [
        ('manual', '0001_initial'),
        ('snpdb', '0010_sequence_length_index'),
    ]

    operations = [
        ManualOperation.operation_manage(["one_off_retry_refused_allele_merges"],
                                         test=_test_has_merges_refused_for_clingen),
    ]
