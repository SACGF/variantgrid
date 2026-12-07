from django.db import migrations, models
from django.db.models import Q

from manual.operations.manual_operations import ManualOperation


def _test_groupings_need_rebuild(apps):
    """ Somatic summaries still holding UNKNOWN, or unknown allele origin groupings with a somatic testing context """
    Classification = apps.get_model("classification", "Classification")
    AlleleOriginGrouping = apps.get_model("classification", "AlleleOriginGrouping")
    return Classification.objects.filter(allele_origin_bucket="S", summary__somatic__testing_context_bucket="U").exists() or \
        AlleleOriginGrouping.objects.filter(allele_origin_bucket="U").exclude(testing_context_bucket="U").exists()


def _somatic_unknown_groupings(apps, _schema_editor):
    """ Keeps the existing somatic groupings (and their ids) rather than having the rebuild move their
        classifications into new ones. No SOMATIC_UNKNOWN groupings exist yet, so this can't hit the unique constraint """
    AlleleOriginGrouping = apps.get_model("classification", "AlleleOriginGrouping")
    AlleleOriginGrouping.objects.filter(allele_origin_bucket="S", testing_context_bucket="U").update(testing_context_bucket="Z")


class Migration(migrations.Migration):

    dependencies = [
        ('classification', '0012_add_ekey_molecular_consequence_option'),
    ]

    operations = [
        migrations.AlterField(
            model_name='alleleorigingrouping',
            name='testing_context_bucket',
            field=models.CharField(choices=[('N', 'Non-Cancer Somatic'), ('H', 'Haematology'), ('S', 'Solid Tumour'), ('O', 'Other'), ('Z', 'Somatic Unknown'), ('G', 'Germline'), ('U', 'Unknown')], default='U', max_length=1),
        ),
        migrations.AlterField(
            model_name='overlap',
            name='testing_context_bucket',
            field=models.TextField(blank=True, choices=[('N', 'Non-Cancer Somatic'), ('H', 'Haematology'), ('S', 'Solid Tumour'), ('O', 'Other'), ('Z', 'Somatic Unknown'), ('G', 'Germline'), ('U', 'Unknown')], max_length=1, null=True),
        ),
        migrations.AlterField(
            model_name='overlapcontribution',
            name='testing_context_bucket',
            field=models.TextField(choices=[('N', 'Non-Cancer Somatic'), ('H', 'Haematology'), ('S', 'Solid Tumour'), ('O', 'Other'), ('Z', 'Somatic Unknown'), ('G', 'Germline'), ('U', 'Unknown')]),
        ),
        migrations.RunPython(_somatic_unknown_groupings, reverse_code=migrations.RunPython.noop),
        # Summaries hold the old bucket, and unknown allele origin classifications with a somatic testing context
        # move to the UNKNOWN grouping - their old grouping empties and its overlap contributions go to no value
        ManualOperation.operation_manage(["classification_groupings", "--all"], test=_test_groupings_need_rebuild),
        ManualOperation.operation_manage(["classification_overlaps", "--clean"]),
    ]
