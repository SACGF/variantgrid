from django.db import migrations, models

from manual.operations.manual_operations import ManualOperation


def _delete_combined_counts(apps, _schema_editor):
    """ pathogenic / benign included the likely levels, so are recounted """
    apps.get_model("annotation", "ClinVarGeneCount").objects.all().delete()


def _test_has_clinvar_versions(apps):
    return apps.get_model("annotation", "ClinVarVersion").objects.exists()


class Migration(migrations.Migration):

    dependencies = [
        ('annotation', '0024_clinvar_gene_count'),
        ('manual', '0001_initial'),
    ]

    operations = [
        migrations.RunPython(_delete_combined_counts, _delete_combined_counts, elidable=True),
        migrations.AddField(
            model_name='clinvargenecount',
            name='likely_benign',
            field=models.IntegerField(default=0),
        ),
        migrations.AddField(
            model_name='clinvargenecount',
            name='likely_pathogenic',
            field=models.IntegerField(default=0),
        ),
        migrations.AddField(
            model_name='clinvargenecount',
            name='conflicting',
            field=models.IntegerField(default=0),
        ),
        ManualOperation.operation_manage(["calculate_clinvar_gene_counts"], test=_test_has_clinvar_versions),
    ]
