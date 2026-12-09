from django.db import migrations

from manual.operations.manual_operations import ManualOperation


def _test_has_variant_annotation_versions(apps):
    return apps.get_model("annotation", "VariantAnnotationVersion").objects.exists()


class Migration(migrations.Migration):

    dependencies = [
        ('annotation', '0022_vep_skipped_reason_always_too_long'),
        ('manual', '0001_initial'),
    ]

    operations = [
        ManualOperation.operation_manage(["one_off_null_hgvs_messages"],
                                         test=_test_has_variant_annotation_versions),
    ]
