from django.db import migrations

from manual.operations.manual_operations import ManualOperation


def _test_has_common_filters(apps):
    """ Created by the first VCF import, so a deployment without VCFs has none """
    return apps.get_model("snpdb", "CohortGenotypeCommonFilterVersion").objects.exists()


class Migration(migrations.Migration):

    dependencies = [
        ('manual', '0001_initial'),
        ('snpdb', '0026_one_off_move_clinvar_pathogenic_to_uncommon'),
    ]

    operations = [
        ManualOperation.operation_manage(["one_off_move_variants_classified_during_import"],
                                         test=_test_has_common_filters),
    ]
