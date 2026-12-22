from django.db import migrations

from manual.operations.manual_operations import ManualOperation


def _test_has_custom_cohort_genotypes(apps):
    CohortGenotypeCollection = apps.get_model("snpdb", "CohortGenotypeCollection")
    return CohortGenotypeCollection.objects.filter(cohort__vcf__isnull=True,
                                                   cohort__parent_cohort__isnull=True).exists()


class Migration(migrations.Migration):

    dependencies = [
        ('manual', '0001_initial'),
        ('snpdb', '0027_one_off_move_variants_classified_during_import'),
    ]

    operations = [
        ManualOperation.operation_manage(["one_off_rebuild_custom_cohorts"], test=_test_has_custom_cohort_genotypes),
    ]
