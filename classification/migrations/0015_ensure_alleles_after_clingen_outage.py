from django.db import migrations

from manual.operations.manual_operations import ManualOperation


def _test_classification_variants_missing_allele_or_clingen(apps):
    """ ClinGen Allele Registry failures (#2994) left matched records with no allele, or a server error to retry """
    ImportedAlleleInfo = apps.get_model("classification", "ImportedAlleleInfo")
    VariantAllele = apps.get_model("snpdb", "VariantAllele")
    if ImportedAlleleInfo.objects.filter(matched_variant__isnull=False, allele__isnull=True).exists():
        return True
    return VariantAllele.objects.filter(clingen_error__errorType="ServerError",
                                        variant__importedalleleinfo__isnull=False).exists()


class Migration(migrations.Migration):

    dependencies = [
        ('classification', '0014_merge_20261208_0959'),
        ('manual', '0001_initial'),
    ]

    operations = [
        ManualOperation.operation_manage(["classification_ensure_alleles_and_liftover"],
                                         test=_test_classification_variants_missing_allele_or_clingen),
    ]
