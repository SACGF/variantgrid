""" A whole-chromosome variant is never given to VEP, so its skipped reason is ALWAYS_TOO_LONG rather than TOO_LONG
    (#2940). Whole-chromosome variants are one per chromosome and direction, so this touches few rows. """

from django.db import migrations, models

# library.genomics.vcf_enums.WHOLE_CHROMOSOME_ALTS, as literals so the migration stays independent of the enum
WHOLE_CHROMOSOME_ALTS = ("<DUP:CHROM>", "<DEL:CHROM>", "<CNV:CHROM>")
TOO_LONG = "l"
ALWAYS_TOO_LONG = "a"


def _whole_chromosome_rows(apps, reason):
    Sequence = apps.get_model("snpdb", "Sequence")
    Variant = apps.get_model("snpdb", "Variant")
    VariantAnnotation = apps.get_model("annotation", "VariantAnnotation")
    alts = Sequence.objects.filter(seq__in=WHOLE_CHROMOSOME_ALTS)
    variant_ids = Variant.objects.filter(alt__in=alts).values_list("pk", flat=True)
    return VariantAnnotation.objects.filter(variant_id__in=list(variant_ids), vep_skipped_reason=reason)


def whole_chromosome_always_too_long(apps, _schema_editor):
    _whole_chromosome_rows(apps, TOO_LONG).update(vep_skipped_reason=ALWAYS_TOO_LONG)


def whole_chromosome_too_long(apps, _schema_editor):
    _whole_chromosome_rows(apps, ALWAYS_TOO_LONG).update(vep_skipped_reason=TOO_LONG)


class Migration(migrations.Migration):

    dependencies = [
        ('annotation', '0021_annotsv_fork'),
        ('snpdb', '0001_initial'),
    ]

    operations = [
        migrations.AlterField(
            model_name='variantannotation',
            name='vep_skipped_reason',
            field=models.CharField(blank=True, choices=[('c', 'Unknown Contig'), ('i', 'Incomplete'), ('u', 'Unknown'), ('l', 'Too Long'), ('a', 'Always Too Long')], max_length=1, null=True),
        ),
        migrations.RunPython(whole_chromosome_always_too_long, whole_chromosome_too_long),
    ]
