from functools import partial

from django.db import migrations

from snpdb.genome.reference_contigs import GRCH38_P14, add_patch_release_contigs


def _add_grch38_p14_contigs(apps, _schema_editor):
    add_patch_release_contigs(partial(apps.get_model, "snpdb"), "GRCh38", GRCH38_P14)


class Migration(migrations.Migration):

    dependencies = [
        ('snpdb', '0022_vcf_replaced_by'),
    ]

    operations = [
        migrations.RunPython(_add_grch38_p14_contigs, migrations.RunPython.noop),
    ]
