from django.db import migrations, models


def _existing_nodes_dont_keep_clinvar(apps, _schema_editor):
    """ Nodes from before the option (#2814) return what they always have - templates' snapshot nodes included """
    PopulationNode = apps.get_model("analysis", "PopulationNode")
    PopulationNode.objects.update(keep_clinvar_pathogenic=False)


class Migration(migrations.Migration):

    dependencies = [
        ('analysis', '0026_variant_tags_link_alleles_after_clingen_outage'),
    ]

    operations = [
        migrations.AddField(
            model_name='populationnode',
            name='keep_clinvar_pathogenic',
            field=models.BooleanField(default=True),
        ),
        migrations.AddField(
            model_name='populationnodepreset',
            name='keep_clinvar_pathogenic',
            field=models.BooleanField(default=True),
        ),
        migrations.RunPython(_existing_nodes_dont_keep_clinvar, migrations.RunPython.noop),
    ]
