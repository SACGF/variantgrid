import django.db.models.deletion
from django.conf import settings
from django.db import migrations, models


def _set_seqauto_owner(apps, _schema_editor):
    """ Collections so far came from the import_canonical_transcript command, run for the sequencing pipeline """
    CanonicalTranscriptCollection = apps.get_model("genes", "CanonicalTranscriptCollection")
    if CanonicalTranscriptCollection.objects.exists():
        User = apps.get_model("auth", "User")
        seqauto_user, _ = User.objects.get_or_create(username=settings.SEQAUTO_USER)
        CanonicalTranscriptCollection.objects.update(user=seqauto_user)


class Migration(migrations.Migration):

    dependencies = [
        migrations.swappable_dependency(settings.AUTH_USER_MODEL),
        ('genes', '0007_gene_list_source'),
    ]

    operations = [
        migrations.AddField(
            model_name='canonicaltranscriptcollection',
            name='user',
            field=models.ForeignKey(null=True, on_delete=django.db.models.deletion.CASCADE,
                                    to=settings.AUTH_USER_MODEL),
        ),
        migrations.RunPython(_set_seqauto_owner, migrations.RunPython.noop),
    ]
