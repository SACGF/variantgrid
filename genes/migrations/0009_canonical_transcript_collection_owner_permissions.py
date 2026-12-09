import django.db.models.deletion
from django.conf import settings
from django.db import migrations, models

from manual.operations.manual_operations import ManualOperation


def _test_has_canonical_transcript_collections(apps):
    return apps.get_model("genes", "CanonicalTranscriptCollection").objects.exists()


class Migration(migrations.Migration):

    dependencies = [
        migrations.swappable_dependency(settings.AUTH_USER_MODEL),
        ('manual', '0001_initial'),
        ('genes', '0008_canonicaltranscriptcollection_user'),
    ]

    operations = [
        migrations.AlterField(
            model_name='canonicaltranscriptcollection',
            name='user',
            field=models.ForeignKey(on_delete=django.db.models.deletion.CASCADE, to=settings.AUTH_USER_MODEL),
        ),
        ManualOperation.operation_manage(["assign_owner_permissions", "genes.CanonicalTranscriptCollection"],
                                         test=_test_has_canonical_transcript_collections),
    ]
