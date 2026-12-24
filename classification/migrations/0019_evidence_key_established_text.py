from django.db import migrations
from django.db.models import F, Value
from django.db.models.functions import Replace

WRONG = "retrieve_established"
RIGHT = "established"


def _correct_established_text(apps, _schema_editor):
    """ #3105 - a method rename also changed this word in the text the evidence keys were created with """
    EvidenceKey = apps.get_model("classification", "EvidenceKey")
    for field in ("sub_label", "description"):
        EvidenceKey.objects.filter(**{f"{field}__contains": WRONG}).update(
            **{field: Replace(F(field), Value(WRONG), Value(RIGHT))})


class Migration(migrations.Migration):

    dependencies = [
        ("classification", "0018_merge_20261214_1142"),
    ]

    operations = [
        migrations.RunPython(_correct_established_text, reverse_code=migrations.RunPython.noop),
    ]
