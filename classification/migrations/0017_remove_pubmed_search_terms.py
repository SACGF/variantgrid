from functools import reduce
from operator import or_

from django.db import migrations
from django.db.models import Q
from django.db.models.fields.json import KT

from manual.operations.manual_operations import ManualOperation

PUBMED_SEARCH_TERMS = "pubmed_search_terms"


def _classifications_with_key(apps):
    Classification = apps.get_model("classification", "Classification")
    return Classification.objects.filter(evidence__has_key=PUBMED_SEARCH_TERMS)


def _delete_evidence_key(apps, _schema_editor):
    """ #2570 - records with a value, note or explain keep it (as an unregistered key) for someone to fix by hand """
    attributes = {f"pst_{attr}": KT(f"evidence__{PUBMED_SEARCH_TERMS}__{attr}") for attr in ("value", "note", "explain")}
    has_content_q = reduce(or_, (Q(**{f"{alias}__gt": ""}) for alias in attributes))
    with_content_qs = _classifications_with_key(apps).alias(**attributes).filter(has_content_q)
    if with_content := list(with_content_qs.order_by("pk").values_list("pk", flat=True)):
        print(f"\n{len(with_content)} classifications have a '{PUBMED_SEARCH_TERMS}' value, note or explain - these "
              f"are kept and need manual attention: {with_content}")

    EvidenceKey = apps.get_model("classification", "EvidenceKey")
    EvidenceKey.objects.filter(key=PUBMED_SEARCH_TERMS).delete()


def _test_classifications_with_key(apps):
    return _classifications_with_key(apps).exists()


class Migration(migrations.Migration):

    dependencies = [
        ('classification', '0016_classification_hgvs_messages'),
        ('manual', '0001_initial'),
    ]

    operations = [
        migrations.RunPython(_delete_evidence_key, reverse_code=migrations.RunPython.noop),
        ManualOperation.operation_manage(["one_off_remove_pubmed_search_terms"],
                                         test=_test_classifications_with_key),
    ]
