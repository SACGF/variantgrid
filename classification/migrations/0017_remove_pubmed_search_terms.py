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


def _check_no_content_and_delete_evidence_key(apps, _schema_editor):
    """ #2570 - nothing has written this key since 2020, so stop rather than retire one that holds data """
    attributes = {f"pst_{attr}": KT(f"evidence__{PUBMED_SEARCH_TERMS}__{attr}") for attr in ("value", "note", "explain")}
    has_content_q = reduce(or_, (Q(**{f"{alias}__gt": ""}) for alias in attributes))
    with_content_qs = _classifications_with_key(apps).alias(**attributes).filter(has_content_q)
    if with_content := list(with_content_qs.values_list("pk", flat=True)[:20]):
        raise ValueError(f"Classifications (first pks: {with_content}) have a '{PUBMED_SEARCH_TERMS}' value, note "
                         "or explain - decide what to do with them before retiring the evidence key")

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
        migrations.RunPython(_check_no_content_and_delete_evidence_key, reverse_code=migrations.RunPython.noop),
        ManualOperation.operation_manage(["one_off_remove_pubmed_search_terms"],
                                         test=_test_classifications_with_key),
    ]
