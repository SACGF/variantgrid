""" Setting up an EnrichmentKit from the web or API (#3005): what follows from a change of its canonical transcripts
    (an uploaded GeneTable's CanonicalTranscriptCollection) - a gene list of their genes, and the gene coverage
    reloads.

    Entry points, called by whatever saves a kit's settings (seqauto/forms.py:EnrichmentKitSettingsForm,
    seqauto/serializers/enrichment_kit_serializers.py:EnrichmentKitSettingsSerializer):
    set_gene_list_from_canonical_transcripts and reload_coverage_for_canonical_transcripts """

import os
from typing import Optional

from django.conf import settings
from django.db import transaction

from genes.gene_matching import GeneSymbolMatcher
from genes.models import GeneCoverageCollection, GeneList
from genes.tasks.gene_coverage_tasks import reload_gene_coverage_collection
from library.guardian_utils import add_public_group_read_permission
from seqauto.models.models_seqauto import get_seqauto_user
from seqauto.models.models_sequencing import EnrichmentKit
from snpdb.enums import DataState, ImportStatus


@transaction.atomic
def set_gene_list_from_canonical_transcripts(enrichment_kit: EnrichmentKit) -> GeneList:
    """ Replaces the kit's gene list with a new one of its canonical transcripts' genes. Owned by the seqauto user
        and readable by everyone, as the kit is. Locked, as it is the GeneTable's genes.
        Raises ValueError if the kit has no canonical transcripts """
    collection = enrichment_kit.canonical_transcript_collection
    if collection is None:
        raise ValueError(f"{enrichment_kit} has no canonical transcripts to make a gene list from")

    gene_list = GeneList.objects.create(name=f"{enrichment_kit} genes", user=get_seqauto_user())
    gene_symbols = collection.canonicaltranscript_set.order_by("pk").values_list("original_gene_symbol", flat=True)
    GeneSymbolMatcher().create_gene_list_gene_symbols(gene_list, list(dict.fromkeys(gene_symbols)))
    gene_list.import_status = ImportStatus.SUCCESS
    gene_list.locked = True
    gene_list.save()
    add_public_group_read_permission(gene_list)

    enrichment_kit.gene_list = gene_list
    enrichment_kit.save()
    return gene_list


def reload_coverage_for_canonical_transcripts(enrichment_kit: EnrichmentKit,
                                              old_canonical_transcript_collection_id: Optional[int]) -> int:
    """ Gene coverage keeps the rows for the kit's canonical transcripts as it loads, so when the kit's collection
        changes, its coverage is reloaded from file. Returns the number of reloads queued """
    if not settings.SEQAUTO_QC_GENE_COVERAGE_STORE_CANONICAL:
        return 0
    default_id = settings.GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID
    old_id = old_canonical_transcript_collection_id or default_id
    new_id = enrichment_kit.canonical_transcript_collection_id or default_id
    if old_id == new_id:
        return 0

    qs = GeneCoverageCollection.objects.filter(qcgenecoverage__qc__sequencing_sample__enrichment_kit=enrichment_kit,
                                               data_state=DataState.COMPLETE, data_archived_date__isnull=True)
    # Reloading deletes the coverage before reading the file, so only those whose file is still there
    gene_coverage_collection_ids = [pk for pk, path in qs.values_list("pk", "path") if os.path.exists(path)]

    def queue_reloads():
        for gene_coverage_collection_id in gene_coverage_collection_ids:
            reload_gene_coverage_collection.delay(gene_coverage_collection_id)

    transaction.on_commit(queue_reloads)
    return len(gene_coverage_collection_ids)
