""" Setting up an EnrichmentKit from the web or API (#3005): uploading its GeneTable as canonical transcripts
    (and optionally its gene list), and the coverage reloads a change of canonical transcripts needs.

    Entry points: upload_gene_table (seqauto/views.py:view_enrichment_kit, seqauto/views_rest.py:EnrichmentKitViewSet)
    and reload_coverage_for_canonical_transcripts (called by whatever saves a kit's settings) """

import os
from dataclasses import dataclass
from typing import Optional

from django.conf import settings
from django.db import transaction

from genes.canonical_transcripts.create_canonical_transcripts import import_gene_table
from genes.gene_matching import GeneSymbolMatcher
from genes.models import CanonicalTranscriptCollection, GeneCoverageCollection, GeneList
from genes.tasks.gene_coverage_tasks import reload_gene_coverage_collection
from library.guardian_utils import add_public_group_read_permission
from seqauto.models.models_seqauto import get_seqauto_user
from seqauto.models.models_sequencing import EnrichmentKit
from snpdb.enums import DataState, ImportStatus
from snpdb.models import GenomeBuild


@dataclass
class GeneTableUpload:
    canonical_transcript_collection: CanonicalTranscriptCollection
    created: bool  # False when this file had already been imported for the build
    gene_list: Optional[GeneList]
    num_coverage_reloads: int

    def as_dict(self) -> dict:
        return {
            "canonical_transcript_collection": {
                "pk": self.canonical_transcript_collection.pk,
                "created": self.created,
                "matched": self.canonical_transcript_collection.get_match_counts().as_dict(),
            },
            "gene_list": self.gene_list.pk if self.gene_list else None,
            "coverage_reloads": self.num_coverage_reloads,
        }


def create_gene_list_from_canonical_transcripts(enrichment_kit: EnrichmentKit,
                                                collection: CanonicalTranscriptCollection) -> GeneList:
    """ Owned by the seqauto user and readable by everyone, as the kit is. Locked, as it is the GeneTable's genes """
    gene_list = GeneList.objects.create(name=f"{enrichment_kit} genes", user=get_seqauto_user())
    gene_symbols = collection.canonicaltranscript_set.order_by("pk").values_list("original_gene_symbol", flat=True)
    GeneSymbolMatcher().create_gene_list_gene_symbols(gene_list, list(dict.fromkeys(gene_symbols)))
    gene_list.import_status = ImportStatus.SUCCESS
    gene_list.locked = True
    gene_list.save()
    add_public_group_read_permission(gene_list)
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


def upload_gene_table(enrichment_kit: EnrichmentKit, genome_build: GenomeBuild, data: bytes, filename: str,
                      create_gene_list: Optional[bool] = None) -> GeneTableUpload:
    """ Imports a GeneTable and makes it the kit's canonical transcripts. create_gene_list also sets the kit's
        gene list from the table's genes - default: when the kit has no gene list.
        Raises ValueError if the file isn't a GeneTable """
    if create_gene_list is None:
        create_gene_list = enrichment_kit.gene_list is None

    collection, created = import_gene_table(genome_build, data, filename)
    with transaction.atomic():
        gene_list = None
        if create_gene_list:
            gene_list = create_gene_list_from_canonical_transcripts(enrichment_kit, collection)
            enrichment_kit.gene_list = gene_list
        old_collection_id = enrichment_kit.canonical_transcript_collection_id
        enrichment_kit.canonical_transcript_collection = collection
        enrichment_kit.save()
        num_coverage_reloads = reload_coverage_for_canonical_transcripts(enrichment_kit, old_collection_id)
    return GeneTableUpload(canonical_transcript_collection=collection, created=created, gene_list=gene_list,
                           num_coverage_reloads=num_coverage_reloads)
