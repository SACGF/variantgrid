""" Imports a GeneTable - the TSV of genes and the transcript to use for each (#gene, ChosenTranscript,
    CanonicalTranscript, AllTranscripts) - as a CanonicalTranscriptCollection.

    A collection is identified by the file's contents: importing a file the user can already read a collection
    of returns that collection, and a changed file makes a new one, leaving the old one for the kits and analyses
    that use it.

    Entry point: import_gene_table (an uploaded GeneTable in upload/tasks/import_gene_table_task.py, and the
    import_canonical_transcript command) """

import hashlib
import io
from typing import Optional

import pandas as pd
from django.contrib.auth.models import User
from django.db import transaction

from genes.enums import AnnotationConsortium
from genes.gene_matching import GeneSymbolMatcher
from genes.models import CanonicalTranscript, CanonicalTranscriptCollection, TranscriptVersion
from library.utils.file_utils import open_handle_gzip
from snpdb.models import GenomeBuild

GENE_SYMBOL_COLUMN = "#gene"
# "ChosenTranscript" is an override, if not specified use CanonicalTranscript
CHOSEN_TRANSCRIPT_COLUMN = "ChosenTranscript"
CANONICAL_TRANSCRIPT_COLUMN = "CanonicalTranscript"
GENE_TABLE_COLUMNS = [GENE_SYMBOL_COLUMN, CHOSEN_TRANSCRIPT_COLUMN, CANONICAL_TRANSCRIPT_COLUMN, "AllTranscripts"]


def is_gene_table(filename: str) -> bool:
    """ Whether the file has a GeneTable's header """
    try:
        with open_handle_gzip(filename, "rt") as f:
            header = f.readline()
    except (OSError, UnicodeDecodeError):
        return False
    return header.rstrip("\r\n").split("\t") == GENE_TABLE_COLUMNS


def read_gene_table(data: bytes) -> pd.DataFrame:
    """ Returns a dataframe of gene symbol / transcript, raising ValueError if it isn't a GeneTable """
    df = pd.read_csv(io.BytesIO(data), index_col=None, sep='\t', dtype=str)
    df_columns = list(df.columns)
    if df_columns != GENE_TABLE_COLUMNS:
        raise ValueError(f"GeneTable columns {df_columns} do not match expected: {GENE_TABLE_COLUMNS}")
    df = df[df[GENE_SYMBOL_COLUMN].notna()]
    transcripts = df[CHOSEN_TRANSCRIPT_COLUMN].fillna(df[CANONICAL_TRANSCRIPT_COLUMN]).fillna("")
    return pd.DataFrame({"gene_symbol": df[GENE_SYMBOL_COLUMN], "transcript": transcripts})


def infer_annotation_consortium(transcript_accessions) -> AnnotationConsortium:
    consortia = set()
    for accession in transcript_accessions:
        try:
            consortia.add(AnnotationConsortium.get_from_transcript_accession(accession))
        except ValueError:
            pass
    if len(consortia) != 1:
        found = ", ".join(sorted(ac.label for ac in consortia)) or "none"
        raise ValueError(f"GeneTable transcripts need to be all RefSeq or all Ensembl (found: {found})")
    return consortia.pop()


def import_gene_table(user: User, genome_build: GenomeBuild, data: bytes, filename: str,
                      annotation_consortium: Optional[AnnotationConsortium] = None,
                      gene_matcher: Optional[GeneSymbolMatcher] = None) -> tuple[CanonicalTranscriptCollection, bool]:
    """ Returns (collection, created) - a new collection is user's.
        annotation_consortium is read from the transcript accessions if not given """
    df = read_gene_table(data)
    if annotation_consortium is None:
        annotation_consortium = infer_annotation_consortium(df["transcript"])

    file_sha256sum = hashlib.sha256(data).hexdigest()
    existing = CanonicalTranscriptCollection.objects.filter(genome_build=genome_build,
                                                            annotation_consortium=annotation_consortium,
                                                            file_sha256sum=file_sha256sum).order_by("pk").first()
    if existing:
        return existing, False

    if gene_matcher is None:
        gene_matcher = GeneSymbolMatcher()
    gene_matcher.resolve_names(df["gene_symbol"])
    transcript_ids = {TranscriptVersion.get_transcript_id_and_version(t)[0] for t in df["transcript"] if t}
    transcript_versions_by_id = TranscriptVersion.transcript_versions_by_id(genome_build, annotation_consortium,
                                                                            transcript_ids=transcript_ids)

    with transaction.atomic():
        collection = CanonicalTranscriptCollection.objects.create(user=user,
                                                                  filename=filename,
                                                                  description="",
                                                                  genome_build=genome_build,
                                                                  annotation_consortium=annotation_consortium,
                                                                  file_sha256sum=file_sha256sum)
        canonical_transcript_list = []
        for original_gene_symbol, original_transcript in df.itertuples(index=False):
            transcript = None
            transcript_version_id = None
            transcript_id, version = TranscriptVersion.get_transcript_id_and_version(original_transcript)
            if transcript_versions := transcript_versions_by_id.get(transcript_id):
                transcript = transcript_id
                transcript_version_id = transcript_versions.get(version)

            canonical_transcript_list.append(
                CanonicalTranscript(collection=collection,
                                    gene_symbol_id=gene_matcher.get_gene_symbol_id(original_gene_symbol),
                                    transcript_id=transcript,
                                    transcript_version_id=transcript_version_id,
                                    original_gene_symbol=original_gene_symbol,
                                    original_transcript=original_transcript))
        CanonicalTranscript.objects.bulk_create(canonical_transcript_list)
    return collection, True
