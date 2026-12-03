import logging
import time
from collections import Counter

import ijson
from django.core.management.base import BaseCommand
from django.db.models.functions import Upper

from genes.enums import AnnotationConsortium, GeneSymbolAliasSource
from genes.models import (
    HGNC,
    CdotDataVersion,
    Gene,
    GeneAnnotationImport,
    GeneSymbol,
    GeneSymbolAlias,
    GeneVersion,
    Transcript,
    TranscriptVersion,
)
from genes.transcript_parts import get_cdot_transcript_id_and_version
from library.utils import invert_dict
from library.utils.file_utils import open_handle_gzip
from snpdb.models.models_genome import GenomeBuild


def is_on_known_contig(genome_build: GenomeBuild, build_data: dict) -> bool:
    """ cdot's historical GFFs align a few RefSeq transcripts only to contigs no current assembly report has
        (patches GRCh37.p13 retired). Nothing can map onto them, so they are skipped rather than added (#2937) """
    return build_data["contig"] in genome_build.chrom_contig_mappings


class GeneAnnotationImportManager:
    def __init__(self):
        self.import_source_by_url = {}
        for import_source in GeneAnnotationImport.objects.all():
            self.import_source_by_url[import_source.url] = import_source

    def get_import_source_by_url(self, url):
        """ Used when it is required that it be there - throws error if missing """
        return self.import_source_by_url[url]

    def get_or_create_import_source_by_url(self, genome_build, annotation_consortium, url):
        import_source = self.import_source_by_url.get(url)
        if not import_source:
            import_source = GeneAnnotationImport.objects.create(annotation_consortium=annotation_consortium,
                                                                genome_build=genome_build,
                                                                url=url)
            self.import_source_by_url[url] = import_source
        return import_source


class Command(BaseCommand):
    """
        Insert the gene/transcript versions from a cdot JSON.gz file.

        RefSeq gene summaries and NCBI gene symbol aliases also come from here: cdot takes them from
        NCBI Entrez gene esummary (#2431)

        To create a GeneAnnotationRelease (which links the versions from a single GFF/GTF so they
        match a VEP build) use 'import_cdot_gene_annotation_release'.

        This makes use of files produced by a spin-off project: cdot
        @see https://github.com/SACGF/cdot
    """
    category = "import"
    BATCH_SIZE = 2000

    def add_arguments(self, parser):
        consortia = [ac[1] for ac in AnnotationConsortium.choices]
        builds = [gb.name for gb in GenomeBuild.builds_with_annotation()]

        parser.add_argument('--genome-build', choices=builds, required=True)
        parser.add_argument('--annotation-consortium', choices=consortia, required=True)
        parser.add_argument('--json-file', required=True,
                            help='cdot JSON.gz')
        parser.add_argument('--clear-obsolete', action='store_true', help='Clear old transcripts')

    def handle(self, *args, **options):
        build_name = options["genome_build"]
        annotation_consortium_name = options["annotation_consortium"]
        genome_build = GenomeBuild.get_name_or_alias(build_name)
        ac_dict = invert_dict(dict(AnnotationConsortium.choices))
        annotation_consortium = ac_dict[annotation_consortium_name]

        # Stream the file (genes then transcripts) so we never hold the whole thing in RAM
        with open_handle_gzip(options["json_file"], "rb") as f:
            cdot_version = self.read_cdot_version(f)
            if cdot_version is None:
                raise ValueError("JSON does not contain 'cdot_version' key")
            print(f"JSON uses cdot version {cdot_version}")
            cdot_data_version = self.import_cdot_data_file(genome_build, annotation_consortium, f, cdot_version)

        if options["clear_obsolete"]:
            # These were really old json format (before cdot schema change)
            print("Clearing old Transcript Versions")
            tv_qs = TranscriptVersion.objects.filter(transcript__annotation_consortium=annotation_consortium,
                                                     genome_build=genome_build)
            ret = tv_qs.filter(data__genome_builds__isnull=True).delete()
            print(f"Deleted: {ret}")
            cdot_data_version.update_transcript_stats()

    # How many transcript versions to hold in memory before flushing to the DB. Bounds peak RAM
    # when importing large streamed files (see import_cdot_data_file).
    CDOT_CHUNK_SIZE = 10000
    TRANSCRIPT_VERSION_COMPARE_FIELDS = ["gene_version_id", "import_source_id", "biotype", "contig_id", "data",
                                         *TranscriptVersion.SPAN_FIELDS]

    @classmethod
    def read_cdot_version(cls, file_obj) -> str:
        """ Stream just the top-level 'cdot_version' scalar out of a cdot JSON(.gz) file handle
            (opened in binary mode) without loading the whole file. """
        file_obj.seek(0)
        for value in ijson.items(file_obj, "cdot_version"):
            return value
        return None

    @classmethod
    def import_cdot_data(cls, genome_build: GenomeBuild, annotation_consortium, cdot_data: dict, cdot_version):
        """ Import from an already loaded cdot dict. For large files prefer import_cdot_data_file,
            which streams from disk to keep memory down. """
        cls._import_cdot_data(genome_build, annotation_consortium, cdot_version,
                              genes_iter=lambda: iter(cdot_data["genes"].items()),
                              transcripts_iter=lambda: iter(cdot_data["transcripts"].items()))

    @classmethod
    def import_cdot_data_file(cls, genome_build: GenomeBuild, annotation_consortium, file_obj,
                              cdot_version) -> CdotDataVersion:
        """ Stream genes/transcripts out of a seekable cdot JSON(.gz) file handle (binary mode) via
            ijson so we never hold the whole file in RAM. Genes are read first (transcripts link to
            them), then we seek back to the start and stream the transcripts. """
        def genes_iter():
            file_obj.seek(0)
            return ijson.kvitems(file_obj, "genes", use_float=True)

        def transcripts_iter():
            file_obj.seek(0)
            return ijson.kvitems(file_obj, "transcripts", use_float=True)

        cls._import_cdot_data(genome_build, annotation_consortium, cdot_version, genes_iter, transcripts_iter)
        cdot_data_version, _ = CdotDataVersion.objects.update_or_create(genome_build=genome_build,
                                                                        annotation_consortium=annotation_consortium,
                                                                        defaults={"cdot_version": cdot_version})
        cdot_data_version.update_transcript_stats()
        return cdot_data_version

    @classmethod
    def _import_cdot_data(cls, genome_build: GenomeBuild, annotation_consortium, cdot_version,
                          genes_iter, transcripts_iter):
        logging.info("Importing %s/%s", genome_build, annotation_consortium)

        start = time.time()
        known_uc_gene_symbols = set(GeneSymbol.objects.annotate(uc_symbol=Upper("symbol")).values_list("uc_symbol", flat=True))
        genes_qs = Gene.objects.filter(annotation_consortium=annotation_consortium)
        summary_by_gene_id = dict(genes_qs.values_list("identifier", "summary"))
        known_genes_ids = set(summary_by_gene_id)
        transcripts_qs = Transcript.objects.filter(annotation_consortium=annotation_consortium)
        known_transcript_ids = set(transcripts_qs.values_list("identifier", flat=True))
        hgnc_ids = set(HGNC.objects.all().values_list("pk", flat=True))
        gene_version_ids_by_accession = GeneVersion.id_by_accession(genome_build=genome_build,
                                                                    annotation_consortium=annotation_consortium)
        transcript_version_ids_by_accession = TranscriptVersion.id_by_accession(genome_build=genome_build,
                                                                                annotation_consortium=annotation_consortium)

        ga_import_manager = GeneAnnotationImportManager()
        end = time.time()
        logging.info("Took %d secs to load annotation", int(end - start))

        new_gene_symbols = set()
        new_genes = []
        modified_gene_summaries = []
        aliases_by_symbol = {}
        new_gene_versions = []
        modified_gene_versions = []

        def fix_accession(_gene_accession: str) -> str:
            if _gene_accession.startswith("_"):  # Fake UTA
                # If there's only 1 - we can use that
                # otherwise rename slightly to w/ Gene.FAKE_GENE_ID_PREFIX
                _gene_accession = Gene.FAKE_GENE_ID_PREFIX + _gene_accession[1:]
            return _gene_accession

        for gene_accession, gv_data in genes_iter():
            gene_accession = fix_accession(gene_accession)
            if gene_accession == Gene.FAKE_GENE_ID_PREFIX:
                logging.warning("Skipping gene with neither accession nor symbol: %s", gv_data)
                continue
            gene_id, version = GeneVersion.get_gene_id_and_version(gene_accession)
            if version is None:
                version = 0  # RefSeq genes have no version, store as 0

            gene_summary = gv_data.get("summary") or None
            if gene_id not in known_genes_ids:
                new_genes.append(Gene(identifier=gene_id, annotation_consortium=annotation_consortium,
                                      summary=gene_summary))
                known_genes_ids.add(gene_id)
            elif gene_summary and gene_summary != summary_by_gene_id[gene_id]:
                modified_gene_summaries.append(Gene(identifier=gene_id, summary=gene_summary))
                summary_by_gene_id[gene_id] = gene_summary

            if symbol := gv_data["gene_symbol"]:
                uc_symbol = symbol.upper()
                if uc_symbol not in known_uc_gene_symbols:
                    new_gene_symbols.add(symbol)
                    known_uc_gene_symbols.add(uc_symbol)
                if aliases := gv_data.get("aliases"):
                    aliases_by_symbol.setdefault(symbol, set()).update(a.strip() for a in aliases.split(",") if a.strip())

            hgnc_id = None  # Foreign Key - only set if we have it (ie not withdrawn)
            if hgnc_identifier := gv_data.get("hgnc"):
                hgnc_identifier = int(hgnc_identifier)
                if hgnc_identifier in hgnc_ids:
                    hgnc_id = hgnc_identifier

            biotype = cls.get_biotype(gv_data)
            import_source = ga_import_manager.get_or_create_import_source_by_url(genome_build, annotation_consortium, gv_data["url"])
            gene_version = GeneVersion(gene_id=gene_id,
                                       version=version,
                                       gene_symbol_id=symbol or None,
                                       hgnc_identifier=hgnc_identifier,
                                       hgnc_id=hgnc_id,
                                       description=gv_data.get("description"),
                                       biotype=biotype,
                                       genome_build=genome_build,
                                       import_source=import_source)

            if pk := gene_version_ids_by_accession.get(gene_accession):
                gene_version.pk = pk
                modified_gene_versions.append(gene_version)
            else:
                new_gene_versions.append(gene_version)

        if new_gene_symbols:
            logging.info("Creating %d new gene symbols", len(new_gene_symbols))
            GeneSymbol.objects.bulk_create([GeneSymbol(symbol=symbol) for symbol in new_gene_symbols],
                                           batch_size=cls.BATCH_SIZE)

        if new_genes:
            logging.info("Creating %d new genes", len(new_genes))
            Gene.objects.bulk_create(new_genes, batch_size=cls.BATCH_SIZE)
        del new_genes

        if modified_gene_summaries:
            logging.info("Updating %d gene summaries", len(modified_gene_summaries))
            Gene.objects.bulk_update(modified_gene_summaries, ["summary"], batch_size=cls.BATCH_SIZE)
        del modified_gene_summaries, summary_by_gene_id

        if annotation_consortium == AnnotationConsortium.REFSEQ:
            cls._add_ncbi_gene_symbol_aliases(aliases_by_symbol, known_uc_gene_symbols)
        del aliases_by_symbol

        if new_gene_versions:
            logging.info("Creating %d new gene versions", len(new_gene_versions))
            GeneVersion.objects.bulk_create(new_gene_versions, batch_size=cls.BATCH_SIZE)
            # Update with newly inserted records - so that we have a PK to use below
            gene_version_ids_by_accession.update({gv.accession: gv.pk for gv in new_gene_versions})
        del new_gene_versions

        # Could potentially be duplicate gene versions (diff transcript versions from diff GFFs w/same GeneVersion)
        if modified_gene_versions:
            logging.info("Updating %d gene versions", len(modified_gene_versions))
            gv_fields = ["gene_symbol_id", "hgnc_identifier", "hgnc_id", "description", "biotype", "import_source"]
            GeneVersion.objects.bulk_update(modified_gene_versions,
                                            gv_fields,
                                            batch_size=cls.BATCH_SIZE)
        del modified_gene_versions

        new_transcript_ids = set()
        new_transcript_versions = []
        existing_transcript_versions = []
        totals = {"new_transcripts": 0, "new_transcript_versions": 0,
                  "existing_transcript_versions": 0, "modified_transcript_versions": 0}

        def flush_transcripts():
            """ Write the pending batch to the DB and free it - keeps peak memory bounded when
                streaming a large file (rather than holding every transcript version at once) """
            if new_transcript_ids:
                new_transcripts = [Transcript(identifier=t_id, annotation_consortium=annotation_consortium)
                                   for t_id in new_transcript_ids]
                Transcript.objects.bulk_create(new_transcripts, batch_size=cls.BATCH_SIZE)
                known_transcript_ids.update(new_transcript_ids)
                totals["new_transcripts"] += len(new_transcript_ids)
                new_transcript_ids.clear()

            # No need to update known after insert as there won't be duplicate transcript versions in the merged data
            if new_transcript_versions:
                TranscriptVersion.objects.bulk_create(new_transcript_versions, batch_size=cls.BATCH_SIZE)
                totals["new_transcript_versions"] += len(new_transcript_versions)
                new_transcript_versions.clear()

            if existing_transcript_versions:
                totals["existing_transcript_versions"] += len(existing_transcript_versions)
                totals["modified_transcript_versions"] += cls._update_changed_transcript_versions(existing_transcript_versions)
                existing_transcript_versions.clear()

        unknown_contig_transcripts = Counter()
        for transcript_accession, tv_data in transcripts_iter():
            transcript_id, version = get_cdot_transcript_id_and_version(transcript_accession)
            if version is None:
                logging.info("Warning: Skipping transcript accession '%s' w/o version", transcript_accession)
                continue

            build_data = tv_data["genome_builds"][genome_build.name]  # Should always be there as single build file
            if not is_on_known_contig(genome_build, build_data):
                unknown_contig_transcripts[build_data["contig"]] += 1
                continue

            if transcript_id not in known_transcript_ids:
                new_transcript_ids.add(transcript_id)

            gene_accession = fix_accession(tv_data.pop("gene_version"))
            gene_version_id = gene_version_ids_by_accession[gene_accession]
            import_source = ga_import_manager.get_or_create_import_source_by_url(genome_build, annotation_consortium,
                                                                                 build_data["url"])
            contig = genome_build.chrom_contig_mappings[build_data["contig"]]
            biotype = cls.get_biotype(tv_data)
            transcript_version = TranscriptVersion(transcript_id=transcript_id,
                                                   version=version,
                                                   gene_version_id=gene_version_id,
                                                   genome_build=genome_build,
                                                   contig=contig,
                                                   import_source=import_source,
                                                   biotype=biotype,
                                                   data=tv_data,
                                                   modified_cdot_version=cdot_version)
            transcript_version.set_span_from_data()  # bulk_create/bulk_update don't call save()
            # Keyed 'transcript_id.version' - a cdot fake transcript's accession has no version to match on
            if pk := transcript_version_ids_by_accession.get(f"{transcript_id}.{version}"):
                transcript_version.pk = pk
                existing_transcript_versions.append(transcript_version)
            else:
                new_transcript_versions.append(transcript_version)

            if len(new_transcript_versions) + len(existing_transcript_versions) >= cls.CDOT_CHUNK_SIZE:
                flush_transcripts()

        flush_transcripts()  # Final partial batch
        if unknown_contig_transcripts:
            logging.warning("Skipped %d transcripts on %d contigs not in %s (eg %s)",
                            unknown_contig_transcripts.total(), len(unknown_contig_transcripts), genome_build,
                            ", ".join(c for c, _ in unknown_contig_transcripts.most_common(3)))
        logging.info("Created %d new transcripts, created %d transcript versions, "
                     "updated %d of %d existing transcript versions (the rest were unchanged)",
                     totals["new_transcripts"], totals["new_transcript_versions"],
                     totals["modified_transcript_versions"], totals["existing_transcript_versions"])

    @classmethod
    def _add_ncbi_gene_symbol_aliases(cls, aliases_by_symbol: dict[str, set[str]], known_uc_gene_symbols: set[str]):
        """ Add the NCBI aliases of each symbol in the file. An alias that is a gene symbol, or already comes from
            another source (eg HGNC), is skipped.
            Aliases are only ever added, never deleted - one NCBI no longer lists stays, as people and historical
            records may still use it, and deleting it would cascade to the GeneListGeneSymbol rows matched through it """
        other_source_qs = GeneSymbolAlias.objects.exclude(source=GeneSymbolAliasSource.NCBI)
        other_source_uc_aliases = set(other_source_qs.annotate(uc_alias=Upper("alias")).values_list("uc_alias", flat=True))
        skip_uc_aliases = known_uc_gene_symbols | other_source_uc_aliases
        ncbi_qs = GeneSymbolAlias.objects.filter(source=GeneSymbolAliasSource.NCBI, gene_symbol__in=aliases_by_symbol)
        stored_aliases = {(alias.upper(), symbol.upper()) for alias, symbol in ncbi_qs.values_list("alias", "gene_symbol_id")}

        new_aliases = {}
        for symbol, aliases in aliases_by_symbol.items():
            for alias in aliases:
                key = (alias.upper(), symbol.upper())
                if alias.upper() not in skip_uc_aliases and key not in stored_aliases:
                    new_aliases[key] = GeneSymbolAlias(alias=alias, gene_symbol_id=symbol, source=GeneSymbolAliasSource.NCBI)
        GeneSymbolAlias.objects.bulk_create(new_aliases.values(), batch_size=cls.BATCH_SIZE, ignore_conflicts=True)
        logging.info("Created %d NCBI gene symbol aliases", len(new_aliases))

    @classmethod
    def _update_changed_transcript_versions(cls, transcript_versions: list[TranscriptVersion]) -> int:
        """ Only write the TranscriptVersions whose values differ from what's stored, so a changed row's
            modified_cdot_version moves to the release being imported and the rest keep theirs.
            Returns the number of rows changed """
        fields = cls.TRANSCRIPT_VERSION_COMPARE_FIELDS
        tv_qs = TranscriptVersion.objects.filter(pk__in=[tv.pk for tv in transcript_versions])
        stored_by_pk = {values[0]: values[1:] for values in tv_qs.values_list("pk", *fields)}
        changed = [tv for tv in transcript_versions
                   if stored_by_pk[tv.pk] != tuple(getattr(tv, f) for f in fields)]
        TranscriptVersion.objects.bulk_update(changed, [*fields, "modified_cdot_version"], batch_size=cls.BATCH_SIZE)
        return len(changed)

    @staticmethod
    def get_biotype(data):
        biotype = None
        if biotype_raw := data.get("biotype"):
            if isinstance(biotype_raw, list):
                biotype = ", ".join(sorted(biotype_raw))
            elif isinstance(biotype_raw, str):
                biotype = biotype_raw
            else:
                raise ValueError(f"Gene biotype '{biotype_raw}' of unknown type ({type(biotype_raw)})")
        return biotype
