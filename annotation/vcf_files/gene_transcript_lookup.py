"""
The Gene and TranscriptVersion pks behind the gene and transcript IDs VEP reports, which
BulkVEPVCFAnnotationInserter links its rows to (#2963). Entry point: GeneTranscriptLookup.for_annotation_run.
"""
from collections import defaultdict
from collections.abc import Iterable
from typing import Optional

from annotation.models.models_annotation_run import AnnotationRun
from genes.models.models_gene import GeneVersion, TranscriptVersion
from genes.models.models_gene_annotation_release import GeneAnnotationRelease


class GeneTranscriptLookup:
    """ Transcript versions come from the annotation version's gene annotation release, which a run can't start
        without (VariantAnnotationVersion.get_annotation_run_blocker): VEP can only report transcripts in the release
        it ran with (cdot's fake mitochondrial ones included), and the build holds about three times as many on RefSeq. Most runs annotate a handful of variants (a new classification's), so a
        small run looks up only the IDs its records name, as it reaches them - loading even the release reads
        thousands of wide cdot JSON rows, slow with a cold cache. A large run loads the release up front. """
    # Lazy lookup is a query of a few ms per record; preloading a release is under a second warm
    PRELOAD_MIN_RECORDS = 500

    def __init__(self, release: GeneAnnotationRelease, preload: bool = False):
        """ preload: load everything on the first fetch, rather than the IDs asked for """
        self.release = release
        self.preload = preload
        self.gene_ids: set[str] = set()
        self.transcript_versions_by_id: dict[str, dict[int, int]] = defaultdict(dict)
        self.loaded_all = False
        self._looked_up_gene_ids: set[str] = set()
        self._looked_up_transcript_ids: set[str] = set()

    @classmethod
    def for_annotation_run(cls, annotation_run: AnnotationRun) -> 'GeneTranscriptLookup':
        # dump_count is None on a legacy run retried upload-only, which could be any size
        dump_count = annotation_run.dump_count
        preload = dump_count is None or dump_count >= cls.PRELOAD_MIN_RECORDS
        return cls(annotation_run.variant_annotation_version.gene_annotation_release, preload=preload)

    def _transcript_version_qs(self):
        return TranscriptVersion.objects.filter(releasetranscriptversion__release=self.release)

    def _gene_version_qs(self):
        return GeneVersion.objects.filter(genome_build=self.release.genome_build,
                                          gene__annotation_consortium=self.release.annotation_consortium)

    def _add_transcript_versions(self, tv_qs):
        for pk, transcript_id, version in tv_qs.values_list("pk", "transcript_id", "version"):
            self.transcript_versions_by_id[transcript_id][version] = pk

    def _add_genes(self, gv_qs):
        self.gene_ids.update(gv_qs.values_list("gene_id", flat=True).distinct())

    def load_all(self):
        self._add_transcript_versions(self._transcript_version_qs())
        # Every gene version for the build reads an index, so is cheaper than the release's (a join on its rows)
        self._add_genes(self._gene_version_qs())
        self.loaded_all = True

    def fetch(self, gene_ids: Iterable[str], transcript_ids: Iterable[str]):
        """ Look up the IDs not seen before - call before has_gene / get_transcript_versions on them """
        if self.loaded_all:
            return
        if self.preload:
            self.load_all()
            return
        if new_gene_ids := set(gene_ids) - self._looked_up_gene_ids:
            self._add_genes(self._gene_version_qs().filter(gene_id__in=new_gene_ids))
            self._looked_up_gene_ids.update(new_gene_ids)
        if new_transcript_ids := set(transcript_ids) - self._looked_up_transcript_ids:
            self._add_transcript_versions(self._transcript_version_qs().filter(transcript_id__in=new_transcript_ids))
            self._looked_up_transcript_ids.update(new_transcript_ids)

    def has_gene(self, gene_id: str) -> bool:
        return gene_id in self.gene_ids

    def get_transcript_versions(self, transcript_id: str) -> Optional[dict[int, int]]:
        """ {version: TranscriptVersion pk} """
        return self.transcript_versions_by_id.get(transcript_id)
