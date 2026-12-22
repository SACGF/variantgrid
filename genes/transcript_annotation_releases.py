"""
Which version of a transcript each gene annotation release holds, and which variant annotation used that release -
the "what transcript version is used when" table on the transcript pages (#635).

Entry point: get_transcript_annotation_releases. Only releases loaded as a GeneAnnotationRelease are known about: a
TranscriptVersion's own import_source is just the file it was last imported from, not every release it was in.
"""
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Optional

from django.db.models import F

from annotation.models.models_version import VariantAnnotationVersion
from genes.gene_annotation_import_urls import release_name_date, release_name_from_url
from genes.models.models_gene import GeneAnnotationImport, Transcript, TranscriptVersion
from genes.models.models_gene_annotation_release import GeneAnnotationRelease
from library.utils.collection_utils import sorted_nicely
from snpdb.models.models_genome import GenomeBuild


@dataclass
class TranscriptAnnotationRelease:
    """ One release file. The same file can be loaded as several GeneAnnotationReleases under different labels """
    genome_build: GenomeBuild
    gene_annotation_import: GeneAnnotationImport
    labels: list[str] = field(default_factory=list)
    transcript_version: Optional[TranscriptVersion] = None  # None = the release doesn't have this transcript
    variant_annotation_versions: list[VariantAnnotationVersion] = field(default_factory=list)

    @property
    def name(self) -> str:
        return release_name_from_url(self.gene_annotation_import.url) or ", ".join(self.labels)

    @property
    def name_date(self) -> Optional[str]:
        return release_name_date(self.name)

    @property
    def external_url(self) -> Optional[str]:
        url = self.gene_annotation_import.url
        return url if url.startswith(("https://", "http://")) else None


def get_transcript_annotation_releases(transcript: Transcript) -> list[TranscriptAnnotationRelease]:
    """ Every loaded release of the transcript's consortium, by build then oldest first """
    releases_by_import: dict[int, TranscriptAnnotationRelease] = {}
    import_id_by_release_id: dict[int, int] = {}
    release_qs = GeneAnnotationRelease.objects.filter(annotation_consortium=transcript.annotation_consortium)
    for release in release_qs.select_related("gene_annotation_import", "genome_build").order_by("pk"):
        import_id = release.gene_annotation_import_id
        import_id_by_release_id[release.pk] = import_id
        if import_id not in releases_by_import:
            releases_by_import[import_id] = TranscriptAnnotationRelease(
                genome_build=release.genome_build, gene_annotation_import=release.gene_annotation_import)
        releases_by_import[import_id].labels.append(release.version)

    tv_qs = TranscriptVersion.objects.filter(transcript=transcript,
                                             releasetranscriptversion__release__in=import_id_by_release_id)
    tv_qs = tv_qs.defer("data").annotate(release_id=F("releasetranscriptversion__release"))
    for tv in tv_qs:
        releases_by_import[import_id_by_release_id[tv.release_id]].transcript_version = tv

    vav_qs = VariantAnnotationVersion.objects.filter(gene_annotation_release__in=import_id_by_release_id)
    for vav in vav_qs.order_by("-annotation_date"):
        import_id = import_id_by_release_id[vav.gene_annotation_release_id]
        releases_by_import[import_id].variant_annotation_versions.append(vav)

    releases_by_build_and_name = defaultdict(list)
    for release in releases_by_import.values():
        releases_by_build_and_name[f"{release.genome_build.name}/{release.name}"].append(release)
    return [release for key in sorted_nicely(releases_by_build_and_name) for release in releases_by_build_and_name[key]]
