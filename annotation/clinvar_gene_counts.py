"""
ClinVarGeneCount: a ClinVarVersion's variants per gene by germline classification (#1565), counted once per version.

A variant's gene is its VEP representative transcript's, so a version can only be counted once its variants are
annotated. Counts are by Gene, as VEP's symbol for one can be out of date (GRCh37 RefSeq has IKBKAP for ELP1). count_clinvar_genes_if_ready is called when a ClinVar import finishes and again (through
clinvar_gene_counts_annotation_run_complete_handler) as annotation runs complete, and counts the build's latest version the
first time both are done. `manage.py calculate_clinvar_gene_counts` counts it now.
"""
import logging

import celery
from django.db import transaction
from django.db.models import Count, Q
from django.dispatch import Signal

from annotation.annotation_version_querysets import get_queryset_for_annotation_version
from annotation.annotation_versions import get_lowest_unannotated_variant_id
from annotation.enums import Pathogenicity, VariantAnnotationPipelineType
from annotation.models.models import VariantAnnotation
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.models.models_clinvar import ClinVarGeneCount, ClinVarVersion
from snpdb.models import GenomeBuild, Variant

clinvar_gene_counts_complete_signal = Signal()  # args: "clinvar_version"

PATHOGENICITY = "variant__clinvar__highest_pathogenicity"
# Tested before the level, as highest_pathogenicity is a conflicting variant's highest submission, or 0 in older imports
CONFLICTING_Q = Q(variant__clinvar__clinical_significance__startswith="Conflicting_")
COUNT_FILTERS = {
    "benign": Q(**{PATHOGENICITY: Pathogenicity.BENIGN}) & ~CONFLICTING_Q,
    "likely_benign": Q(**{PATHOGENICITY: Pathogenicity.LIKELY_BENIGN}) & ~CONFLICTING_Q,
    "uncertain": Q(**{PATHOGENICITY: Pathogenicity.UNCERTAIN}) & ~CONFLICTING_Q,
    "likely_pathogenic": Q(**{PATHOGENICITY: Pathogenicity.LIKELY_PATHOGENIC}) & ~CONFLICTING_Q,
    "pathogenic": Q(**{PATHOGENICITY: Pathogenicity.PATHOGENIC}) & ~CONFLICTING_Q,
    "conflicting": CONFLICTING_Q,
}


def _has_unannotated_variants(annotation_version: AnnotationVersion) -> bool:
    """ Standard pipeline only: nearly all of ClinVar's VCF is small variants, so a slow structural variant run
        doesn't hold it up """
    lowest_unannotated = get_lowest_unannotated_variant_id(annotation_version.variant_annotation_version,
                                                           pipeline_type=VariantAnnotationPipelineType.STANDARD)
    variants_qs = Variant.objects.filter(*VariantAnnotation.get_variant_annotation_q_list(),
                                         pk__gte=lowest_unannotated,
                                         clinvar__version=annotation_version.clinvar_version)
    return variants_qs.exists()


def count_clinvar_genes(annotation_version: AnnotationVersion) -> int:
    """ (Re)counts annotation_version's ClinVarVersion, returning the number of genes """
    clinvar_version = annotation_version.clinvar_version
    qs = get_queryset_for_annotation_version(VariantAnnotation, annotation_version)
    has_classification = Q(**{f"{PATHOGENICITY}__gte": Pathogenicity.BENIGN}) | CONFLICTING_Q
    qs = qs.filter(has_classification, gene__isnull=False)
    qs = qs.values("gene_id").annotate(**{name: Count("pk", filter=q) for name, q in COUNT_FILTERS.items()})

    gene_counts = []
    for counts in qs:
        gene_count = ClinVarGeneCount(clinvar_version=clinvar_version, **counts)
        gene_counts.append(gene_count)

    with transaction.atomic():
        # Two annotation runs finishing together may both get here
        ClinVarVersion.objects.select_for_update().get(pk=clinvar_version.pk)
        clinvar_version.clinvargenecount_set.all().delete()
        ClinVarGeneCount.objects.bulk_create(gene_counts, batch_size=2000)
    logging.info("Counted %d genes for ClinVar %s", len(gene_counts), clinvar_version)
    clinvar_gene_counts_complete_signal.send(sender=ClinVarGeneCount, clinvar_version=clinvar_version)
    return len(gene_counts)


def _get_uncounted_annotation_version(genome_build: GenomeBuild) -> AnnotationVersion | None:
    """ The build's latest AnnotationVersion, if its ClinVarVersion is imported but not counted """
    annotation_version = AnnotationVersion.latest(genome_build, validate=False)
    if annotation_version is None:
        return None
    clinvar_version = annotation_version.clinvar_version
    if clinvar_version is None or clinvar_version.import_finished is None or clinvar_version.data_archived:
        return None
    if clinvar_version.clinvargenecount_set.exists():
        return None
    return annotation_version


def count_clinvar_genes_if_ready(genome_build: GenomeBuild):
    """ Counts the build's latest ClinVarVersion if it hasn't been, and its variants are annotated """
    if annotation_version := _get_uncounted_annotation_version(genome_build):
        if not _has_unannotated_variants(annotation_version):
            count_clinvar_genes(annotation_version)


@celery.shared_task(queue='db_workers')
def count_clinvar_genes_if_ready_task(genome_build_name: str):
    count_clinvar_genes_if_ready(GenomeBuild.get_name_or_alias(genome_build_name))


def clinvar_gene_counts_annotation_run_complete_handler(variant_annotation_version, **kwargs):  # pylint: disable=unused-argument
    genome_build = variant_annotation_version.genome_build
    if _get_uncounted_annotation_version(genome_build):
        count_clinvar_genes_if_ready_task.si(genome_build.name).apply_async()
