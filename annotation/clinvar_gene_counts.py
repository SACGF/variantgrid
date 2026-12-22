"""
ClinVarGeneCount: a ClinVarVersion's variants per gene by germline classification (#1565), counted once per version.

A variant's gene is its VEP representative transcript's, so a version can only be counted once its variants are
annotated. count_clinvar_genes_if_ready is called when a ClinVar import finishes and again (through
clinvar_gene_counts_annotation_run_complete_handler) as annotation runs complete, and counts the build's latest version the
first time both are done. `manage.py calculate_clinvar_gene_counts` counts it now.
"""
import logging
from collections import Counter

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
from genes.models import GeneSymbol
from snpdb.models import GenomeBuild, Variant

clinvar_gene_counts_complete_signal = Signal()  # args: "clinvar_version"

PATHOGENICITY = "variant__clinvar__highest_pathogenicity"
COUNT_FILTERS = {
    "pathogenic": Q(**{f"{PATHOGENICITY}__gte": Pathogenicity.LIKELY_PATHOGENIC}),
    "uncertain": Q(**{PATHOGENICITY: Pathogenicity.UNCERTAIN}),
    "benign": Q(**{f"{PATHOGENICITY}__in": [Pathogenicity.BENIGN, Pathogenicity.LIKELY_BENIGN]}),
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
    qs = qs.filter(symbol__isnull=False, variant__clinvar__highest_pathogenicity__gte=Pathogenicity.BENIGN)
    qs = qs.values_list("symbol").annotate(**{name: Count("pk", filter=q) for name, q in COUNT_FILTERS.items()})

    gene_symbols = GeneSymbol.get_upper_case_lookup()
    counts_by_symbol: dict[str, Counter] = {}
    for symbol, *counts in qs:
        if gene_symbol := gene_symbols.get(symbol.upper()):
            symbol_counts = counts_by_symbol.setdefault(gene_symbol, Counter())
            symbol_counts.update(dict(zip(COUNT_FILTERS, counts, strict=True)))

    with transaction.atomic():
        # Two annotation runs finishing together may both get here
        ClinVarVersion.objects.select_for_update().get(pk=clinvar_version.pk)
        clinvar_version.clinvargenecount_set.all().delete()
        ClinVarGeneCount.objects.bulk_create([
            ClinVarGeneCount(clinvar_version=clinvar_version, gene_symbol_id=gene_symbol, **counts)
            for gene_symbol, counts in counts_by_symbol.items()
        ], batch_size=2000)
    logging.info("Counted %d genes for ClinVar %s", len(counts_by_symbol), clinvar_version)
    clinvar_gene_counts_complete_signal.send(sender=ClinVarGeneCount, clinvar_version=clinvar_version)
    return len(counts_by_symbol)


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
