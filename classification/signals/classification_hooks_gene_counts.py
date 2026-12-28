import logging

from django.dispatch import receiver

from annotation.gene_count_variants import gene_count_classification_qs
from annotation.models.models_gene_counts import GeneCountType
from annotation.models.models_version import VariantAnnotationVersion
from classification.models.classification import (
    Classification,
    classification_post_publish_signal,
    classification_withdraw_signal,
)


@receiver([classification_post_publish_signal, classification_withdraw_signal], sender=Classification)
def recalculate_gene_counts(sender, classification: Classification, **kwargs):  # pylint: disable=unused-argument
    sample = classification.sample
    if sample:
        gene_by_vav_id = _get_gene_by_variant_annotation_version(classification)
        for gene_count_type in GeneCountType.objects.filter(enabled=True, uses_classifications=True):
            # Search through all modifications (not just last published) - so you recount if ever counted
            qs = gene_count_classification_qs(gene_count_type, last_published=False)
            if qs.filter(pk=classification.pk).exists():
                logging.info("Need to recalculate %s - for %s", gene_count_type, classification)
                for cgc in gene_count_type.cohortgenecounts_set.filter(cohort__cohortsample__sample=sample):
                    gene = gene_by_vav_id.get(cgc.variant_annotation_version.pk)
                    if gene:
                        cgc.launch_task(gene.pk)


def _get_gene_by_variant_annotation_version(classification: Classification):
    gene_by_vav_id = {}
    for vav in VariantAnnotationVersion.objects.all():
        if variant_annotation := classification.get_variant_annotation(vav):
            gene_by_vav_id[vav.pk] = variant_annotation.gene
    return gene_by_vav_id
