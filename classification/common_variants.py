"""
Common variants that have classifications, which snpdb.common_variants keeps out of the common genotype partition.
CLASSIFIED_SOURCE is registered in ClassificationConfig.ready, classification.signals.classification_hooks_common_variants
says when they are looked for.
"""
import logging
from typing import Optional

from django.db.models import Q, QuerySet

from annotation.annotation_version_querysets import get_variant_queryset_for_annotation_version
from annotation.common_variants import get_af_annotation_version
from classification.models import Classification
from snpdb.common_variants import UncommonVariantSource
from snpdb.enums import ClinicalSignificance
from snpdb.models import Allele, CohortGenotypeCommonFilterVersion, Variant


def get_excluded_clinical_significances(cgcfv: CohortGenotypeCommonFilterVersion):
    clinical_significances = [cs[0] for cs in ClinicalSignificance.CHOICES]
    i = clinical_significances.index(cgcfv.clinical_significance_max)
    return clinical_significances[i + 1:]


def get_classified_high_frequency_variants_qs(cgcfv: CohortGenotypeCommonFilterVersion,
                                              alleles: Optional[QuerySet[Allele]] = None) -> QuerySet[Variant]:
    """ These are 'common' variants that have classifications against them, thus can't be store in common """
    vav = get_af_annotation_version(cgcfv)
    clinical_significances = get_excluded_clinical_significances(cgcfv)
    classification_kwargs = {
        "clinical_significance__in": clinical_significances,
    }
    if alleles is not None:
        classification_kwargs["allele__in"] = alleles
    vc_qs = Classification.objects.filter(**classification_kwargs)
    q_classification = vc_qs.variant_q(cgcfv.genome_build)
    if vav is None:
        # Without AF for this gnomAD version we can't tell which classified variants sit in the common partition.
        # Moving a variant to uncommon is always safe (common is only a skip optimisation), so treat every
        # classified variant as potentially common. Typically a stale filter left behind after re-annotation.
        logging.warning("No VariantAnnotationVersion for gnomAD %s / %s - treating all classified variants as "
                        "common for %s", cgcfv.gnomad_version, cgcfv.genome_build, cgcfv)
        return Variant.objects.filter(q_classification)
    av = vav.get_any_annotation_version()
    qs = get_variant_queryset_for_annotation_version(av)
    q_gnomad_af = Q(variantannotation__gnomad_af__gt=cgcfv.gnomad_af_min)
    return qs.filter(q_classification & q_gnomad_af)


# Classifications change at any time, and are cheap to look up
CLASSIFIED_SOURCE = UncommonVariantSource(get_classified_high_frequency_variants_qs, every_import=True)
