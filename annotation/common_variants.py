"""
Common variants that are P/LP in ClinVar, which snpdb.common_variants keeps out of the common genotype partition (#2814).
CLINVAR_PATHOGENIC_SOURCE is registered in AnnotationConfig.ready, annotation.signals.common_variants_clinvar_changed
says when they are looked for.
"""
from typing import Optional

from django.db.models import QuerySet

from annotation.enums import Pathogenicity
from annotation.models.models_clinvar import ClinVarVersion
from annotation.models.models_version import VariantAnnotationVersion
from library.django_utils.django_queryset_sql_transformer import get_queryset_with_transformer_hook
from snpdb.common_variants import UncommonVariantSource, launch_move_to_uncommon_tasks
from snpdb.models import CohortGenotypeCommonFilterVersion, Variant


def get_af_annotation_version(cgcfv: CohortGenotypeCommonFilterVersion) -> Optional[VariantAnnotationVersion]:
    """ The VariantAnnotationVersion to read gnomAD AF from. A variant in the common partition is above the AF in all
        of the filter's gnomAD versions, so any one of them finds it. A NEW version is still being annotated """
    vav_qs = VariantAnnotationVersion.objects.filter(genome_build=cgcfv.genome_build,
                                                     gnomad__in=cgcfv.gnomad_versions,
                                                     data_archived_date__isnull=True)
    return vav_qs.exclude(status=VariantAnnotationVersion.Status.NEW).order_by("pk").last()


def get_clinvar_pathogenic_high_frequency_variants_qs(cgcfv: CohortGenotypeCommonFilterVersion,
                                                      clinvar_version: Optional[ClinVarVersion] = None) -> QuerySet[Variant]:
    """ 'common' variants that are P/LP in ClinVar, whatever the review status. clinvar_version defaults to the latest.
        Takes minutes when the tables aren't cached, so run it once per ClinVar version rather than per import """
    if clinvar_version is None:
        clinvar_version = ClinVarVersion.objects.filter(genome_build=cgcfv.genome_build,
                                                        import_finished__isnull=False,
                                                        data_archived_date__isnull=True).order_by("annotation_date").last()
    vav = get_af_annotation_version(cgcfv)
    if clinvar_version is None or vav is None:
        # Analyses only skip the common partition when their gnomAD version is one of the filter's, so with none of
        # those annotated nothing can be missed. @see variant_annotation_version_promoted_signal for when one is
        return Variant.objects.none()
    # Not an AnnotationVersion, as the filter's gnomAD version may only be in ones with an older ClinVar
    qs = get_queryset_with_transformer_hook(Variant)
    qs.add_sql_transformer(vav.sql_partition_transformer)
    qs.add_sql_transformer(clinvar_version.sql_partition_transformer)
    return qs.filter(clinvar__highest_pathogenicity__gte=Pathogenicity.LIKELY_PATHOGENIC,
                     variantannotation__gnomad_af__gt=cgcfv.gnomad_af_min)


CLINVAR_PATHOGENIC_SOURCE = UncommonVariantSource(get_clinvar_pathogenic_high_frequency_variants_qs, every_import=False)


def launch_move_clinvar_pathogenic_to_uncommon(genome_build) -> int:
    """ Includes filters no collection uses yet, as an import that starts using one relies on what's recorded """
    num_launched = 0
    for cgcfv in CohortGenotypeCommonFilterVersion.objects.filter(genome_build=genome_build):
        num_launched += launch_move_to_uncommon_tasks(cgcfv, get_clinvar_pathogenic_high_frequency_variants_qs(cgcfv))
    return num_launched
