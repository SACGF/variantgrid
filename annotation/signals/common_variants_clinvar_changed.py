"""
A common variant that becomes P/LP in ClinVar can no longer be stored in the common partition, so it's moved to the
uncommon one (#2814) - the ClinVar counterpart of
classification.signals.classification_hooks_common_variants.

Which variants are common comes from their annotation, so this runs when a ClinVar import finishes (for variants already
annotated), when that version's variants have all been annotated, and when a new VariantAnnotationVersion is promoted.
"""
from django.db import transaction
from django.dispatch import receiver

from annotation.clinvar_gene_counts import clinvar_gene_counts_complete_signal
from annotation.models.models_clinvar import clinvar_import_complete_signal
from annotation.models.models_version import variant_annotation_version_promoted_signal
from annotation.tasks.common_variant_tasks import move_clinvar_pathogenic_to_uncommon_task


def _launch_on_commit(genome_build):
    task = move_clinvar_pathogenic_to_uncommon_task.si(genome_build.name)
    transaction.on_commit(task.apply_async)


@receiver([clinvar_import_complete_signal, clinvar_gene_counts_complete_signal])
def clinvar_version_changed(sender, clinvar_version, **kwargs):  # pylint: disable=unused-argument
    _launch_on_commit(clinvar_version.genome_build)


@receiver(variant_annotation_version_promoted_signal)
def variant_annotation_version_promoted(sender, variant_annotation_version, **kwargs):  # pylint: disable=unused-argument
    _launch_on_commit(variant_annotation_version.genome_build)
