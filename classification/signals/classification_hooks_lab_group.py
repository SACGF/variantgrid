from django.dispatch import receiver

from classification.models.classification import Classification
from classification.models.classification_grouping import ClassificationGrouping
from classification.models.overlaps_model import OverlapContributionNextStep
from classification.services.overlaps_services import OverlapServices
from snpdb.lab_request_approval import lab_group_renamed_signal
from snpdb.models.models import Lab


@receiver(lab_group_renamed_signal, sender=Lab)
def lab_group_renamed(sender, lab: Lab, **kwargs):  # pylint: disable=unused-argument
    """ Organisation-level shares go to Lab.group_institution, which comes from the group name, so they move to the
        new organisation. Overlap snapshots hold lab group names: recalculating them without notifications stops the
        rename looking like a lab joining each overlap """
    for classification in Classification.objects.filter(lab=lab):
        classification.fix_permissions(fix_modifications=True)

    ClassificationGrouping.objects.filter(lab=lab).update(dirty=True)

    overlap_ids = set(OverlapContributionNextStep.objects.filter(
        contribution__classification_grouping__lab=lab).values_list("overlap_id", flat=True))
    with OverlapServices.discordance_notifications_suppressed():
        OverlapServices.recalc_overlaps_batch(overlap_ids)
