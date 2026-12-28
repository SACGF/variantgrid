"""
Approving a LabRequest (snpdb/models/models_lab_request.py): approve_lab_request turns the requester's private lab
into the requested lab in place, so everything they uploaded or classified there comes with it.
lab_group_renamed_signal tells the apps above snpdb to update what they derive from the lab's group name.
"""
from typing import Optional

from django.conf import settings
from django.contrib.auth.models import User
from django.db import transaction
from django.dispatch import Signal

from snpdb.enums import LabRequestStatus
from snpdb.models.models import Lab, LabHead, Organization
from snpdb.models.models_lab_request import (
    LabRequest,
    get_user_private_lab,
    group_name_slug,
    lab_group_name,
)

lab_group_renamed_signal = Signal()  # args: "lab" - sent inside the approval's transaction


@transaction.atomic
def approve_lab_request(lab_request: LabRequest, reviewed_by: User, organization: Optional[Organization],
                        organization_name: str, lab_name: str) -> Lab:
    """ Moves the requester's private lab into organization (created from organization_name when None) and renames
        it lab_name, making the requester its head.

        The guardian Group row is renamed rather than replaced: object permissions and membership hang off its pk.
        Lab.group looks the group up by name, so it is fetched before Lab.group_name changes """
    user = lab_request.user
    lab = get_user_private_lab(user)
    if lab is None:
        raise ValueError(f"{user} has no private lab to turn into '{lab_name}'")

    if organization is None:
        organization = Organization.objects.create(name=organization_name, group_name=group_name_slug(organization_name))

    group = lab.group
    group.name = lab_group_name(organization.group_name, lab_name)
    group.save()

    lab.name = lab_name
    lab.group_name = group.name
    lab.organization = organization
    lab.url = lab_request.website
    lab.contact_email = lab_request.email
    lab.save()

    organization.add_member(user)
    LabHead.objects.get_or_create(lab=lab, user=user)
    lab_group_renamed_signal.send(sender=Lab, lab=lab)

    lab_request.set_reviewed(LabRequestStatus.APPROVED, reviewed_by)
    lab_request.lab = lab
    lab_request.save()

    transaction.on_commit(lambda: lab_request.notify_requester(
        f"{settings.SITE_NAME} lab request approved",
        f"Your lab [{lab}]({lab.get_absolute_url()}) is set up, and you are its lab head. Everything you had in "
        f"your private lab is now in it. Add colleagues from the lab's Members tab."))
    return lab
