from enum import Enum
from typing import Optional

from django.conf import settings
from django.contrib.auth.models import Group, User
from django.http import Http404

from email_manager.models import EmailLog
from eventlog.notifications import NotificationBuilder, send_notification, slack_bot_username
from library.django_utils import get_url_from_view_path
from library.utils import empty_to_none
from snpdb.models import GenomeBuild, Lab, Tag, TagConfigCollection, UserSettings


def get_genome_build_or_404(build_name) -> GenomeBuild:
    """ Resolve a genome build name/alias, raising Http404 (rather than GenomeBuild.DoesNotExist -> 500)
        for an unknown/misspelled build. The get_object_or_404 equivalent for GenomeBuild.get_name_or_alias;
        kept here rather than on the model so the models layer doesn't import django.http. """
    try:
        return GenomeBuild.get_name_or_alias(build_name)
    except GenomeBuild.DoesNotExist:
        raise Http404(f"Unknown genome build: '{build_name}'")  # noqa: B904


class LabNotificationBuilder(NotificationBuilder):
    """
    For notifying members of the lab about an important event.
    Will email individual users with email enabled, or just the lab_email if one has been provided
    """

    class NotificationType(Enum):
        DISCORDANCE = "Discordance"
        GENERAL_UPDATE = "General Update"
        SLACK_ONLY = "Slack Only"

    def __init__(self, lab: Lab, message: str, notification_type: NotificationType = NotificationType.DISCORDANCE):
        if not isinstance(lab, Lab):
            raise ValueError(f"Expected lab, got {lab}")
        self.lab = lab
        self.notification_type = notification_type
        super().__init__(message=message)

    def as_html(self):
        base_html = super().as_html()
        return f"<p>Hello {settings.SITE_NAME} User <span style=\"font-size:0.8rem\">from {self.lab}</span>,</p>{base_html}<p>Thanks,<br/>The {settings.SITE_NAME} Team.</p>"

    def as_text(self):
        base_text = super().as_text()
        return f"Hello {settings.SITE_NAME} User from {self.lab},\n\n{base_text}\n\nThanks,\nThe {settings.SITE_NAME} Team."

    def as_slack(self) -> list:
        # A lab's webhook belongs to a Slack app, which ignores send_notification's username, so say who sent it (#3020)
        site_link = f"<{get_url_from_view_path('/')}|{slack_bot_username()}>"
        sender = {"type": "context", "elements": [{"type": "mrkdwn", "text": f"From {site_link} for {self.lab}"}]}
        return [sender, *super().as_slack()]

    def send(self):
        self.sent = True
        if slack_web_hook := empty_to_none(self.lab.slack_webhook):
            # send to lab's external slack
            send_notification(message=self.message, blocks=self.as_slack(), slack_webhook_url=slack_web_hook)

        if self.notification_type == LabNotificationBuilder.NotificationType.SLACK_ONLY:
            return

        recipient_list: list[str] = []
        if lab_email := self.lab.email:
            recipient_list.append(lab_email)
        else:
            lab_users = Group.objects.get(name=self.lab.group_name).user_set.filter(is_active=True, email__isnull=False)
            user: User
            for user in lab_users:
                passes_check = False
                if self.notification_type == LabNotificationBuilder.NotificationType.DISCORDANCE:
                    passes_check = UserSettings.get_for_user(user).email_discordance_updates
                elif self.notification_type == LabNotificationBuilder.NotificationType.GENERAL_UPDATE:
                    passes_check = UserSettings.get_for_user(user).email_weekly_updates
                if passes_check:
                    recipient_list.append(user.email)

        if recipient_list:
            EmailLog.send_mail(subject=self.message,
                               html=self.as_html(),
                               text=self.as_text(),
                               from_email=settings.DISCORDANCE_EMAIL,
                               recipient_list=recipient_list,
                               allow_users_to_see_others=True)

    @property
    def webhook_url(self) -> Optional[str]:
        return self.lab.slack_webhook


def _resolve_tag_config_collection(user, tag_config_collection=None) -> Optional[TagConfigCollection]:
    if tag_config_collection is None:
        user_settings = UserSettings.get_for_user(user)
        tag_config_collection = user_settings.tag_config
    return tag_config_collection


def get_tag_sort_order_by_tag(user, tag_config_collection=None) -> dict[str, int]:
    """ Custom tag ordering from the tag colors page (issue #343). Tags without an entry sort as 0 """
    tag_config_collection = _resolve_tag_config_collection(user, tag_config_collection)
    sort_order_by_tag = {}
    if tag_config_collection:
        sort_order_by_tag = tag_config_collection.get_sort_order_by_tag()
    return sort_order_by_tag


def get_tag_quick_tags(user, tag_config_collection=None) -> list[str]:
    """ Tags the analysis grid draws as their own (+), in the order the pills sort in (issue #1888) """
    tag_config_collection = _resolve_tag_config_collection(user, tag_config_collection)
    quick_tags = []
    if tag_config_collection:
        quick_tags = tag_config_collection.get_quick_tags()
    return quick_tags


def get_all_tags_and_user_colors(user, tag_config_collection=None):
    """ Returns Hash of { tag_name : color }
        with color being None if not set for user """

    tag_config_collection = _resolve_tag_config_collection(user, tag_config_collection)

    user_colors_by_tag = {}
    sort_order_by_tag = {}
    if tag_config_collection:
        user_colors_by_tag = tag_config_collection.get_user_colors_by_tag()
        sort_order_by_tag = tag_config_collection.get_sort_order_by_tag()

    user_tag_colors = {}
    for tag in sorted(Tag.objects.all(), key=lambda t: (sort_order_by_tag.get(t.pk, 0), t.pk)):
        user_tag_colors[tag] = user_colors_by_tag.get(tag.id)
    return user_tag_colors


def get_tag_styles_and_colors(user, tag_config_collection: TagConfigCollection = None):
    user_tag_styles = []
    user_tag_colors = {}

    for tag, style in get_all_tags_and_user_colors(user, tag_config_collection=tag_config_collection).items():
        user_tag_styles.append((tag.id, style))
        rgb = None
        if style:
            rgb = style.get("background-color")
        user_tag_colors[tag.id] = rgb
    return user_tag_styles, user_tag_colors
