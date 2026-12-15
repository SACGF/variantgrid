"""
LabNotificationBuilder: Slack messages to a lab's own webhook say which system sent them (#3020).
"""
import json
from unittest.mock import patch

from django.conf import settings
from django.test import TestCase, override_settings

from snpdb.models import Lab, Organization
from snpdb.utils import LabNotificationBuilder


class LabSlackNotificationTest(TestCase):

    @override_settings(SITE_NAME="Agent Test Site")
    def test_lab_slack_message_names_sending_system(self):
        organization = Organization.objects.create(name="Agent Test Org", group_name="agent_test_org")
        lab = Lab.objects.create(name="Agent Test Lab", organization=organization, group_name="agent_test_org/lab",
                                 city="Adelaide", slack_webhook="https://hooks.example.com/agent_test",
                                 email="lab@example.com")
        message = LabNotificationBuilder(lab=lab, message="Discordance Update",
                                         notification_type=LabNotificationBuilder.NotificationType.SLACK_ONLY)
        message.add_markdown("The below overlap is now marked as *Discordant*")

        with patch("eventlog.notifications.requests.post") as post:
            message.send()

        slack_json = post.call_args.kwargs["json"]
        self.assertEqual(post.call_args.kwargs["url"], lab.slack_webhook)
        self.assertIn(settings.SITE_NAME, json.dumps(slack_json["blocks"][0]))
