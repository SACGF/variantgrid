"""
SACGF/variantgrid_private#602 - the public Credits page shows exact software versions to logged-in users only
"""
import django
from bs4 import BeautifulSoup
from django.contrib.auth.models import User
from django.test import TestCase
from django.urls import reverse

from library.third_party import load_third_party


class CreditsPageVersionsTest(TestCase):

    def _versions(self) -> list[str]:
        """ A front-end library's version from the manifest and an installed Python package's """
        front_end_version = next(e["version"] for e in load_third_party()["static"] if e.get("version"))
        return [front_end_version, django.get_version()]

    def _credits_content(self) -> str:
        """ The credits box: the shared page layout loads versioned static paths """
        soup = BeautifulSoup(self.client.get(reverse("credits")).content, "html.parser")
        return str(soup.find(class_="jumbo-box"))

    def test_anonymous_sees_no_versions(self):
        content = self._credits_content()
        self.assertNotIn("<th>Version</th>", content)
        for version in self._versions():
            self.assertNotIn(version, content)

    def test_logged_in_sees_versions(self):
        self.client.force_login(User.objects.create_user("agent_test_credits"))
        content = self._credits_content()
        self.assertIn("<th>Version</th>", content)
        for version in self._versions():
            self.assertIn(version, content)
