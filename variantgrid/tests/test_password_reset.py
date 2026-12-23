""" Resetting a forgotten password by email, from the login page to logging in with the new one """
import re

from django.contrib.auth.models import User
from django.core import mail
from django.test import TestCase, override_settings
from django.urls import reverse

OLD_PASSWORD = "agent-test-old-password"
NEW_PASSWORD = "agent-test-new-password"


@override_settings(LOGIN_PASSWORD_RESET_LINK=True, USE_OIDC=False)
class PasswordResetTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create_user("password_reset_user", email="password_reset@example.org",
                                            password=OLD_PASSWORD)

    def _login(self, password: str) -> bool:
        self.client.logout()
        self.client.post(reverse("auth_login"), {"username": self.user.username, "password": password})
        return "_auth_user_id" in self.client.session

    def _request_reset(self, email: str):
        response = self.client.post(reverse("auth_password_reset"), {"email": email}, follow=True)
        self.assertEqual(200, response.status_code)
        return response

    def _open_emailed_link(self):
        link = re.search(r"https?://[^/]+(/\S+)", mail.outbox[-1].body).group(1)
        return self.client.get(link, follow=True)

    def test_login_page_link(self):
        url = reverse("auth_password_reset")
        self.assertContains(self.client.get(reverse("auth_login")), url)
        with override_settings(LOGIN_PASSWORD_RESET_LINK=False):
            self.assertNotContains(self.client.get(reverse("auth_login")), url)

    @override_settings(AXES_ENABLED=True, AXES_FAILURE_LIMIT=2)
    def test_reset_unlocks_the_account(self):
        for _ in range(2):
            self._login("not the password")
        self.assertFalse(self._login(OLD_PASSWORD), "locked out")

        self._request_reset(self.user.email)
        response = self._open_emailed_link()
        response = self.client.post(response.request["PATH_INFO"],
                                    {"new_password1": NEW_PASSWORD, "new_password2": NEW_PASSWORD}, follow=True)
        self.assertEqual(200, response.status_code)
        self.assertTrue(self._login(NEW_PASSWORD))

        self.client.logout()
        self.assertFalse(self._open_emailed_link().context["validlink"], "a link works once")

    def test_same_answer_whether_or_not_the_account_exists(self):
        known = self._request_reset(self.user.email)
        unknown = self._request_reset("nobody@example.org")
        self.assertEqual(known.request["PATH_INFO"], unknown.request["PATH_INFO"])
        self.assertEqual([[self.user.email]], [message.to for message in mail.outbox])
