"""
#3034 - signing in with a Google / GitHub account: who a first-time login may become, and the pages that offer it.

Needs USE_SOCIAL_LOGIN (the deployment's settings file), as django-allauth is only installed with it on, and the
sign-in tests need Google's OAuth client (a placeholder in CI's settings_config.json, which leaves GitHub without one).
"""
from types import SimpleNamespace
from unittest import skipUnless

from django.conf import settings
from django.contrib.auth import SESSION_KEY
from django.contrib.auth.models import AnonymousUser, User
from django.contrib.messages.middleware import MessageMiddleware
from django.contrib.sessions.middleware import SessionMiddleware
from django.test import RequestFactory, TestCase, override_settings
from django.urls import reverse

from snpdb import checks

if settings.USE_SOCIAL_LOGIN:
    from allauth.core import context
    from allauth.socialaccount.adapter import get_adapter
    from allauth.socialaccount.helpers import complete_social_login
    from allauth.socialaccount.models import SocialAccount


@skipUnless(settings.USE_SOCIAL_LOGIN, "USE_SOCIAL_LOGIN is off")
class SocialLoginSettingsTest(TestCase):

    def test_provider_without_client_is_not_found(self):
        """ allauth's views raise SocialApp.DoesNotExist (a 500) for a provider without an OAuth client """
        unconfigured = settings.SOCIAL_LOGIN_PROVIDER_SETTINGS.keys() - settings.SOCIALACCOUNT_PROVIDERS.keys()
        if not unconfigured:
            self.skipTest("Every provider has an OAuth client")
        for provider in unconfigured:
            with self.subTest(provider=provider):
                self.assertEqual(self.client.get(f"/accounts/social/{provider}/login/").status_code, 404)

    @override_settings(USE_OIDC=True)
    def test_check_refuses_social_login_under_oidc(self):
        self.assertIn("variantgrid.E029", {m.id for m in checks.check_social_login(None)})


@skipUnless(settings.USE_SOCIAL_LOGIN and "google" in settings.SOCIALACCOUNT_PROVIDERS,
            "USE_SOCIAL_LOGIN is off, or Google has no OAuth client")
class SocialLoginTest(TestCase):

    def _google_login(self, email: str, email_verified: bool = True):
        """ Returns (response, request) of Google's callback handing us this identity """
        request = RequestFactory().get("/")
        SessionMiddleware(lambda r: None).process_request(request)
        MessageMiddleware(lambda r: None).process_request(request)
        request.user = AnonymousUser()
        request.allauth = SimpleNamespace()
        provider = get_adapter().get_provider(request, "google")
        sociallogin = provider.sociallogin_from_response(request, {
            "sub": f"agent_test_sub_{email}", "email": email, "email_verified": email_verified,
            "given_name": "Agent", "family_name": "Test",
        })
        sociallogin.state = {"process": "login"}
        with context.request_context(request):
            response = complete_social_login(request, sociallogin)
        return response, request

    def test_first_login_creates_user_and_logs_in(self):
        response, request = self._google_login("agent_test_new@example.org")
        user = User.objects.get(email="agent_test_new@example.org")
        self.assertEqual(request.session[SESSION_KEY], str(user.pk))
        self.assertRedirects(response, reverse(settings.LOGIN_REDIRECT_URL), fetch_redirect_response=False)
        self.assertFalse(user.has_usable_password())

        # Next time, the same user
        _, request = self._google_login("agent_test_new@example.org")
        self.assertEqual(request.session[SESSION_KEY], str(user.pk))
        self.assertEqual(User.objects.filter(email="agent_test_new@example.org").count(), 1)

    def test_email_of_existing_account_is_not_linked(self):
        """ Local accounts never verified their email, so a matching one may not be this person's """
        existing = User.objects.create_user("agent_test_existing", email="Agent_Test_Taken@example.org", password="x")
        response, request = self._google_login("agent_test_taken@example.org")
        self.assertRedirects(response, reverse("auth_login"), fetch_redirect_response=False)
        self.assertNotIn(SESSION_KEY, request.session)
        self.assertFalse(SocialAccount.objects.filter(user=existing).exists())
        self.assertEqual(User.objects.filter(email__iexact="agent_test_taken@example.org").count(), 1)

    def test_unverified_email_creates_no_user(self):
        response, request = self._google_login("agent_test_unverified@example.org", email_verified=False)
        self.assertRedirects(response, reverse("auth_login"), fetch_redirect_response=False)
        self.assertNotIn(SESSION_KEY, request.session)
        self.assertFalse(User.objects.filter(email="agent_test_unverified@example.org").exists())

    def test_login_page_offers_configured_provider(self):
        self.assertContains(self.client.get(reverse("auth_login")), reverse("google_login"))

    def test_connections_page(self):
        self.assertEqual(self.client.get(reverse("socialaccount_connections")).status_code, 302)  # needs login
        self._google_login("agent_test_connected@example.org")
        self.client.force_login(User.objects.get(email="agent_test_connected@example.org"))
        response = self.client.get(reverse("socialaccount_connections"))
        self.assertContains(response, "agent_test_connected@example.org")
        self.assertContains(response, f"{reverse('google_login')}?process=connect")
