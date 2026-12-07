from unittest.mock import Mock, patch

import jwt
from django.contrib.auth.models import User
from django.contrib.messages import get_messages
from django.contrib.messages.storage.fallback import FallbackStorage
from django.contrib.sessions.middleware import SessionMiddleware
from django.core.exceptions import PermissionDenied, SuspiciousOperation
from django.test import RequestFactory, SimpleTestCase, TestCase, override_settings
from django.urls import ResolverMatch
from mozilla_django_oidc.contrib.drf import OIDCAuthentication
from mozilla_django_oidc.middleware import SessionRefresh
from requests import HTTPError, Response
from rest_framework.exceptions import AuthenticationFailed
from rest_framework.request import Request

from oidc_auth.backend import (
    VariantGridOIDCAuthenticationBackend,
    groups_from_claims,
    provider_logout,
)
from oidc_auth.oidc_error_handler import HandleOIDC400Middleware
from oidc_auth.session_refresh import VariantGridSessionRefresh
from snpdb.models.models_user_settings import UserSettingsOverride

_OIDC_SETTINGS = {"OIDC_OP_TOKEN_ENDPOINT": "https://idp/token", "OIDC_OP_USER_ENDPOINT": "https://idp/userinfo",
                  "OIDC_RP_CLIENT_ID": "shariant", "OIDC_RP_CLIENT_SECRET": "secret",
                  "OIDC_REQUIRED_GROUP": "/variantgrid/shariant_production", "MAINTENANCE_MODE": False}

_PROD_CLAIMS = {"preferred_username": "oidc_user", "email": "oidc_user@example.com", "sub": "abc",
                "groups": ["/variantgrid/shariant_production", "/associations/org/lab"]}


def _http_error(status_code: int) -> HTTPError:
    response = Response()
    response.status_code = status_code
    return HTTPError("Get Token Error", response=response)


def _userinfo_response(claims: dict) -> Mock:
    response = Mock(headers={"content-type": "application/json"})
    response.json.return_value = claims
    return response


def _browser_login_backend():
    request = RequestFactory().get("/oidc/callback/")
    SessionMiddleware(lambda r: None).process_request(request)
    request._messages = FallbackStorage(request)
    backend = VariantGridOIDCAuthenticationBackend()
    backend.request = request
    return backend, request


class GroupsFromClaimsTest(SimpleTestCase):

    def test_nested_association_adds_each_level_and_no_empty_group(self):
        claim_groups = groups_from_claims(["/associations/org/lab", "/associations/org2/sub/lab",
                                           "/associations", "/unrelated/thing"])
        self.assertEqual(claim_groups.groups, {"org", "org/lab", "org2", "org2/sub", "org2/sub/lab"})
        self.assertTrue(claim_groups.has_lab_or_role)

    def test_variantgrid_roles(self):
        claim_groups = groups_from_claims(["/variantgrid/admin", "/variantgrid/bot", "/variantgrid/tester",
                                           "/variantgrid/shariant_production"])
        self.assertEqual(claim_groups.groups, {"variantgrid/bot", "variantgrid/tester"})
        self.assertTrue(claim_groups.is_superuser and claim_groups.is_bot and claim_groups.is_tester)

        claim_groups = groups_from_claims(["/unrelated", "/variantgrid"])
        self.assertFalse(claim_groups.has_lab_or_role or claim_groups.groups or claim_groups.is_superuser)


class HandleOIDC400MiddlewareTest(TestCase):
    """ Only a stale/replayed /oidc/ callback is swallowed into a redirect """

    def setUp(self):
        self.middleware = HandleOIDC400Middleware(get_response=lambda request: None)
        self.factory = RequestFactory()

    def _callback_view(self, oidc_states=None, url_name="oidc_authentication_callback"):
        """ process_view on a callback for state "abc", with the session's oidc_states (None = no key) """
        request = self.factory.get("/oidc/callback/", {"state": "abc", "code": "abc"})
        request.resolver_match = ResolverMatch(lambda r: None, (), {}, url_name=url_name)
        SessionMiddleware(lambda r: None).process_request(request)
        if oidc_states is not None:
            request.session["oidc_states"] = oidc_states
        return self.middleware.process_view(request, None, (), {})

    def test_unknown_callback_state_redirects_to_root(self):
        response = self._callback_view(oidc_states={"other": {}})
        self.assertEqual(response.status_code, 302)
        self.assertEqual(response.url, "/")

    def test_callback_left_to_view(self):
        """ A known state, no oidc_states at all (the view's login_failure) or another URL isn't intercepted """
        self.assertIsNone(self._callback_view(oidc_states={"abc": {}}))
        self.assertIsNone(self._callback_view())
        self.assertIsNone(self._callback_view(oidc_states={"other": {}}, url_name="index"))

    def test_rejected_token_on_oidc_path_redirects_to_root(self):
        request = self.factory.get("/oidc/callback/")
        response = self.middleware.process_exception(request, _http_error(400))
        self.assertEqual(response.status_code, 302)
        self.assertEqual(response.url, "/")

    def test_other_exceptions_are_left_to_django(self):
        request = self.factory.get("/oidc/callback/")
        for exception in [SuspiciousOperation("state mismatch"), _http_error(500), ValueError("bug")]:
            with self.subTest(exception=exception):
                self.assertIsNone(self.middleware.process_exception(request, exception))

        self.assertIsNone(self.middleware.process_exception(self.factory.get("/snpdb/"), _http_error(400)))


@override_settings(**_OIDC_SETTINGS)
class OIDCBrowserLoginRefusalTest(TestCase):
    """ Browser callback refusals return an inactive user (mozilla's login_failure) and show a message """

    def test_email_is_escaped_in_html_message(self):
        backend, request = _browser_login_backend()
        email = "o'brien&co@example.com"
        user = User.objects.create(username="oidc_wrong_env")
        claims = {"preferred_username": "oidc_wrong_env", "email": email, "sub": "abc",
                  "groups": ["/variantgrid/shariant_test"]}
        backend.create_or_update(user, claims)

        message = str(next(iter(get_messages(request))))
        self.assertIn("<i>o&#x27;brien&amp;co@example.com</i>", message)
        self.assertIn('<br/>Please try out test environment <a href="https://test.shariant.org.au">', message)

    def test_missing_groups_claim_deactivates(self):
        backend, _ = _browser_login_backend()
        user = User.objects.create(username="oidc_no_groups")
        backend.create_or_update(user, {"preferred_username": "oidc_no_groups", "email": "nogroups@example.com",
                                        "sub": "abc"})
        self.assertFalse(user.is_active)

    def test_refused_first_login_leaves_no_user(self):
        wrong_environment = {**_PROD_CLAIMS, "groups": ["/variantgrid/shariant_test"]}
        for claims, maintenance_mode in [(wrong_environment, False), (_PROD_CLAIMS, True)]:
            with self.subTest(maintenance_mode=maintenance_mode), override_settings(MAINTENANCE_MODE=maintenance_mode):
                backend, _ = _browser_login_backend()
                with patch("mozilla_django_oidc.auth.requests.get", return_value=_userinfo_response(claims)):
                    user = backend.get_or_create_user("access", "id", {})
                self.assertFalse(user.is_active)
                self.assertFalse(User.objects.filter(email=_PROD_CLAIMS["email"]).exists())

    def test_existing_user_without_labs_is_deactivated(self):
        backend, _ = _browser_login_backend()
        user = User.objects.create(username="oidc_user", email="oidc_user@example.com")
        with override_settings(OIDC_REQUIRED_GROUP=None):
            backend.create_or_update(user, {**_PROD_CLAIMS, "groups": ["/unrelated"]})
        user.refresh_from_db()
        self.assertFalse(user.is_active)


@override_settings(**_OIDC_SETTINGS, OIDC_API_EXTRA_CLIENT_IDS=["shariant-cli"])
class OIDCBearerTokenTest(TestCase):
    """ DRF's OIDCAuthentication path: no request on the backend, so refusals must be 401/403 rather than 500s """

    @staticmethod
    def _authenticate(claims, azp="shariant", aud="account"):
        access_token = jwt.encode({"azp": azp, "aud": aud}, "keycloak-signing-key-for-tests-only", algorithm="HS256")
        request = Request(RequestFactory().get("/classification/api/classifications/v3/record/",
                                               HTTP_AUTHORIZATION=f"Bearer {access_token}"))
        authentication = OIDCAuthentication(backend=VariantGridOIDCAuthenticationBackend())
        with patch("mozilla_django_oidc.auth.requests.get", return_value=_userinfo_response(claims)):
            return authentication.authenticate(request)

    def test_token_must_be_for_this_client(self):
        for azp, aud in [("shariant", "account"), ("shariant-cli", "account"), ("other", ["account", "shariant"])]:
            with self.subTest(azp=azp):
                user, _ = self._authenticate(_PROD_CLAIMS, azp=azp, aud=aud)
                self.assertTrue(user.is_active)

        with self.assertRaises(AuthenticationFailed):
            self._authenticate(_PROD_CLAIMS, azp="shariant-test")

    def test_refusals_are_403_without_creating_user(self):
        wrong_environment = {**_PROD_CLAIMS, "groups": ["/variantgrid/shariant_test", "/associations/org/lab"]}
        no_groups_claim = {k: v for k, v in _PROD_CLAIMS.items() if k != "groups"}
        for claims in [wrong_environment, no_groups_claim]:
            with self.subTest(groups=claims.get("groups")), self.assertRaises(PermissionDenied):
                self._authenticate(claims)

        with override_settings(MAINTENANCE_MODE=True), self.assertRaises(PermissionDenied):
            self._authenticate(_PROD_CLAIMS)
        self.assertFalse(User.objects.filter(email=_PROD_CLAIMS["email"]).exists())


class OIDCProviderLogoutTest(TestCase):

    @staticmethod
    def _request(session: dict):
        request = RequestFactory().post("/oidc/logout/")
        SessionMiddleware(lambda r: None).process_request(request)
        request.session.update(session)
        return request

    @override_settings(KEY_CLOAK_PROTOCOL_BASE="https://idp/protocol", LOGOUT_REDIRECT_URL="https://shariant")
    def test_password_login_skips_keycloak(self):
        self.assertEqual(provider_logout(self._request({})), "https://shariant")
        logout_url = provider_logout(self._request({"oidc_id_token": "token"}))
        self.assertTrue(logout_url.startswith("https://idp/protocol/logout?id_token_hint=token"))


@override_settings(OIDC_OP_AUTHORIZATION_ENDPOINT="https://idp/auth", OIDC_RP_CLIENT_ID="shariant")
class VariantGridSessionRefreshTest(TestCase):

    def test_only_api_prefixes_skip_refresh(self):
        middleware = VariantGridSessionRefresh(get_response=lambda request: None)
        factory = RequestFactory()
        for path in ["/api/v1/capabilities", "/classification/api/classifications/v3/record/"]:
            with self.subTest(path=path):
                self.assertFalse(middleware.is_refreshable_url(factory.get(path)))

        with patch.object(SessionRefresh, "is_refreshable_url", return_value=True):
            self.assertTrue(middleware.is_refreshable_url(factory.get("/variantopedia/view/api/")))


@override_settings(**_OIDC_SETTINGS)
class OIDCUserLookupTest(TestCase):
    """ filter_users_by_claims: the stored Keycloak sub wins, unlinked users are found by username or verified email,
        and a user linked to another sub is never taken over """

    def setUp(self):
        self.backend = VariantGridOIDCAuthenticationBackend()
        self.alice = User.objects.create(username="alice", email="alice@example.com")
        self.bob = User.objects.create(username="bob", email="bob@example.com")

    @staticmethod
    def _link(user, sub):
        UserSettingsOverride.objects.update_or_create(user=user, defaults={"oauth_sub": sub})

    def _lookup(self, **claims):
        return list(self.backend.filter_users_by_claims(claims))

    def test_sub_match_wins(self):
        self._link(self.alice, "sub-alice")
        # Renamed in Keycloak: still alice's account, not bob's
        self.assertEqual(self._lookup(sub="sub-alice", preferred_username="bob", email="bob@example.com",
                                      email_verified=True), [self.alice])

    def test_unlinked_user_found_by_username(self):
        """ Existing users with no stored sub still log in (create_or_update then stores it) """
        self.assertEqual(self._lookup(sub="sub-new", preferred_username="alice"), [self.alice])

    def test_email_match_needs_verified_email(self):
        claims = {"sub": "sub-new", "preferred_username": "someone_else", "email": "ALICE@example.com"}
        self.assertEqual(self._lookup(**claims), [])
        self.assertEqual(self._lookup(**claims, email_verified=False), [])
        self.assertEqual(self._lookup(**claims, email_verified=True), [self.alice])

    @patch("oidc_auth.backend.report_message")
    def test_user_linked_to_another_sub_is_relinked_with_warning(self, mock_report_message):
        """ A recreated Keycloak account (new sub, same username or verified email) gets the existing user """
        self._link(self.alice, "sub-alice")
        self.assertEqual(self._lookup(sub="sub-other", preferred_username="alice"), [self.alice])
        self.assertEqual(self._lookup(sub="sub-other", preferred_username="nobody", email="alice@example.com",
                                      email_verified=True), [self.alice])
        self.assertEqual(mock_report_message.call_count, 2)

