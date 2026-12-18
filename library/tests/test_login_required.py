from django.conf import settings
from django.contrib.auth.models import User
from django.http import HttpResponse
from django.test import TestCase, override_settings
from django.urls import path, reverse

from library.django_utils.view_utils import login_not_required_include, public_page


@public_page("gene")
def _public_gene_view(_request):
    return HttpResponse("gene page")


urlpatterns = [path("public_gene", _public_gene_view, name="test_public_gene")]


class LoginRequiredTest(TestCase):

    def test_plain_view_under_an_api_prefix_needs_login(self):
        """ Only the view decides - a non-DRF view under /classification/api/ is not public for its path """
        url = reverse("imported_allele_info_datatables")
        response = self.client.get(url)
        self.assertRedirects(response, f"{settings.LOGIN_URL}?next={url}", fetch_redirect_response=False)

    def test_staff_only(self):
        """ Anonymous users go to the site login, a logged-in non-staff user to the staff_only page """
        url = reverse("view_sequencer", kwargs={"pk": 1})
        response = self.client.get(url)
        self.assertRedirects(response, f"{settings.LOGIN_URL}?next={url}", fetch_redirect_response=False)

        self.client.force_login(User.objects.create_user("not_staff"))
        response = self.client.get(url)
        self.assertRedirects(response, reverse("staff_only"), fetch_redirect_response=False)

    @override_settings(ROOT_URLCONF=__name__)
    def test_public_page_answers_anonymously_only_when_switched_on(self):
        url = reverse("test_public_gene")
        with self.settings(PUBLIC_PAGES={"gene": False}):
            response = self.client.get(url)
            self.assertRedirects(response, f"{settings.LOGIN_URL}?next={url}", fetch_redirect_response=False)

            self.client.force_login(User.objects.create_user("logged_in"))
            self.assertEqual(self.client.get(url).status_code, 200)
            self.client.logout()

        with self.settings(PUBLIC_PAGES={"gene": True}):
            self.assertEqual(self.client.get(url).status_code, 200)

    def test_login_not_required_include_marks_nested_urlconfs(self):
        """ registration.backends.default.urls includes registration.auth_urls; OIDC is only mounted on Shariant """
        for urlconf_module in ("registration.backends.default.urls", "mozilla_django_oidc.urls"):
            urlconf, _app_name, _namespace = login_not_required_include(urlconf_module)
            with self.subTest(urlconf=urlconf_module):
                callbacks = self._all_callbacks(urlconf.urlpatterns)
                self.assertTrue(callbacks)
                for callback in callbacks:
                    self.assertFalse(callback.login_required)

    def _all_callbacks(self, url_patterns) -> list:
        callbacks = []
        for entry in url_patterns:
            if hasattr(entry, "url_patterns"):
                callbacks.extend(self._all_callbacks(entry.url_patterns))
            else:
                callbacks.append(entry.callback)
        return callbacks
