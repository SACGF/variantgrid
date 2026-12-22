from django.contrib import messages
from django.contrib.auth.models import AnonymousUser, User
from django.contrib.messages.storage.fallback import FallbackStorage
from django.contrib.sessions.backends.cache import SessionStore
from django.core.cache import cache
from django.http import HttpResponse
from django.middleware.csrf import get_token
from django.test import RequestFactory, TestCase

from library.django_utils.shared_page_cache import (
    bump_shared_page_cache_version,
    shared_page_cache,
    visitor_page_cache,
)


class SharedPageCacheTest(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.user_a = User.objects.create_user("shared_page_a")
        cls.user_b = User.objects.create_user("shared_page_b")

    def setUp(self):
        cache.clear()
        self.calls = 0

    def _get(self, view, user, path="/page"):
        request = RequestFactory().get(path)
        request.user = user
        request.session = SessionStore()
        request._messages = FallbackStorage(request)  # pylint: disable=protected-access
        return view(request), request

    def test_user_independent_page_rendered_once_for_two_users(self):
        @shared_page_cache()
        def view(request):
            self.calls += 1
            messages.add_message(request, messages.WARNING, "maps to 2 chromosomes")
            return HttpResponse("same for everyone")

        self._get(view, self.user_a)
        response, request_b = self._get(view, self.user_b)
        self.assertEqual(self.calls, 1)
        self.assertEqual(response.content, b"same for everyone")
        self.assertEqual([m.message for m in messages.get_messages(request_b)], ["maps to 2 chromosomes"])

        bump_shared_page_cache_version()
        self._get(view, self.user_b)
        self.assertEqual(self.calls, 2)

    def test_page_that_reads_the_user_is_not_shared(self):
        @shared_page_cache()
        def view(request):
            self.calls += 1
            return HttpResponse(f"hello {request.user.username}")

        self._get(view, self.user_a)
        response, _ = self._get(view, self.user_b)
        self.assertEqual(self.calls, 2)
        self.assertEqual(response.content, b"hello shared_page_b")

    def test_key_fn_value_gets_its_own_entry(self):
        """ key_fn may read the user (here, a stand-in for their default genome build): each value is its own entry """
        @shared_page_cache(key_fn=lambda request: "GRCh38" if request.user.username.endswith("b") else "GRCh37")
        def view(request):
            self.calls += 1
            return HttpResponse(str(self.calls))

        self._get(view, self.user_a)
        response, _ = self._get(view, self.user_b)
        self.assertEqual(self.calls, 2)
        self.assertEqual(response.content, b"2")
        response, _ = self._get(view, self.user_a)
        self.assertEqual(response.content, b"1")

    def test_visitor_page_shared_by_visitors_only(self):
        @visitor_page_cache()
        def view(request):
            self.calls += 1
            return HttpResponse(f"anonymous={request.user.is_anonymous}")

        self._get(view, AnonymousUser())
        response, _ = self._get(view, AnonymousUser())
        self.assertEqual(self.calls, 1)
        self.assertIn("max-age", response["Cache-Control"])

        response, _ = self._get(view, self.user_a)
        self.assertEqual(response.content, b"anonymous=False")
        self.assertNotIn("Cache-Control", response)

    def test_visitor_page_with_a_csrf_token_is_not_shared(self):
        @visitor_page_cache()
        def view(request):
            self.calls += 1
            return HttpResponse(get_token(request))

        self._get(view, AnonymousUser())
        response, _ = self._get(view, AnonymousUser())
        self.assertEqual(self.calls, 2)
        self.assertNotIn("Cache-Control", response)
