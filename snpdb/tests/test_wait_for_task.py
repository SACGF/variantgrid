import re
from unittest.mock import patch

from django.contrib.auth.models import User
from django.test import TestCase

from snpdb.views.views import wait_for_task_url


class WaitForTaskRedirectTest(TestCase):
    """ wait_for_task only redirects within the site """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.create_user(username="wait_for_task_user")

    def _get(self, url):
        self.client.force_login(self.user)
        return self.client.get(url)

    def test_other_site_refused(self):
        self.assertEqual(self._get(wait_for_task_url("no-such-task", 1000, "https://example.com/")).status_code, 400)

    def test_same_site_allowed(self):
        self.assertEqual(self._get(wait_for_task_url("no-such-task", 1000, "/snpdb/")).status_code, 200)

    @patch("snpdb.views.views.AsyncResult")
    def test_finished_task_redirects_after_proxy_merges_slashes(self, mock_async_result):
        """ nginx merges '//' in paths (merge_slashes), which used to strip redirect_url's leading '/' (#2970) """
        mock_async_result.return_value.successful.return_value = True
        redirect_url = "/snpdb/cohort/gene_counts/matrix/1/damage/2"
        path, query = wait_for_task_url("task-id", 2000, redirect_url).split("?")
        proxied_url = re.sub("/{2,}", "/", path) + "?" + query

        response = self._get(proxied_url)
        self.assertEqual(response.status_code, 302)
        self.assertEqual(response["Location"], redirect_url)
