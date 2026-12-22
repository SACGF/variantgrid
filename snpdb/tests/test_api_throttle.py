from unittest.mock import patch

from django.contrib.auth.models import User
from django.core.cache import cache
from django.test import TestCase
from django.urls import reverse

from snpdb.api_throttle import ClientAddressAnonRateThrottle


@patch.object(ClientAddressAnonRateThrottle, "THROTTLE_RATES", {"anon": "2/minute"})
class AnonRateThrottleTest(TestCase):
    """ The suite runs with no anonymous limit (default_settings), so each test sets one """

    def setUp(self):
        cache.clear()
        self.url = reverse("api_capabilities")

    def _status_codes(self, client, address: str, num_requests: int = 3) -> list[int]:
        return [client.get(self.url, HTTP_X_REAL_IP=address).status_code for _ in range(num_requests)]

    def test_anonymous_throttled(self):
        self.assertEqual(self._status_codes(self.client, "10.0.0.1"), [200, 200, 429])

    def test_anonymous_clients_counted_by_address(self):
        """ Behind nginx every request has the proxy's REMOTE_ADDR, so counting by it would throttle everyone together """
        self._status_codes(self.client, "10.0.0.1")
        self.assertEqual(self._status_codes(self.client, "10.0.0.2", num_requests=1), [200])

    def test_authenticated_not_throttled(self):
        self.client.force_login(User.objects.create_user("throttle_test_user"))
        self.assertEqual(self._status_codes(self.client, "10.0.0.1"), [200, 200, 200])
