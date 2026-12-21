"""
DRF throttle for anonymous API requests (#3041), the `DEFAULT_THROTTLE_CLASSES` in `REST_FRAMEWORK`.

Only requests DRF could not authenticate are counted, so API clients with a token, a session or a Keycloak
token are never throttled. Views that authenticate a caller themselves (MME peers by X-Auth-Token) see an
anonymous DRF user and are throttled by address like any other anonymous request.
"""
from axes.helpers import get_client_ip_address
from rest_framework.throttling import AnonRateThrottle


class ClientAddressAnonRateThrottle(AnonRateThrottle):
    """ DRF identifies a client by REMOTE_ADDR, which behind nginx is the proxy's for every request, so all
        anonymous callers would share one bucket. Use the address axes resolves (AXES_IPWARE_META_PRECEDENCE_ORDER,
        the X-Real-IP nginx sets) """

    def get_ident(self, request):
        return get_client_ip_address(request) or super().get_ident(request)
