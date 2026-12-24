"""
PublicHotSetRobotsMiddleware: a gene, variant or ontology term public page outside the public pages hot set (#3040,
variantopedia/public_hot_set.py) is sent with X-Robots-Tag noindex, nofollow - the header form of the robots meta tag,
added here rather than in the template so a page served from the shared page cache still carries the current answer.
A page in the hot set is indexed but sent with nofollow: most of what it links to is outside the set, or needs a login.
A person following a link still gets the page.
"""
from django.utils.encoding import escape_uri_path

from library.django_utils import public_pages_enabled
from variantopedia.public_hot_set import PUBLIC_PAGE_KEYS, is_hot_path

# No ontology term is in the hot set
NOINDEX_PUBLIC_PAGES = {*PUBLIC_PAGE_KEYS.values(), "ontology"}


class PublicHotSetRobotsMiddleware:

    def __init__(self, get_response):
        self.get_response = get_response

    def __call__(self, request):
        response = self.get_response(request)
        if getattr(request, "public_hot_set_page", False):
            hot = is_hot_path(escape_uri_path(request.path))
            response["X-Robots-Tag"] = "nofollow" if hot else "noindex, nofollow"
        return response

    @staticmethod
    def process_view(request, view_func, view_args, view_kwargs):
        if getattr(view_func, "public_page", None) in NOINDEX_PUBLIC_PAGES and public_pages_enabled():
            request.public_hot_set_page = True
