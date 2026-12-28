"""
robots.txt and sitemap.xml, generated from the public pages hot set (#3040, variantopedia/public_hot_set.py) on a
deployment with public pages. Without them robots.txt is the static file and there is no sitemap. With
settings.PUBLIC_PAGES_ALLOW_CRAWLERS off robots.txt disallows everything, and there is no sitemap either.
"""
from django.conf import settings
from django.contrib.auth.decorators import login_not_required
from django.http import Http404, HttpResponse
from django.shortcuts import render
from django.urls import reverse
from django.views.decorators.http import require_GET

from library.django_utils import public_pages_enabled
from variantopedia.public_hot_set import robots_txt, sitemap_lastmod, sitemap_paths


@login_not_required
@require_GET
def view_robots_txt(request):
    sitemap_url = request.build_absolute_uri(reverse("sitemap_xml"))
    return HttpResponse(robots_txt(sitemap_url), content_type="text/plain")


@login_not_required
@require_GET
def view_sitemap_xml(request):
    if not (public_pages_enabled() and settings.PUBLIC_PAGES_ALLOW_CRAWLERS):
        raise Http404("No public pages for crawlers")
    context = {
        "urls": [request.build_absolute_uri(path) for path in sitemap_paths()],
        "lastmod": sitemap_lastmod(),
    }
    return render(request, "variantopedia/sitemap.xml", context, content_type="application/xml")
