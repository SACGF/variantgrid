"""
View helpers: is_ajax, render_ajax_view (a template rendered bare for an AJAX load, or wrapped in
snpdb/embedded_ajax.html when opened as a page), view_to_string (a resolved view's dotted name) and
login_not_required_include (a third-party URLconf that LoginRequiredMiddleware must let through),
public_page (a view shown without a login only where the deployment's PUBLIC_PAGES turns it on, #3039),
public_fragment (the same for the ajax endpoints a public page loads) and is_visitor.
"""
import inspect
from functools import wraps
from importlib import import_module

from django.conf import settings
from django.contrib.auth.decorators import login_not_required
from django.contrib.auth.middleware import LoginRequiredMiddleware
from django.core.exceptions import ImproperlyConfigured
from django.http import HttpRequest, HttpResponse
from django.shortcuts import render
from django.template.loader import render_to_string
from django.urls import URLPattern, URLResolver, include


def is_ajax(request: HttpRequest):
    return request.META.get('HTTP_X_REQUESTED_WITH') == 'XMLHttpRequest'


def render_ajax_view(
        request: HttpRequest,
        template_name: str,
        context: dict) -> HttpResponse:
    if not context:
        context = {}
    if is_ajax(request):
        context['render_mode'] = 'ajax'
        return render(request, template_name, context)
    else:
        context['render_mode'] = 'embedded'
        text = render_to_string(template_name, context, request=request)
        return render(request, "snpdb/embedded_ajax.html", {"embedded_content": text})


def view_to_string(view) -> str:
    """ This isn't fast so don't use this for anything other than displaying info in
        error pathways or something """
    v=inspect.unwrap(view)

    vc=getattr(v,'view_class',None)
    if vc is not None:
        m=vc.__module__
        n=vc.__name__
        return f'{m}.{n}'

    if inspect.ismethod(v):
        c=v.__self__.__class__
        return f'{c.__module__}.{c.__name__}.{v.__name__}'

    if inspect.isfunction(v):
        return f'{v.__module__}.{v.__qualname__}'

    if hasattr(v,'__class__') and callable(v):
        c=v.__class__
        return f'{c.__module__}.{c.__name__}'

    return repr(v)


def _mark_login_not_required(url_patterns):
    for entry in url_patterns:
        if isinstance(entry, URLResolver):
            _mark_login_not_required(entry.url_patterns)
        elif isinstance(entry, URLPattern):
            login_not_required(entry.callback)


def login_not_required_include(urlconf_module: str):
    """ include() for a third-party URLconf (registration, OIDC) whose views must be reachable before login """
    urlconf = import_module(urlconf_module)
    _mark_login_not_required(urlconf.urlpatterns)
    return include(urlconf)


def is_visitor(request: HttpRequest) -> bool:
    """ Someone without a login, on a public page """
    return not request.user.is_authenticated


def _login_not_required_where_public(view_func, pages: tuple[str, ...]):
    for page in pages:
        if page not in settings.PUBLIC_PAGES:
            raise ImproperlyConfigured(f"'{page}': no such key in settings.PUBLIC_PAGES")

    @login_not_required
    @wraps(view_func)
    def wrapper(request, *args, **kwargs):
        if is_visitor(request) and not any(settings.PUBLIC_PAGES.get(page, False) for page in pages):
            return LoginRequiredMiddleware(lambda _request: None).handle_no_permission(request, view_func)
        return view_func(request, *args, **kwargs)
    return wrapper


def public_fragment(*pages: str):
    """ Decorates an ajax endpoint that a public page loads: answers a visitor where any of `pages` is on. Unlike
        public_page it isn't a page of its own, so it isn't counted as a page view or given the hot set's headers.
        Every view using this is listed in library/tests/test_anonymous_urls.py """
    def decorator(view_func):
        return _login_not_required_where_public(view_func, pages)
    return decorator


def public_page(page: str):
    """ Decorates a view an anonymous visitor may see, on deployments whose settings.PUBLIC_PAGES turns `page` on.
        Elsewhere an anonymous request gets the same login redirect as any other view, so a public view can't leak
        onto a deployment that never asked for it. Every view using this is listed in
        library/tests/test_anonymous_urls.py """
    def decorator(view_func):
        wrapper = _login_not_required_where_public(view_func, (page,))
        wrapper.public_page = page  # eventlog/middleware.py:PublicPageViewsMiddleware records anonymous views of it
        return wrapper
    return decorator
