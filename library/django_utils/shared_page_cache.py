"""
One cache entry shared by every user for a page whose body doesn't depend on who asks (#2655).

`cache_page` can't do this: LoginRequiredMiddleware reads the session before the view runs, so SessionMiddleware adds
`Vary: Cookie` and `cache_page` stores one copy per session. `shared_page_cache` keys on the URL (plus whatever its
`key_fn` returns, the version counter and the deployed commit) and ignores Vary. What makes sharing safe is the guard: while the view runs and its template
renders, `request.user` is swapped for a proxy that records every read, and the response is stored only when nothing
read the user, the session, the CSRF token or the messages to show. A page that reads any of them is served uncached
and logged, never shared.

Entry points:
- shared_page_cache(key_fn=None, timeout=DAY_SECS): the view decorator. key_fn(request, *args, **kwargs) runs before
  the guard, so it may read the user; what it returns goes into the key (eg the user's genome build).
- visitor_page_cache(timeout=HOUR_SECS): for a page whose logged-in form is personal but whose visitor form (#1360) is
  the same for every visitor. Only requests without a login are cached. Reading request.user is then harmless - it is
  the same AnonymousUser each time - so the guard is only about the session, the CSRF token and the messages.
- shared_page_cache_version / bump_shared_page_cache_version: a counter in every key; bumping it drops every entry
  (annotation/signals/shared_page_cache_bump.py on a new annotation version, `manage.py bump_shared_page_cache`).
- recording_user_reads(request): the guard on its own, which `vg page --user-reads` uses to audit a candidate page.
"""
import logging
import os
import sys
from collections import defaultdict
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from functools import wraps
from typing import Optional

import django
from django.conf import settings
from django.contrib import messages
from django.core.cache import cache
from django.http import HttpRequest, HttpResponse
from django.template.base import Node
from django.template.response import SimpleTemplateResponse
from django.utils.cache import patch_cache_control
from django.utils.encoding import iri_to_uri

from library.constants import DAY_SECS, HOUR_SECS
from library.utils.hash_utils import md5sum_str

SHARED_PAGE_CACHE_VERSION_KEY = "shared_page_cache_version"
# What recording_user_reads reports besides attributes of the user
PER_VISITOR_READS = {"session", "csrf_token", "messages"}
_DJANGO_DIR = os.path.dirname(os.path.abspath(django.__file__))


@dataclass(frozen=True)
class UserRead:
    """ What was read (a user attribute, or 'session' / 'csrf_token' / 'messages') and from where """
    what: str
    python_location: str = ""
    template_location: str = ""


@dataclass
class UserReads:
    reads: list[UserRead] = field(default_factory=list)

    def __bool__(self):
        return bool(self.reads)

    def by_location(self) -> list[str]:
        """ One line per place the user was read, with what was read there """
        what_by_location: dict[str, dict[str, None]] = defaultdict(dict)
        for read in self.reads:
            location = " ".join(loc for loc in (read.template_location, read.python_location) if loc) or "(request)"
            what_by_location[location][read.what] = None
        return [f"{location}: {', '.join(what)}" for location, what in what_by_location.items()]


def _repo_relative(filename: str) -> str:
    base_dir = str(settings.BASE_DIR)
    if filename.startswith(base_dir):
        return os.path.relpath(filename, base_dir)
    return filename


def _read_locations() -> tuple[str, str]:
    """ The innermost frame outside Django and this module, and the innermost template node being rendered """
    python_location = ""
    template_location = ""
    frame = sys._getframe(2)  # pylint: disable=protected-access
    while frame and not (python_location and template_location):
        filename = frame.f_code.co_filename
        # type() rather than isinstance(): a frame's self may be the recorder, whose __class__ is itself a read
        if not template_location and issubclass(type(node := frame.f_locals.get("self")), Node):
            if (origin := getattr(node, "origin", None)) and (token := getattr(node, "token", None)):
                template_location = f"{origin.template_name}:{token.lineno}"
        if not python_location and filename != __file__ and not filename.startswith(_DJANGO_DIR):
            python_location = f"{_repo_relative(filename)}:{frame.f_lineno}"
        frame = frame.f_back
    return python_location, template_location


class UserReadRecorder:
    """ Stands in for request.user and records every read, then answers as the user would. isinstance() and the ORM
        see the user's class, so a view that reads the user still works - its response just isn't shared """

    def __init__(self, user, reads: UserReads):
        object.__setattr__(self, "_recorder_user", user)
        object.__setattr__(self, "_recorder_reads", reads)

    def _record(self, what: str):
        python_location, template_location = _read_locations()
        reads = object.__getattribute__(self, "_recorder_reads")
        reads.reads.append(UserRead(what, python_location, template_location))
        return object.__getattribute__(self, "_recorder_user")

    def __getattribute__(self, name):
        if name in ("_record", "_recorder_user", "_recorder_reads"):
            return object.__getattribute__(self, name)
        user = object.__getattribute__(self, "_record")(name)
        return getattr(user, name)

    def __setattr__(self, name, value):
        setattr(self._record(name), name, value)

    def __bool__(self):
        return bool(self._record("__bool__"))

    def __eq__(self, other):
        return self._record("__eq__") == other

    def __hash__(self):
        return hash(self._record("__hash__"))

    def __str__(self):
        return str(self._record("__str__"))

    def __repr__(self):
        return repr(self._record("__repr__"))


def _messages_used(request: HttpRequest) -> bool:
    storage = getattr(request, "_messages", None)
    return bool(storage is not None and storage.used)


@contextmanager
def recording_user_reads(request: HttpRequest) -> Iterator[UserReads]:
    """ Records what reads the user while the block runs: request.user (swapped for UserReadRecorder),
        request.session, the CSRF token and the messages framework. Render a TemplateResponse inside the block """
    reads = UserReads()
    original_user = getattr(request, "user", None)
    session = getattr(request, "session", None)
    session_accessed = session.accessed if session is not None else False
    csrf_needs_update = request.META.get("CSRF_COOKIE_NEEDS_UPDATE", False)
    messages_used = _messages_used(request)

    request.user = UserReadRecorder(original_user, reads)
    if session is not None:
        session.accessed = False  # LoginRequiredMiddleware already loaded it
    request.META["CSRF_COOKIE_NEEDS_UPDATE"] = False
    try:
        yield reads
    finally:
        request.user = original_user
        if session is not None:
            if session.accessed:
                reads.reads.append(UserRead("session"))
            session.accessed = session.accessed or session_accessed
        if request.META.get("CSRF_COOKIE_NEEDS_UPDATE"):
            reads.reads.append(UserRead("csrf_token"))
        else:
            request.META["CSRF_COOKIE_NEEDS_UPDATE"] = csrf_needs_update
        if not messages_used and _messages_used(request):
            reads.reads.append(UserRead("messages"))


def shared_page_cache_version() -> int:
    return cache.get(SHARED_PAGE_CACHE_VERSION_KEY) or 1


def bump_shared_page_cache_version() -> int:
    """ Every shared page entry is keyed on this, so bumping it drops them all (they expire unread) """
    cache.add(SHARED_PAGE_CACHE_VERSION_KEY, 1, timeout=None)
    return cache.incr(SHARED_PAGE_CACHE_VERSION_KEY)


def _queued_messages(request: HttpRequest) -> list:
    storage = getattr(request, "_messages", None)
    return list(getattr(storage, "_queued_messages", []))


def _page_cache_key(request: HttpRequest, kind: str, extra: str = "") -> str:
    url = iri_to_uri(request.build_absolute_uri())
    # GIT_HASH: a page cached before a deploy names the old templates' static files
    return f"{kind}:{shared_page_cache_version()}:{md5sum_str(f'{settings.GIT_HASH}|{url}|{extra}')}"


def visitor_page_cache(timeout: int = HOUR_SECS):
    """ Serves a visitor's GET from one entry per URL, with the Cache-Control that lets nginx's public_pages zone
        (config/nginx.conf) store it too. A logged-in user's request goes straight to the view """

    def decorator(view_func):
        @wraps(view_func)
        def wrapper(request: HttpRequest, *args, **kwargs):
            if request.method != "GET" or request.user.is_authenticated:
                return view_func(request, *args, **kwargs)

            key = _page_cache_key(request, "visitor_page")
            if cached := cache.get(key):
                response = HttpResponse(cached["content"], content_type=cached["content_type"])
            else:
                with recording_user_reads(request) as user_reads:
                    response = view_func(request, *args, **kwargs)
                    if isinstance(response, SimpleTemplateResponse):  # a TemplateView's isn't rendered yet
                        response.render()
                per_visitor = {read.what for read in user_reads.reads} & PER_VISITOR_READS
                if per_visitor:
                    logging.warning("visitor_page_cache: not storing %s, it read: %s", request.path,
                                    ", ".join(sorted(per_visitor)))
                if per_visitor or response.status_code != 200 or response.streaming or response.cookies:
                    return response
                cache.set(key, {"content": response.content, "content_type": response["Content-Type"]}, timeout)
            patch_cache_control(response, max_age=timeout)
            return response
        return wrapper
    return decorator


def shared_page_cache(key_fn: Optional[Callable[..., str]] = None, timeout: int = DAY_SECS):
    """ Serves a GET from one entry shared by all users, keyed on the URL, key_fn(request, *args, **kwargs) and the
        version counter. The response is stored only if it is a 200 the guard (recording_user_reads) found no user
        reads in; otherwise it is returned as rendered and the reads are logged. Messages the view adds (warnings
        about the object) are stored with the page and added again on each hit """

    def decorator(view_func):
        @wraps(view_func)
        def wrapper(request: HttpRequest, *args, **kwargs):
            if request.method != "GET":
                return view_func(request, *args, **kwargs)

            extra = key_fn(request, *args, **kwargs) if key_fn else ""
            key = _page_cache_key(request, "shared_page", extra)
            if cached := cache.get(key):
                for level, message, extra_tags in cached["messages"]:
                    messages.add_message(request, level, message, extra_tags=extra_tags)
                return HttpResponse(cached["content"], content_type=cached["content_type"])

            messages_before = len(_queued_messages(request))
            with recording_user_reads(request) as reads:
                response = view_func(request, *args, **kwargs)
                if hasattr(response, "render") and not getattr(response, "is_rendered", True):
                    response.render()

            if reads:
                logging.warning("shared_page_cache: not storing %s, it read the user: %s",
                                request.path, "; ".join(reads.by_location()[:5]))
            elif response.status_code == 200 and not response.streaming and not response.cookies:
                added_messages = [(m.level, m.message, m.extra_tags)
                                  for m in _queued_messages(request)[messages_before:]]
                cache.set(key, {"content": response.content,
                                "content_type": response["Content-Type"],
                                "messages": added_messages}, timeout)
            return response
        return wrapper
    return decorator
