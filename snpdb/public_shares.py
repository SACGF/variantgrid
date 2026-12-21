"""
Whether this database's `public` shares are safe to show without a login (#3038). Until a deployment has public pages,
every user is in both `public` and `logged_in_users`, so owners shared with `public` meaning "every user".
`manage.py move_public_shares --apply` moves those shares to `logged_in_users` and records PUBLIC_SHARES_MOVED; a
deployment with settings.PUBLIC_PAGES on that has not run it would show them to anyone.

Entry points: record_public_shares_moved (the command), refuse_to_serve_unmoved_public_shares (wsgi.py, so gunicorn
and runserver stop at startup rather than serve them) and the check behind it, public_shares_unsafe_to_serve.
"""
from django.apps import apps
from django.db import DatabaseError, connections

from library.django_utils import public_pages_enabled
from library.git import Git

PUBLIC_SHARES_MOVED = "public-shares-moved"
MOVE_PUBLIC_SHARES_COMMAND = "python3 manage.py move_public_shares --apply"


def _manual_gate_satisfied():
    """ Looked up rather than imported: wsgi.py imports this module before the app registry is ready """
    return apps.get_model("manual", "ManualGateSatisfied")


def record_public_shares_moved(note: str):
    _manual_gate_satisfied().objects.create(name=PUBLIC_SHARES_MOVED, note=note, source_version=Git().hash)


def public_shares_moved() -> bool:
    return _manual_gate_satisfied().is_satisfied(PUBLIC_SHARES_MOVED)


def public_shares_unsafe_to_serve() -> bool:
    return public_pages_enabled() and not public_shares_moved()


def refuse_to_serve_unmoved_public_shares(using: str = "default"):
    try:
        unsafe = public_shares_unsafe_to_serve()
    except DatabaseError:
        return  # Database down - the services fail on their own
    finally:
        connections[using].close()  # Opened in the parent: gunicorn forks workers from it
    if unsafe:
        raise RuntimeError("settings.PUBLIC_PAGES is on, but what owners shared with 'public' (meaning every "
                           "logged-in user) has not been moved, so public pages would show it to anyone. Run "
                           f"'{MOVE_PUBLIC_SHARES_COMMAND}', then restart.")
