"""
WSGI config for variantgrid project.

This module contains the WSGI application used by Django's development server
and any production WSGI deployments. It should expose a module-level variable
named ``application``. Django's ``runserver`` and ``runfcgi`` commands discover
this application via the ``WSGI_APPLICATION`` setting.

Usually you will have the standard Django WSGI application here, but it also
might make sense to replace the whole Django WSGI application with a custom one
that later delegates to the Django one. For example, you could introduce WSGI
middleware here, or combine a Django application with an application of another
framework.

"""
import os

from django.conf import settings
from django.core.wsgi import get_wsgi_application
from django.db.backends.signals import connection_created
from django.dispatch import receiver

from manual.squashed_history import refuse_to_serve_old_history
from snpdb.public_shares import refuse_to_serve_unmoved_public_shares

# We defer to a DJANGO_SETTINGS_MODULE already in the environment. This breaks
# if running multiple sites in the same mod_wsgi process. To fix this, use
# mod_wsgi daemon mode with each site in its own daemon process, or use
# os.environ["DJANGO_SETTINGS_MODULE"] = "variantgrid.settings"
os.environ.setdefault("DJANGO_SETTINGS_MODULE", "variantgrid.settings")
os.environ.setdefault("MPLBACKEND", "Agg")

# This application object is used by any WSGI server configured to use this
# file. This includes Django's development server, if the WSGI_APPLICATION
# setting points here.
application = get_wsgi_application()
refuse_to_serve_old_history()  # Pre-squash database: upgrade through branch migration_checkpoint (#736)
refuse_to_serve_unmoved_public_shares()  # Public pages on before owners' 'public' shares were moved (#3038)

# Apply WSGI middleware here.
# from helloworld.wsgi import HelloWorldApplication
# application = HelloWorldApplication(application)


@receiver(connection_created)
def setup_postgres(connection, **kwargs):  # pylint: disable=unused-argument
    if connection.vendor != 'postgresql':
        return

    # Global statement timeout backstop for all connections (see DATABASE_STATEMENT_TIMEOUT_SECONDS)
    timeout_ms = settings.DATABASE_STATEMENT_TIMEOUT_SECONDS * 1000
    with connection.cursor() as cursor:
        cursor.execute("SET statement_timeout TO %s;", [timeout_ms])
