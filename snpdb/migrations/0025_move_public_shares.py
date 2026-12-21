from django.conf import settings
from django.db import migrations

from manual.operations.manual_operations import ManualOperation


def _test_public_pages_enabled(apps):
    """ Where public pages are on, gunicorn refuses to start until move_public_shares has run (#3038) """
    return any(settings.PUBLIC_PAGES.values())


class Migration(migrations.Migration):

    dependencies = [
        ('manual', '0001_initial'),
        ('snpdb', '0024_one_off_retry_refused_allele_merges'),
    ]

    operations = [
        ManualOperation.operation_manage(["move_public_shares", "--apply"], test=_test_public_pages_enabled),
    ]
