"""
Drops every page cached with shared_page_cache (library/django_utils/shared_page_cache.py) by bumping the version
counter in its keys - for a data change the automatic bumps (annotation/signals/shared_page_cache_bump.py) don't see.
"""
from django.core.management.base import BaseCommand

from library.django_utils.shared_page_cache import bump_shared_page_cache_version


class Command(BaseCommand):
    category = "maintenance"

    def handle(self, *args, **options):
        version = bump_shared_page_cache_version()
        self.stdout.write(f"Shared page cache version is now {version}: every cached page will be rendered again")
