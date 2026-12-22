"""
Re-chooses the public pages hot set (#3040) now, rather than waiting for the next ClinVar version: after turning on the gene
or variant public page, or changing PUBLIC_HOT_PINNED_GENES / PUBLIC_HOT_PINNED_ALLELES.
"""
from django.core.management import BaseCommand

from variantopedia.models import PublicHotPage
from variantopedia.public_hot_set import update_public_hot_set


class Command(BaseCommand):
    help = "Re-choose the public pages hot set (robots.txt and sitemap.xml)"

    def handle(self, *args, **options):
        update_public_hot_set()
        for kind, label in PublicHotPage._meta.get_field("kind").choices:
            count = PublicHotPage.objects.filter(kind=kind).count()
            self.stdout.write(f"{label}: {count} pages")
