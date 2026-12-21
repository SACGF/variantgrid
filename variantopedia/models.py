"""
PublicHotPage: the gene and variant pages in the public pages hot set (#3040), which robots.txt lets search engines
into and sitemap.xml lists. Chosen by variantopedia/public_hot_set.py:update_public_hot_set.
"""
from django.db import models


class PublicHotPageKind(models.TextChoices):
    GENE = "G", "Gene"
    VARIANT = "V", "Variant"


class PublicHotPage(models.Model):
    kind = models.CharField(max_length=1, choices=PublicHotPageKind.choices)
    key = models.TextField()  # gene symbol, or allele pk
    path = models.TextField(unique=True)
    added = models.DateTimeField(auto_now_add=True)
    last_selected = models.DateTimeField()

    class Meta:
        unique_together = ("kind", "key")

    def __str__(self):
        return f"{self.get_kind_display()} {self.key}"
