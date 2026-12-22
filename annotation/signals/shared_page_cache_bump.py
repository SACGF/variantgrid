"""
Drops every shared page cache entry (library/django_utils/shared_page_cache.py) once a change to the annotation
versions commits: a new AnnotationVersion (any sub-version moved on), a VariantAnnotationVersion changing status, or
an annotation pipeline version registered. Pages cached with shared_page_cache show data that comes from these.
"""
from django.db import transaction
from django.db.models.signals import post_save
from django.dispatch import receiver

from annotation.models.models_annotation_run import AnnotationPipelineVersion
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.models.models_version import VariantAnnotationVersion
from library.django_utils.shared_page_cache import bump_shared_page_cache_version


@receiver(post_save, sender=AnnotationVersion)
@receiver(post_save, sender=VariantAnnotationVersion)
@receiver(post_save, sender=AnnotationPipelineVersion)
def annotation_version_post_save_handler(sender, instance, **kwargs):  # pylint: disable=unused-argument
    transaction.on_commit(bump_shared_page_cache_version)
