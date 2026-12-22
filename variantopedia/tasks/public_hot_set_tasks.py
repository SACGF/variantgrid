import celery

from library.django_utils import public_pages_enabled
from variantopedia.public_hot_set import update_public_hot_set


@celery.shared_task(queue='db_workers')
def update_public_hot_set_task():
    update_public_hot_set()


def clinvar_gene_counts_complete_handler(**kwargs):  # pylint: disable=unused-argument
    """ A new ClinVar version has been counted - re-choose from it """
    if public_pages_enabled():
        update_public_hot_set_task.si().apply_async()
