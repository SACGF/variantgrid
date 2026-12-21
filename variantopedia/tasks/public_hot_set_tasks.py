import celery

from variantopedia.public_hot_set import update_public_hot_set


@celery.shared_task(queue='db_workers')
def update_public_hot_set_task():
    update_public_hot_set()
