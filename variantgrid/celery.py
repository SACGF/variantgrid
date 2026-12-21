# noinspection HttpUrlsUsage
"""
    Set default Django settings module for the 'celery' program. Setup as per:
    http://celery.readthedocs.org/en/latest/django/first-steps-with-django.html
"""

import faulthandler
import logging
import os
import re
import resource
import sys
from datetime import datetime
from time import sleep

import celery
import rollbar
from celery import Celery
from celery.schedules import crontab
from django.conf import settings

from library.constants import HOUR_SECS, MINUTE_SECS
from library.django_utils import public_pages_enabled
from library.django_utils.rollbar_middleware import RollbarIgnoreException

os.environ.setdefault('DJANGO_SETTINGS_MODULE', 'variantgrid.settings')


app = Celery('variantgrid')

# Using a string here means the worker will not have to
# pickle the object when using Windows.
app.config_from_object('django.conf:settings', namespace='CELERY')
app.autodiscover_tasks(lambda: settings.INSTALLED_APPS)

app.conf.timezone = settings.TIME_ZONE

app.conf.beat_schedule = {}

# Runs Sync as declared in the Sync table
# As of 2019-July it's only uploading to shariant
SYNC_DETAILS = getattr(settings, "SYNC_DETAILS", {})
if SYNC_DETAILS and any(sd["enabled"] for sd in SYNC_DETAILS.values()):
    app.conf.beat_schedule['sync_data'] = {
        'task': 'sync.tasks.sync_tasks.sync_all',
        'schedule': HOUR_SECS,
    }

# Condition text automatch sweep (#1780): publishing flags ConditionTexts (pending_automatch)
# instead of calling the external Monarch search API in the request; this drains the flags, and
# skips while a bulk import is ongoing so a sync's worth is handled as one deduped batch afterwards.
app.conf.beat_schedule['condition-text-automatch'] = {
    'task': 'classification.tasks.condition_text_automatch_task.condition_text_automatch_task',
    'schedule': MINUTE_SECS * 5,
}

# Reclassification timelines (issue #1523): the analytics page builds what it can in the request,
# this picks up anything left over, e.g. the morning after a large sync.
app.conf.beat_schedule['reclassification-events-update'] = {
    'task': 'classification.tasks.classification_reclassification_tasks.reclassification_events_update',
    'schedule': crontab(hour=3, minute=30),
}

# Exports read citations from the database rather than calling Entrez mid-download (#1687)
app.conf.beat_schedule['prefetch-classification-citations'] = {
    'task': 'classification.tasks.classification_citation_tasks.prefetch_classification_citations',
    'schedule': crontab(hour=2, minute=30),
}

# Public pages hot set (#3040): what robots.txt and sitemap.xml let search engines into
if public_pages_enabled():
    app.conf.beat_schedule['update-public-hot-set'] = {
        'task': 'variantopedia.tasks.public_hot_set_tasks.update_public_hot_set_task',
        'schedule': crontab(hour=4, minute=15),
    }

app.conf.beat_schedule['notify-server-status'] = {
    'task': 'variantopedia.tasks.server_status_tasks.notify_server_status',
    'schedule': crontab(hour=19, minute=0),
}

# Analysis node backlog drain + scheduler safety-net (issue #346): reclaims leases abandoned by
# dead workers and dispatches DIRTY nodes nobody has kicked off, throttled to whatever capacity
# the analyses people are actively using leave spare.
app.conf.beat_schedule['dispatch-analysis-backlog'] = {
    'task': 'analysis.tasks.analysis_update_tasks.dispatch_analysis_backlog',
    'schedule': MINUTE_SECS,
}

# Annotation dispatcher safety-net (issue #2667): no-arg sweep of all ACTIVE VAVs. Reclaims leases
# abandoned by dead annotation workers and launches any pending work that freed capacity can now take
# (merged into bigger batches under load). Cheap fast-exit when nothing is dispatchable.
app.conf.beat_schedule['dispatch-annotation-runs'] = {
    'task': 'annotation.tasks.annotation_scheduler_task.dispatch_annotation_runs',
    'schedule': MINUTE_SECS,
}

# Extraction references parked by a VCF or link call that arrived before the extraction existed
app.conf.beat_schedule['reconcile-pending-extractions'] = {
    'task': 'patients.tasks.extraction_matching_tasks.reconcile_pending_extractions',
    'schedule': HOUR_SECS,
}

# Condition texts whose automatch fell back to local terms because the Monarch search failed (#1744)
app.conf.beat_schedule['retry-failed-condition-text-automatch'] = {
    'task': 'classification.tasks.condition_text_automatch_task.retry_failed_condition_text_automatch',
    'schedule': HOUR_SECS,
}

# Classification import runs whose client stopped sending, so the work deferred while they ran catches up
app.conf.beat_schedule['close-abandoned-classification-import-runs'] = {
    'task': 'classification.tasks.classification_import_task.close_abandoned_classification_import_runs_task',
    'schedule': MINUTE_SECS * 5,
}

# Imports whose worker was killed from outside stay PROCESSING with a lapsed lease (#2188); time them out so
# the retry buttons offer them. Cheap: one indexed query when nothing has lapsed.
app.conf.beat_schedule['fail-stuck-upload-pipelines'] = {
    'task': 'upload.tasks.retry_upload_pipelines_task.fail_stuck_upload_pipelines_task',
    'schedule': MINUTE_SECS * 5,
}

if settings.API_REQUEST_LOG_DAYS:
    app.conf.beat_schedule['prune-api-request-log'] = {
        'task': 'eventlog.tasks.prune_api_request_log',
        'schedule': crontab(hour=3, minute=45),
    }

app.conf.beat_schedule['clear-old-node-export-cached-generated-files'] = {
    'task': 'analysis.tasks.analysis_grid_export_tasks.clear_old_node_export_cached_generated_files',
    'schedule': crontab(hour=3, minute=15),
}

# User awards (#1819)
if settings.USER_AWARDS_ENABLED and settings.USER_AWARDS_BADGES_ENABLED:
    app.conf.beat_schedule['user-awards-nightly'] = {
        'task': 'snpdb.tasks.user_award_tasks.update_user_awards',
        'schedule': HOUR_SECS * 24,
    }

# Weekly classification summary emails, to users who opted in
if settings.DISCORDANCE_EMAIL:
    app.conf.beat_schedule['discordance-emails-weekly'] = {
        'task': 'classification.tasks.classification_summary_email_tasks.send_summary_emails',
        'schedule': crontab(hour=10, minute=0, day_of_week='mon')
    }

# MME metrics resolve every eligible classification's profile, so precompute and cache them
if settings.MME_ENABLED:
    app.conf.beat_schedule['mme-refresh-metrics'] = {
        'task': 'mme.tasks.refresh_mme_metrics_task',
        'schedule': crontab(hour=2, minute=30),
    }

# All-vs-all sample relatedness (#393). Nightly rather than per-import: it globs every sample's
# .somalier file, so it only makes sense once the day's imports have all extracted.
if settings.SOMALIER["enabled"] and settings.SOMALIER["all_samples_relate_hour"] is not None:
    app.conf.beat_schedule['somalier-all-samples-relate'] = {
        'task': 'snpdb.tasks.somalier_tasks.somalier_all_samples',
        'schedule': crontab(hour=settings.SOMALIER["all_samples_relate_hour"], minute=0),
    }

# Server monitoring tasks - send RollBar warnings
if settings.SERVER_MIN_DISK_WARNING_GIGS:
    app.conf.beat_schedule['warn-low-disk-space'] = {
        'task': 'variantgrid.tasks.server_monitoring_tasks.warn_low_disk_space',
        'schedule': HOUR_SECS,
    }

# Ping an uptime service monitor every 30 minutes to say the schedular is still running
if settings.HEARTBEAT_URL:
    app.conf.beat_schedule['heartbeat'] = {
        'task': 'variantgrid.tasks.server_monitoring_tasks.heartbeat',
        'schedule': MINUTE_SECS * 30,
    }


@app.task(bind=True)
def debug_task(self):
    logging.info('Request: %r', self.request)


@app.task(bind=True)
def sleep_task(self, seconds: int):
    logging.info('Sleeping for %d seconds', seconds)
    sleep(seconds)
    logging.info('Finished sleeping!')


@app.task(bind=True)
def fail_task(self):
    raise RollbarIgnoreException("Born to lose, I've lived my life in vain")


# Rollbar https://github.com/rollbar/rollbar-celery-example
rollbar.init(**settings.ROLLBAR)


def celery_base_data_hook(request, data):
    data['framework'] = 'celery'


rollbar.BASE_DATA_HOOK = celery_base_data_hook


def _celery_worker_queues() -> set:
    """ Queues this worker serves, parsed from the -Q/--queues argv it was started with (inherited
        by forked pool children). Empty set => none specified, i.e. the worker serves all queues. """
    queues = set()
    argv = sys.argv
    for i, arg in enumerate(argv):
        if arg in ("-Q", "--queues") and i + 1 < len(argv):
            queues.update(q for q in argv[i + 1].split(",") if q)
        elif arg.startswith("--queues="):
            queues.update(q for q in arg.split("=", 1)[1].split(",") if q)
    return queues


@celery.signals.worker_process_init.connect
def limit_worker_address_space(**kwargs):
    """ Cap a worker process's virtual address space (RLIMIT_AS) so a runaway allocation raises a
        catchable MemoryError in Python (update_node_task -> perma-fail + Rollbar) instead of the OS
        OOM-killer locking up the box. Per-queue via CELERY_WORKER_ADDRESS_SPACE_LIMIT_GB, and
        applied ONLY to workers dedicated to capped queues - so a worker that also runs uncapped work
        (e.g. VEP bulk inserts on annotation_workers) is never throttled. {} / unset => no limit.
        RLIMIT_AS caps VSZ (virtual), which overcounts RSS, so the limit must sit well above the
        worker's baseline or it MemoryErrors on warmup. """
    limits_gb = getattr(settings, "CELERY_WORKER_ADDRESS_SPACE_LIMIT_GB", None) or {}
    queues = _celery_worker_queues()
    if not limits_gb or not queues or not queues.issubset(limits_gb):
        return  # no limits, an all-queues worker, or a worker that also serves uncapped queues
    limit_gb = min(limits_gb[q] for q in queues)
    soft_limit = int(limit_gb * 1024 ** 3)
    _, hard = resource.getrlimit(resource.RLIMIT_AS)
    if hard != resource.RLIM_INFINITY:
        soft_limit = min(soft_limit, hard)
    resource.setrlimit(resource.RLIMIT_AS, (soft_limit, hard))
    logging.info("Worker RLIMIT_AS soft limit set to %.1f GB (queues=%s)",
                 soft_limit / 1024 ** 3, sorted(queues))


_FAULTHANDLER_FILENAME = re.compile(r"^faulthandler_(\d+)\.log$")


def _faulthandler_filename(fault_dir: str, pid: int) -> str:
    return os.path.join(fault_dir, f"faulthandler_{pid}.log")


def _pid_is_running(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        pass  # exists, owned by another user
    return True


def report_dead_worker_fault_dumps(fault_dir: str):
    """ Reports to Rollbar the stack each dead pool process left (an empty file means it exited or was
        SIGKILLed without one), then deletes it. Pool processes start together, so each file is claimed by
        rename and only one of them reports it """
    for filename in os.listdir(fault_dir):
        if not (m := _FAULTHANDLER_FILENAME.match(filename)):
            continue
        pid = int(m.group(1))
        if _pid_is_running(pid):
            continue
        path = os.path.join(fault_dir, filename)
        claimed_path = f"{path}.{os.getpid()}.reporting"
        try:
            os.rename(path, claimed_path)
        except FileNotFoundError:
            continue
        try:
            with open(claimed_path, errors="replace") as f:
                dump = f.read()
            if dump:
                crashed = datetime.fromtimestamp(os.path.getmtime(claimed_path)).isoformat()
                message = f"Celery pool process died: {dump.splitlines()[0]}"  # eg "Fatal Python error: Aborted"
                logging.error("%s (pid %d at %s)\n%s", message, pid, crashed, dump)
                rollbar.report_message(message, level="critical",
                                       extra_data={"pid": pid, "crashed": crashed, "stack": dump})
        finally:
            os.remove(claimed_path)


@celery.signals.worker_process_init.connect
def dump_stacks_on_fatal_signal(**kwargs):
    """ Native code dying (SIGABRT, SIGSEGV, SIGBUS, SIGFPE, SIGILL) leaves no Python traceback, and the
        daemonised worker's stderr is /dev/null - so each pool process has faulthandler write every thread's
        stack to its own file, which the next pool process to start reports """
    if not (fault_dir := settings.CELERY_WORKER_FAULTHANDLER_DIR):
        return
    os.makedirs(fault_dir, exist_ok=True)
    report_dead_worker_fault_dumps(fault_dir)
    faulthandler.enable(file=open(_faulthandler_filename(fault_dir, os.getpid()), "w"), all_threads=True)


@celery.signals.task_failure.connect
def on_task_failure(**kwargs):
    if exception := kwargs.get("exception"):
        if isinstance(exception, RollbarIgnoreException):
            return

    rollbar.report_exc_info(extra_data=kwargs)
