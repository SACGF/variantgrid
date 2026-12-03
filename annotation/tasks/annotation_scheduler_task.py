import logging
import os
from datetime import timedelta
from typing import Optional
from uuid import uuid4

import celery
from django.conf import settings
from django.core.cache import cache
from django.db import transaction
from django.db.models import Count, Exists, F, Max, OuterRef, Q
from django.utils import timezone

from annotation.annotation_version_querysets import get_variants_qs_for_annotation
from annotation.annotation_versions import (
    get_annotation_range_lock_and_unannotated_count,
    merge_pending_range_locks,
)
from annotation.celery_utils import worker_queue_slots
from annotation.models import (
    AnnotationRun,
    AnnotationStatus,
    VariantAnnotationPipelineType,
    VariantAnnotationVersion,
)
from annotation.models.models_annotation_run import AnnotationPipelineVersion, AnnotationRangeLock
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.pipelines import (
    PIPELINES,
    enabled_pipeline_types,
    get_pipeline,
    get_runner,
    worker_queue_pipeline_types,
)
from annotation.signals.manual_signals import (
    annotation_run_complete_signal,
    annotation_run_discarded_signal,
)
from annotation.tasks.annotate_variants import annotate_variants, import_annotation_run
from library.constants import HOUR_SECS, MINUTE_SECS
from library.log_utils import log_traceback, report_message
from library.utils.file_utils import DiskUsage, get_disk_usage_for_directory
from snpdb.enums import ImportStatus
from snpdb.models import VCF, GenomeBuild, JobsControl, Sample, Variant

# #1646: batch size for the count lane - how many uncounted runs one count_annotation_runs task takes.
# _dispatch_counts leases the batch, so a burst of dispatch cycles can't hand the same work out twice;
# at ~30ms per count a full batch is ~15s on a single db_worker. The rest drain over later cycles.
COUNT_KICK_BATCH = 500

# leased_by prefix for count-lane leases (mirrors the "dispatch:" worker_id convention). A count lease
# is not a run attempt: reclaim clears an expired one without failing or resetting the run, and the
# lane budgets ignore it (the batch occupies one db_worker, not a run slot).
COUNT_LEASE_PREFIX = "count:"

# #1670: the dispatcher runs on every run completion, so an unthrottled low-disk report would bury
# every other alert. Warn at most once an hour while the pause holds.
_LOW_DISK_REPORT_CACHE_KEY = "annotation_dispatch_low_disk_reported"
_LOW_DISK_REPORT_TTL = HOUR_SECS
# get_disk_usage_for_directory shells out to df, and the dispatcher runs on every run completion - so
# cache it briefly, as worker_queue_slots does with its celery inspect() broadcast. Free space over
# a minute moves by at most a fraction of one run's output, well inside the threshold's headroom.
_DISK_USAGE_CACHE_KEY = "annotation_dump_dir_disk_usage"
_DISK_USAGE_CACHE_TTL = MINUTE_SECS


def _annotation_dump_disk_usage() -> Optional[DiskUsage]:
    """ Usage of the ANNOTATION_VCF_DUMP_DIR filesystem, cached ~60s. """
    disk_usage = cache.get(_DISK_USAGE_CACHE_KEY)
    if disk_usage is None:
        disk_usage = get_disk_usage_for_directory(settings.ANNOTATION_VCF_DUMP_DIR)
        if disk_usage is None:
            return None
        cache.set(_DISK_USAGE_CACHE_KEY, disk_usage, _DISK_USAGE_CACHE_TTL)
    return disk_usage


def has_free_disk_for_annotation() -> bool:
    """ #1670: whether there is room on the ANNOTATION_VCF_DUMP_DIR filesystem to start another VEP run.

        Each run writes a variant dump plus a substantially larger annotated VCF, so dispatching into a
        nearly-full disk fills it, taking down everything else sharing that mount. Warning after the fact
        (warn_low_disk_space) does not prevent that, so the dispatcher declines to start new work.

        Only the VEP lane is gated. Runs already past VEP still import - that consumes no new space and
        releases their dump and annotated VCF on success, so the backlog drains the disk back to healthy
        rather than deadlocking on it.

        Unknown free space does not block: an unreadable path is a reason to keep annotating and let the
        existing warning fire, not to silently halt the pipeline. """
    min_gigs = settings.ANNOTATION_MIN_FREE_DISK_GIGS
    if not min_gigs:
        return True
    dump_dir = settings.ANNOTATION_VCF_DUMP_DIR
    disk_usage = _annotation_dump_disk_usage()
    if disk_usage is None:
        logging.warning("Couldn't determine free disk for '%s' - allowing annotation dispatch", dump_dir)
        return True
    if disk_usage.has_capacity(min_gigs):
        return True

    _, disk_message = disk_usage.as_status_message(min_gigs)
    msg = (f"Annotation dispatch paused - {dump_dir} is on a mount below "
           f"ANNOTATION_MIN_FREE_DISK_GIGS. {disk_message}. Runs already past VEP will still be "
           f"imported (freeing their dumps); no new VEP runs start until there is space.")
    logging.warning(msg)
    if cache.add(_LOW_DISK_REPORT_CACHE_KEY, True, _LOW_DISK_REPORT_TTL):
        report_message(message=msg, level='warning')
    return False


@celery.shared_task(queue='scheduling_single_worker')
def annotation_scheduler(status: str = None):
    """ Run on scheduling_single_worker queue to avoid race conditions.
        `status` is a VariantAnnotationVersion.Status value (default ACTIVE).
        Never operates on HISTORICAL VAVs. """
    if status is None:
        status = VariantAnnotationVersion.Status.ACTIVE
    if status == VariantAnnotationVersion.Status.HISTORICAL:
        raise ValueError("annotation_scheduler must not be run against HISTORICAL VariantAnnotationVersions")

    # No lock of its own: scheduling_single_worker has concurrency 1, which is what serialises this with the
    # dispatcher (and with the next scheduler kick from an upload)
    try:
        for genome_build in GenomeBuild.builds_with_annotation():
            annotation_version = AnnotationVersion.latest(genome_build, status=status, validate=False)
            if annotation_version is None:
                continue
            variant_annotation_version = annotation_version.variant_annotation_version
            if blocker := variant_annotation_version.get_annotation_run_blocker():
                # #1679: runs would only fail - make no range locks. Still kick the dispatcher
                # below so the import lane drains.
                logging.warning("annotation_scheduler: skipping %s - %s", variant_annotation_version, blocker)
            else:
                pipeline_versions = _scheduled_pipeline_versions(genome_build)
                _create_missing_runs(variant_annotation_version, pipeline_versions)
                while True:
                    range_lock = _handle_variant_annotation_version(variant_annotation_version, pipeline_versions)
                    if range_lock is None:
                        break
            # #2667: scheduler only creates pending state - the dispatcher decides what launches
            # (capacity-limited, merging the backlog first). Kick it for this VAV. The dispatcher
            # also fires the #1646 count tasks, so it is the single place that keeps counts moving.
            dispatch_annotation_runs.si(variant_annotation_version.pk).apply_async()
    except Exception:
        log_traceback()
        raise


def _scheduled_pipeline_versions(
        genome_build) -> dict[VariantAnnotationPipelineType, Optional[AnnotationPipelineVersion]]:
    """ #720: what each enabled pipeline schedules its runs against - the ACTIVE AnnotationPipelineVersion
        for a versioned pipeline, None for a VEP one (whose version is the range lock's
        VariantAnnotationVersion).

        A versioned pipeline with nothing ACTIVE is enabled but unregistered, so it is skipped rather than
        scheduled against nothing - the annotation runs page offers the button that registers it. """
    pipeline_versions = {}
    for pipeline_type in enabled_pipeline_types():
        runner = get_runner(pipeline_type)
        if not runner.supports_genome_build(genome_build):
            continue  # tool ships no annotations for this build - nothing to schedule against
        pipeline_version = None
        if runner.versioned:
            pipeline_version = AnnotationPipelineVersion.get_active(pipeline_type, genome_build)
            if pipeline_version is None:
                logging.warning("%s is enabled for %s but has no ACTIVE AnnotationPipelineVersion - run "
                                "create_new_annotation_pipeline_version to register the installed tool",
                                VariantAnnotationPipelineType(pipeline_type).label, genome_build)
                continue
        pipeline_versions[pipeline_type] = pipeline_version
    return pipeline_versions


def _handle_range_lock(range_lock, pipeline_versions):
    for pipeline_type, pipeline_version in pipeline_versions.items():
        annotation_run, _ = AnnotationRun.objects.get_or_create(annotation_range_lock=range_lock,
                                                                pipeline_type=pipeline_type,
                                                                pipeline_version=pipeline_version)
        if annotation_run.external:
            # External annotation (#1568): VEP is managed externally via the annotation_external command.
            # Belt-and-braces guard - the scheduler only operates on ACTIVE versions and external runs
            # live on NEW versions, so this should not normally be reached.
            logging.info("Skipping external AnnotationRun %s (awaiting external annotation)", annotation_run.pk)
            continue
        # #2667: the run is left pending (CREATED, un-leased). dispatch_annotation_runs launches it
        # when there is worker capacity, merging the backlog into bigger batches first.


@celery.shared_task(queue='db_workers')
def count_annotation_runs(annotation_run_ids, lease_token):
    """ Count the variants each pending run will process and store in `count`; an empty run finishes
        without ever needing a dump/dispatch. One batched task per dispatcher hand-out (the runs leased
        under lease_token by _dispatch_counts), so counting a big backlog occupies a single db_worker
        instead of flooding the whole pool with per-run messages.

        We don't do this on scheduling queue as that has to be light/fast """
    try:
        for annotation_run_id in annotation_run_ids:
            annotation_run = AnnotationRun.objects.filter(pk=annotation_run_id).first()
            if annotation_run is None or annotation_run.external:
                continue
            if annotation_run.status != AnnotationStatus.CREATED or annotation_run.count is not None:
                continue  # already counted, or already launched/finished
            range_lock = annotation_run.annotation_range_lock
            if range_lock is None:
                # Something else cleared this - this job is just a way to have a quick exit skipping is fine
                continue
            # Via the runner so the count is exactly what the dump will be, including the pipeline's own
            # selection (eg VEP's SV size cap, which a supplementary pipeline over the same variants does
            # not apply).
            runner = get_runner(annotation_run.pipeline_type)
            update = runner.get_variants_qs(annotation_run).aggregate(
                count=Count("pk"), max_variant_length=Max(Variant.get_length_expression()))
            count = update["count"]
            if count == 0:
                try:
                    runner.handle_empty_dump(annotation_run)
                except Exception:
                    # Not worth stalling the count lane over
                    log_traceback()
                    report_message(f"AnnotationRun {annotation_run_id}: handle_empty_dump failed", level="error")
                # Empty - finish without a dump. dump_count=0 keeps get_status() consistent (-> FINISHED).
                now = timezone.now()
                update.update(status=AnnotationStatus.FINISHED, dump_count=0, dump_start=now, dump_end=now)
            updated = AnnotationRun.objects.filter(
                pk=annotation_run_id,
                status=AnnotationStatus.CREATED,
                task_id__isnull=True,
                leased_by=lease_token,  # the lease is still ours (the save_if_owner shape)
                count__isnull=True,
            ).update(**update)
            if updated and count == 0:
                logging.info("Finished empty AnnotationRun %s (%s) via count task", annotation_run_id,
                             annotation_run.pipeline_type)
                annotation_run.refresh_from_db()
                # Uploads waiting on this range are only re-checked from this signal (#2932)
                annotation_run_complete_signal.send(sender=os.path.basename(__file__),
                                                    variant_annotation_version=range_lock.version,
                                                    pipeline_type=annotation_run.pipeline_type,
                                                    annotation_run=annotation_run)
    finally:
        AnnotationRun.objects.filter(pk__in=annotation_run_ids, leased_by=lease_token).update(
            leased_by=None, lease_expires=None)


def _dispatch_counts(vav: VariantAnnotationVersion, now):
    """ #1646: the count lane - fill `count` (and finish empties) for pending (CREATED, un-leased) runs
        with no `count` yet: freshly created runs, and runs a merge reopened. Dispatched the same way the
        run lanes are: the batch is LEASED before it is handed out, so a leased run drops out of the next
        cycle's candidate set and however often the dispatcher fires, each run is handed out exactly once.
        One batch in flight per VAV; a dead count worker's expired lease is reclaimed
        (reclaim_stalled_annotation_runs clears it - never a failed attempt). Lowest-range-first so runs
        are counted before they would be dispatched. """
    already_out = AnnotationRun.objects.filter(
        annotation_range_lock__version=vav, external=False, status=AnnotationStatus.CREATED,
        count__isnull=True, lease_expires__gte=now).exists()
    if already_out:
        return
    candidate_qs = AnnotationRun.objects.filter(
        annotation_range_lock__version=vav,
        external=False,
        status=AnnotationStatus.CREATED,
        task_id__isnull=True,
        count__isnull=True,
    ).filter(Q(lease_expires__isnull=True) | Q(lease_expires__lt=now))
    run_ids = list(candidate_qs.order_by("annotation_range_lock__min_variant_id")
                   .values_list("pk", flat=True)[:COUNT_KICK_BATCH])
    if not run_ids:
        return
    token = f"{COUNT_LEASE_PREFIX}{uuid4()}"
    lease_expires = now + timedelta(seconds=settings.ANNOTATION_COUNT_LEASE_SECONDS)
    AnnotationRun.objects.filter(pk__in=run_ids, task_id__isnull=True).filter(
        Q(lease_expires__isnull=True) | Q(lease_expires__lt=now),
    ).update(leased_by=token, lease_expires=lease_expires)
    count_annotation_runs.apply_async((run_ids, token))  # @UndefinedVariable


def _create_missing_runs(variant_annotation_version, pipeline_versions):
    """ Create the runs missing from existing locks: how a newly enabled pipeline backfills, a versioned one
        re-runs after its tool is upgraded (#720), and a deleted run comes back - "no run at the version we
        schedule against" is one query covering all of them. Turning eg
        ANNOTATION_ANNOTSV_ENABLED on, or promoting a new AnnotSV, creates its run for every existing lock.
        Cheap: most locks hold no SVs, and the count lane finishes those without ever dispatching them.

        Scans every lock of the version, so it runs once per scheduler invocation - locks the scheduler
        makes itself get all their runs in _handle_range_lock. """
    arl_qs = AnnotationRangeLock.objects.filter(version=variant_annotation_version)
    for pipeline_type, pipeline_version in pipeline_versions.items():
        for range_lock in arl_qs.exclude(annotationrun__pipeline_type=pipeline_type,
                                         annotationrun__pipeline_version=pipeline_version):
            logging.warning("Creating missing run for annotation range lock: %s, run type: %s",
                            range_lock, VariantAnnotationPipelineType(pipeline_type).label)
            _handle_range_lock(range_lock, {pipeline_type: pipeline_version})


def _handle_variant_annotation_version(variant_annotation_version, pipeline_versions):
    range_lock, unannotated_count = get_annotation_range_lock_and_unannotated_count(variant_annotation_version,
                                                                                    settings.ANNOTATION_VEP_BATCH_MIN,
                                                                                    settings.ANNOTATION_VEP_BATCH_MAX)
    if range_lock is not None:
        with transaction.atomic():
            range_lock.save()
            _handle_range_lock(range_lock, pipeline_versions)
    else:
        if unannotated_count:
            logging.warning("Unannotated variants but couldn't get a lock.")
            logging.warning("If you are sure no annotation requests are running you can reset things with 'reset_annotation_states'")
        else:
            logging.info("No unannotated variants left!")

            waiting_vcfs = VCF.objects.filter(import_status=ImportStatus.IMPORTING)
            waiting_samples = Sample.objects.filter(import_status=ImportStatus.IMPORTING)
            if waiting_vcfs or waiting_samples:
                logging.warning("Waiting vcfs or samples - if you are sure no annotation requests are running you can set vcfs to be available with 'annotation_set_all_complete' ")
            else:
                logging.info("No waiting vcfs or samples (this is good!)")

    return range_lock


@celery.shared_task(queue='scheduling_single_worker')
def dispatch_annotation_runs(variant_annotation_version_id=None):
    """ #2667: Single-authority dispatcher (mirrors analysis create_and_launch_analysis_tasks). The
        scheduler only creates pending AnnotationRuns; this decides what actually launches.

        Latency-first: while workers are free, pending work launches immediately as-is. Merging only
        kicks in once all workers are busy and a backlog has formed - then a freed worker picks up one
        efficient merged batch instead of many tiny runs.

        Always sweeps every dispatchable VAV - the latest NEW and latest ACTIVE per build (see
        _dispatchable_variant_annotation_versions); an id only prioritises that version within the
        sweep. All lease writes happen here on scheduling_single_worker so they serialise - no
        row-lock gymnastics. """
    if JobsControl.is_paused():
        return  # operational brake (e.g. crash safety auto-pause) - don't launch annotation runs
    try:
        # A per-VAV kick (run completion, VCF import) only prioritises that version - the sweep and its
        # ONE global capacity budget are shared with the no-arg beat path. A per-version budget would see
        # the full worker pool minus only its own in-flight and collectively over-commit it 3x (one per
        # build), queueing import tasks past their lease into reclaim/duplicate-import territory.
        priority_vav = None
        if variant_annotation_version_id is not None:
            priority_vav = VariantAnnotationVersion.objects.get(pk=variant_annotation_version_id)
        _dispatch_sweep(priority_vav=priority_vav)
    except Exception:
        log_traceback()


def _dispatchable_variant_annotation_versions() -> list[VariantAnnotationVersion]:
    """ Versions the no-arg beat sweep dispatches: the latest NEW and latest ACTIVE per build (never
        HISTORICAL). NEW is included because that is where a new annotation version is actively being
        built - it carries the bulk of the pending runs (including the external upload-only runs imported
        onto it), so without a heartbeat here it only ever advances on discrete kicks (VCF import /
        manual / per-completion re-kick) and a stalled dispatch never self-recovers (stale leases go
        unreclaimed, freed capacity unused). Safe to include: the dispatcher already filters external=False
        and annotate_variants no-ops external runs awaiting an external VCF, and get_annotation_run_blocker()
        still guards a not-yet-ready version. """
    statuses = [VariantAnnotationVersion.Status.NEW, VariantAnnotationVersion.Status.ACTIVE]
    vavs = []
    seen = set()
    for genome_build in GenomeBuild.builds_with_annotation():
        for status in statuses:
            annotation_version = AnnotationVersion.latest(genome_build, status=status, validate=False)
            if annotation_version is not None:
                vav = annotation_version.variant_annotation_version
                if vav.pk not in seen:
                    seen.add(vav.pk)
                    vavs.append(vav)
    return vavs


def _dispatch_sweep(priority_vav: Optional[VariantAnnotationVersion] = None):
    """ The one dispatch path, across every dispatchable version. Two properties that matter when a
        build is bulk-annotating a NEW version:

        1. ONE global worker-capacity budget per pool shared across versions (the worker pool is shared, so a
           per-version budget over-commits - each version would see the full pool minus only its own
           in-flight, and collectively lease far more than the pool can run).
        2. Upload-only (resume) runs on EVERY version are launched before ANY full-VEP CREATED run on ANY
           version. A resume run is just a quick DB import of an already-annotated VCF; it must never wait
           behind a ~30-min VEP dump on another build - which per-version ordering isn't enough for when
           e.g. build A has 900 imported uploads waiting while build B has hundreds of CREATED VEP runs.

        priority_vav (a per-completion / per-import kick) only reorders the version list so the kicked
        version is serviced first - the budget stays global. """
    now = timezone.now()
    vavs = _dispatchable_variant_annotation_versions()
    if priority_vav is not None:
        vavs.sort(key=lambda vav: vav.pk != priority_vav.pk)  # stable - others keep their order
    for vav in vavs:
        reclaim_stalled_annotation_runs(vav, now)
        # #1646: the count lane - fill `count` (and finish empties) off-thread before we consider
        # dispatching. Runs even at zero run-lane capacity so a saturated system still closes empty runs
        # (one batched task on db_workers, not competing with VEP).
        _dispatch_counts(vav, now)

    # #1649: independent budgets - the tool step (annotate_variants) on each pipeline's worker queue, and DB
    # import (db_workers). Quick imports drain at their own concurrency and never wait behind (or eat a slot
    # of) VEP, and vice versa; AnnotSV on its own pool never holds the VEP slots (#2841).
    tool_lanes = []
    for queue, pipeline_types in worker_queue_pipeline_types().items():
        slots = worker_queue_slots(queue)
        in_flight = sum(_lane_in_flight_qs(vav, now, _VEP_RUNNING_STATUSES, pipeline_types).count() for vav in vavs)
        tool_lanes.append((queue, pipeline_types, slots, in_flight))

    upload_slots = settings.ANNOTATION_UPLOAD_WORKER_SLOTS
    upload_in_flight = sum(_lane_in_flight_qs(vav, now, _IMPORT_RUNNING_STATUSES).count() for vav in vavs)
    upload_capacity = upload_slots - upload_in_flight

    tool_summary = " | ".join(f"{queue} slots={slots} in_flight={in_flight} cap={slots - in_flight}"
                              for queue, _, slots, in_flight in tool_lanes)
    logging.info("dispatch sweep: %s | import slots=%d in_flight=%d cap=%d",
                 tool_summary, upload_slots, upload_in_flight, upload_capacity)

    worker_id = f"dispatch:{dispatch_annotation_runs.request.id or 'sync'}"
    # Import lane first so cheap DB imports (sometimes user-awaited) launch without waiting on the VEP scan.
    if upload_capacity > 0:
        _lease_across_vavs(vavs, AnnotationStatus.ANNOTATION_COMPLETED, upload_capacity, worker_id, now)
    # #1670: checked after the import lane has been dispatched, so a low-disk pause still lets the
    # already-annotated backlog drain (and free its dumps).
    tool_lanes_with_capacity = [lane for lane in tool_lanes if lane[2] > lane[3]]
    if tool_lanes_with_capacity and has_free_disk_for_annotation():
        unblocked_vavs = _unblocked_variant_annotation_versions(vavs)
        for _, pipeline_types, slots, in_flight in tool_lanes_with_capacity:
            _lease_across_vavs(unblocked_vavs, AnnotationStatus.CREATED, slots - in_flight, worker_id, now,
                               pipeline_types=pipeline_types)


def _unblocked_variant_annotation_versions(vavs) -> list[VariantAnnotationVersion]:
    """ #1679: the VEP lane skips a version whose runs would only fail (a latched VEP mismatch or a missing
        GeneAnnotationRelease). The import lane, reclaim and counts keep running for it: an annotated VCF
        produced before the mismatch still matches the version (its header is checked on import). """
    unblocked = []
    for vav in vavs:
        if blocker := vav.get_annotation_run_blocker():
            logging.warning("dispatch sweep: VEP lane skipping %s - %s", vav, blocker)
        else:
            unblocked.append(vav)
    return unblocked


def _lease_across_vavs(vavs, status, capacity, worker_id, now, pipeline_types=None) -> int:
    """ Lease + launch up to `capacity` dispatchable runs of the given status (and pipeline types, for one
        tool lane) across the versions, lowest min-variant-id first within each version. Returns remaining
        capacity. CREATED backlog is merged into bigger VEP batches when it exceeds the capacity left for
        it. Capacity is only consumed by a lease actually won - a run another dispatcher got to first costs
        nothing. """
    def runs_qs():
        qs = _dispatchable_runs_qs(vav, now).filter(status=status)
        if pipeline_types is not None:
            qs = qs.filter(pipeline_type__in=pipeline_types)
        return qs

    for vav in vavs:
        if capacity <= 0:
            break
        qs = runs_qs()
        if status == AnnotationStatus.CREATED and qs.count() > capacity:
            merge_pending_range_locks(vav, settings.ANNOTATION_VEP_BATCH_MAX)
            qs = runs_qs()
        launched = 0
        for annotation_run in qs.order_by("annotation_range_lock__min_variant_id"):
            if capacity <= 0:
                break
            if _lease_and_launch_run(annotation_run, worker_id, now):
                capacity -= 1
                launched += 1
        if launched:
            logging.info("dispatch sweep(%s): launched %d %s run(s)", vav, launched, status)
    return capacity


def dependency_satisfied_q() -> Q:
    """ #720: a supplementary run may only launch once the run it depends on - over the same range lock -
        is FINISHED, since it updates the VariantAnnotation rows that run wrote.

        EXISTS subqueries rather than a join to the sibling run: an OR'd multi-valued join would make the
        independent-pipeline branches inner-join against a sibling they never asked about, silently
        dropping runs on locks that have none. """
    independent = [pt for pt, p in PIPELINES.items() if p.depends_on is None]
    q = Q(pipeline_type__in=independent)
    for pipeline_type, pipeline_def in PIPELINES.items():
        if pipeline_def.depends_on is None:
            continue
        dep_finished = AnnotationRun.objects.filter(
            annotation_range_lock_id=OuterRef("annotation_range_lock_id"),
            pipeline_type=pipeline_def.depends_on,
            status=AnnotationStatus.FINISHED,
        )
        q |= Q(pipeline_type=pipeline_type) & Q(Exists(dep_finished))
    return q


def _dispatchable_runs_qs(vav: VariantAnnotationVersion, now):
    """ Runs ready to lease + launch, un-leased, no task_id, not external, with any pipeline they depend
        on already FINISHED. Two lanes (#1646): pending (CREATED) runs get the full dump+tool+upload;
        resume-upload runs (past the tool - annotation complete with output present) get re-launched
        upload-only. """
    created = Q(status=AnnotationStatus.CREATED)
    resume = Q(status=AnnotationStatus.ANNOTATION_COMPLETED, vcf_annotated_filename__isnull=False)
    return AnnotationRun.objects.filter(
        annotation_range_lock__version=vav,
        external=False,
        task_id__isnull=True,
    ).filter(created | resume).filter(
        Q(lease_expires__isnull=True) | Q(lease_expires__lt=now)
    ).filter(dependency_satisfied_q())


def _in_flight_runs_qs(vav: VariantAnnotationVersion, now):
    """ Runs occupying a worker slot: live lease, holding task_id, or a running status. A completed
        run (FINISHED/ERROR) never occupies a slot, even if its lease hasn't been cleared yet - so it
        is excluded regardless, otherwise stale leases on finished runs would shrink capacity.

        #1646: a reclaimed resume-upload run (ANNOTATION_COMPLETED, annotated VCF present, un-leased,
        no task_id) is waiting for the dispatcher, not running - exclude it so it doesn't shrink
        capacity while also appearing in _dispatchable_runs_qs. """
    completed = AnnotationStatus.get_completed_states()
    settled = [AnnotationStatus.CREATED] + list(completed)
    live_lease = Q(lease_expires__gte=now)
    has_task = Q(task_id__isnull=False)
    running = ~Q(status__in=settled)
    resume_ready = Q(status=AnnotationStatus.ANNOTATION_COMPLETED, vcf_annotated_filename__isnull=False,
                     task_id__isnull=True) & (Q(lease_expires__isnull=True) | Q(lease_expires__lt=now))
    return AnnotationRun.objects.filter(annotation_range_lock__version=vav, external=False) \
        .filter(live_lease | has_task | running) \
        .exclude(status__in=completed) \
        .exclude(resume_ready)


# #1649: two independent lanes, each with its own worker pool and dispatch budget. A run is leased
# twice over its life - once for VEP (annotation_workers), once for the DB import (db_workers) - so
# in-flight accounting is split by which lane's task is executing.
# VEP lane: annotate_variants is running (leased/tasked, not yet past VEP). Occupies an annotation_workers
# slot. ANNOTATION_COMPLETED is excluded - VEP is done and its lease released.
_VEP_RUNNING_STATUSES = [AnnotationStatus.CREATED, AnnotationStatus.DUMP_STARTED,
                         AnnotationStatus.DUMP_COMPLETED, AnnotationStatus.ANNOTATION_STARTED]
# Import lane: import_annotation_run is running (leased/tasked). Occupies a db_workers import slot.
_IMPORT_RUNNING_STATUSES = [AnnotationStatus.ANNOTATION_COMPLETED, AnnotationStatus.UPLOAD_STARTED]


def _lane_in_flight_qs(vav: VariantAnnotationVersion, now, statuses, pipeline_types=None):
    """ Runs of the given lane currently occupying one of that lane's worker slots: a live lease or a
        held task_id, in one of the lane's running statuses. A pending (un-leased, no task_id) run is
        excluded - CREATED waiting for the VEP lane, or ANNOTATION_COMPLETED waiting for the import lane,
        holds no slot yet. A count-leased run holds no run slot either - the whole batch occupies one
        db_worker via a single count_annotation_runs task, so counting it here would starve the VEP lane
        of its entire budget for the count window. """
    qs = AnnotationRun.objects.filter(
        annotation_range_lock__version=vav, external=False, status__in=statuses,
    ).filter(Q(lease_expires__gte=now) | Q(task_id__isnull=False)) \
        .exclude(leased_by__startswith=COUNT_LEASE_PREFIX)
    if pipeline_types is not None:
        qs = qs.filter(pipeline_type__in=pipeline_types)
    return qs


def _lease_and_launch_run(annotation_run: AnnotationRun, worker_id: str, now) -> bool:
    """ Atomically win the lease, then launch - or return False without launching if another dispatcher
        got there first, or the run changed state (leased, locked, or moved off the status we read) since
        the caller's queryset. attempt_count is NOT bumped here - a dispatch that never reaches a worker
        is not an attempt; the task bumps it when it grabs its task_id lock. dispatch_count (unbounded,
        diagnostic) tracks the hand-outs so a queue that swallows tasks stays visible. """
    lease_expires = now + timedelta(seconds=settings.ANNOTATION_RUN_LEASE_SECONDS)
    leased = AnnotationRun.objects.filter(
        pk=annotation_run.pk, status=annotation_run.status, task_id__isnull=True,
    ).filter(Q(lease_expires__isnull=True) | Q(lease_expires__lt=now)).update(
        leased_by=worker_id,
        lease_expires=lease_expires,
        dispatch_count=F("dispatch_count") + 1,
    )
    if not leased:
        return False
    dispatches = annotation_run.dispatch_count + 1
    if dispatches - annotation_run.attempt_count >= settings.ANNOTATION_MAX_RUN_ATTEMPTS:
        logging.warning("AnnotationRun %s dispatched %d times but only executed %d - its queue may not "
                        "be getting consumed", annotation_run.pk, dispatches, annotation_run.attempt_count)
    # #1649: launch the right lane by status. Tool lane (annotate_variants) -> the pipeline's worker queue;
    # post-VEP import lane (import_annotation_run) -> db_workers, routed statically in celery_settings.py.
    # ANNOTATION_COMPLETED only ever means 'tool done, DB upload pending'.
    if annotation_run.status == AnnotationStatus.ANNOTATION_COMPLETED:
        import_annotation_run.apply_async((annotation_run.pk,))  # @UndefinedVariable
    else:
        worker_queue = get_pipeline(annotation_run.pipeline_type).worker_queue
        annotate_variants.apply_async((annotation_run.pk,), queue=worker_queue,  # @UndefinedVariable
                                     routing_key=worker_queue)
    return True


def reclaim_stalled_annotation_runs(vav: VariantAnnotationVersion, now=None):
    """ #2667: Reclaim runs whose lease expired (worker died) back to dispatchable CREATED state.
        A run that has burned ANNOTATION_MAX_RUN_ATTEMPTS executions is failed to ERROR rather than
        retried forever. attempt_count is bumped when a task grabs its task_id lock - so a run whose
        dispatches only ever sat in a queue is re-dispatched without penalty (nothing went wrong with
        it; dispatch_count keeps that condition visible). """
    if now is None:
        now = timezone.now()
    # A run occupies a worker slot (per _in_flight_runs_qs) via a live lease, a held task_id, or a
    # running status. Reclaim every such run that has NO live lease - its worker is gone. Keying only
    # on `lease_expires < now` missed orphans left with a task_id / running status but a NULL lease
    # (e.g. a worker SIGKILLed mid-run before the annotate_variants `finally` could clear task_id):
    # a NULL lease is never < now, so those held slots forever and starved the dispatcher of capacity.
    no_live_lease = Q(lease_expires__isnull=True) | Q(lease_expires__lt=now)
    orphaned_qs = _in_flight_runs_qs(vav, now).filter(no_live_lease)
    # _in_flight_runs_qs deliberately treats CREATED as settled (holds no live slot), so it also skips
    # a run a worker had *leased* but whose lease expired before the worker advanced the status off
    # CREATED (died at launch, before annotate_variants set task_id/DUMP_STARTED). That run is stalled -
    # its leased_by/lease are stale locks nothing will ever clear - so reclaim it too, or it would leak
    # the lease forever and (attempt_count already bumped at lease time) never retry or fail out.
    leased_stalled_qs = AnnotationRun.objects.filter(
        annotation_range_lock__version=vav, external=False, leased_by__isnull=False,
        lease_expires__lt=now,
    ).exclude(status__in=AnnotationStatus.get_completed_states())
    stalled_qs = (orphaned_qs | leased_stalled_qs).distinct()

    for annotation_run in stalled_qs:
        if (annotation_run.leased_by or "").startswith(COUNT_LEASE_PREFIX):
            # An expired count lease means the batch's db_worker died (or ran past its window) - not a
            # failed run attempt. Clear it so the run re-enters the count lane; never fail or reset the
            # run over it.
            logging.info("Clearing expired count lease on AnnotationRun %s", annotation_run.pk)
            annotation_run.leased_by = None
            annotation_run.lease_expires = None
            annotation_run.save()
            continue
        if annotation_run.attempt_count >= settings.ANNOTATION_MAX_RUN_ATTEMPTS:
            logging.warning("Failing AnnotationRun %s - lease expired after %d attempts",
                            annotation_run.pk, annotation_run.attempt_count)
            _fail_stalled_run(annotation_run)
        else:
            logging.info("Reclaiming stalled AnnotationRun %s (attempt %d)",
                         annotation_run.pk, annotation_run.attempt_count)
            _reset_run_for_redispatch(annotation_run)


def _fail_stalled_run(annotation_run: AnnotationRun):
    annotation_run.error_exception = "AnnotationRun lease expired (worker lost); exceeded max attempts."
    annotation_run.leased_by = None
    annotation_run.lease_expires = None
    annotation_run.task_id = None
    annotation_run.save()  # get_status() -> ERROR (error_exception set)


def _reset_run_for_redispatch(annotation_run: AnnotationRun):
    """ Return a stalled run to a dispatchable state so the dispatcher can re-launch it. Always clears
        the lease/task lock. Two flavours of pipeline progress:

        #1646 resume-upload: the run is already past VEP and only the quick DB upload remains. Keep the
        expensive VEP output - just scrub any partially-imported rows and reset the upload markers,
        leaving status ANNOTATION_COMPLETED so the dispatcher re-launches it upload-only
        (annotate_variants skips dump+VEP straight to import_vcf_annotations). This avoids throwing away
        minutes of VEP per stalled run.

        Otherwise (pre-VEP progress, or VEP part-way): scrub all partial output (on-disk dumps + partial
        rows) back to a clean CREATED state so a re-dump won't collide.

        #1660: which flavour applies is decided by *deriving* the paths from the dump stem (the runner's
        tool_finished), not by reading vcf_annotated_filename off the row. That field is only persisted at
        the runner's final save - after every stage has finished - so a run reclaimed while a late stage is
        still running has complete tool output on disk but a NULL field, and reading the field would scrub
        minutes of finished work the resume path exists to keep. The dump stem is persisted before the tool
        starts, so it always names the rest.

        Deleting the dump can pull the input out from under a stalled-but-live worker's tool. That is
        intentional - it acts as a crude abort of an attempt whose result is going to be discarded anyway.
        It is safe because the zombie fails loudly rather than silently (a non-zero return raises, and
        unlink does not truncate, so the tool either holds the fd and reads to completion or fails to open)
        and because annotate_variants classifies any failure on a run it no longer owns as a reclaim at
        warning level, not as a pipeline error. """
    runner = get_runner(annotation_run.pipeline_type)
    dump_filename = annotation_run.vcf_dump_filename
    tool_finished = False
    if dump_filename:
        tool_finished = runner.tool_finished(annotation_run, dump_filename)
    elif annotation_run.vcf_annotated_filename:
        # No dump stem to derive from (eg an external run, #1568, imported without a local dump) - no tool
        # run of ours, so the annotated VCF we were handed is all the proof there is.
        tool_finished = os.path.exists(annotation_run.vcf_annotated_filename)

    if tool_finished:
        # Past the tool - resume upload-only. Scrub partially-imported rows; keep the run's output.
        annotation_run.delete_related_objects()
        if dump_filename:
            # The row may not name the output yet (reclaimed before the runner's final save) - record the
            # derived paths so the upload-only relaunch, and any later reclaim, find what we are keeping.
            runner.record_resume_state(annotation_run, dump_filename)
        # annotation_end is persisted at that same final save, and get_status() keys ANNOTATION_COMPLETED
        # off it - so without this the resumed run sits at ANNOTATION_STARTED, which is neither
        # dispatchable nor upload-resumable, and it would never be picked up again. Stamp the time we
        # observed the tool had finished.
        if annotation_run.annotation_end is None:
            annotation_run.annotation_end = timezone.now()
        annotation_run.upload_start = None
        annotation_run.upload_end = None
    elif annotation_run.status != AnnotationStatus.CREATED:
        # Worker died before VEP finished - scrub partial output (a CREATED run has none).
        annotation_run.delete_related_objects()
        # #1670: announce the discard - annotation.signals.annotation_run_cleanup owns the removal, and
        # collects the same derived-plus-persisted set of paths that the losing attempt's cleanup does.
        # Sent before the filename fields below are NULLed, while they can still name the files.
        annotation_run_discarded_signal.send(sender=__name__, annotation_run=annotation_run)
        annotation_run.dump_start = None
        annotation_run.dump_end = None
        annotation_run.dump_count = None
        annotation_run.annotation_start = None
        annotation_run.annotation_end = None
        annotation_run.upload_start = None
        annotation_run.upload_end = None
        annotation_run.vcf_dump_filename = None
        annotation_run.vcf_annotated_filename = None
        annotation_run.vep_skipped_variants_filename = None
    annotation_run.task_id = None
    annotation_run.leased_by = None
    annotation_run.lease_expires = None
    annotation_run.error_exception = None
    annotation_run.save()  # get_status() -> CREATED, or ANNOTATION_COMPLETED for a resume-upload run


def _pipeline_types_depending_on(pipeline_type) -> set[VariantAnnotationPipelineType]:
    """ pipeline_type and every type that (transitively) needs its rows - the runs to redo after it is redone """
    pipeline_types = {VariantAnnotationPipelineType(pipeline_type)}
    while dependents := {pt for pt, p in PIPELINES.items()
                         if p.depends_on in pipeline_types and pt not in pipeline_types}:
        pipeline_types |= dependents
    return pipeline_types


def subdivide_annotation_run_range(annotation_run: AnnotationRun,
                                   minimum_size=AnnotationRangeLock.MIN_SIZE_FOR_SUBDIVISION) -> AnnotationRun:
    """ Sometimes an annotation run crashes or times out (eg too many transcripts), this splits its range
        lock in half so it can be retried as 2 smaller runs.

        The lock becomes the bottom half of its range and a new lock takes the top half. The run is replaced
        by a fresh one per half, as are the runs of pipelines that depend on its rows (AnnotSV on an SV run).
        The lock's other runs stay on the bottom half - a FINISHED one keeps its annotation - and each gets
        a fresh run on the top half, which finishes empty where they already annotated it.

        Returns the run replacing annotation_run on the bottom half """
    arl = annotation_run.annotation_range_lock
    size = int(arl.max_variant_id) - int(arl.min_variant_id)
    if size < minimum_size:
        raise ValueError(f"Cannot subdivide {arl} below minimum size of {minimum_size}")

    replaced_pipeline_types = _pipeline_types_depending_on(annotation_run.pipeline_type)
    with transaction.atomic():
        arl = AnnotationRangeLock.objects.select_for_update().get(pk=arl.pk)
        runs = list(arl.annotationrun_set.select_for_update())
        replaced_runs = [run for run in runs if run.pipeline_type in replaced_pipeline_types]
        kept_runs = [run for run in runs if run.pipeline_type not in replaced_pipeline_types]
        if in_flight := [run for run in kept_runs if run.is_in_flight()]:
            raise ValueError(f"Cannot subdivide {arl} while other runs on it are in progress: {in_flight}")

        logging.info("Subdividing %s", arl)
        res = AnnotationRun.objects.filter(pk__in=[run.pk for run in replaced_runs]).delete()
        logging.info("Deleted replaced annotation runs: %s", res)

        new_lock = _split_range_lock(arl)
        # A pending run's pre-count (#1646) was of the whole range
        AnnotationRun.objects.filter(pk__in=[run.pk for run in kept_runs],
                                     status=AnnotationStatus.CREATED).update(count=None, max_variant_length=None)
        bottom_half_run = None
        for run in replaced_runs:
            new_run = AnnotationRun.objects.create(annotation_range_lock=arl, pipeline_type=run.pipeline_type,
                                                   pipeline_version=run.pipeline_version)
            if run.pk == annotation_run.pk:
                bottom_half_run = new_run
        for run in replaced_runs + kept_runs:
            AnnotationRun.objects.create(annotation_range_lock=new_lock, pipeline_type=run.pipeline_type,
                                         pipeline_version=run.pipeline_version)
    return bottom_half_run


def _split_range_lock(arl: AnnotationRangeLock) -> AnnotationRangeLock:
    """ Shrinks arl to the bottom half of its range, returns a new lock for the top half """
    size = int(arl.max_variant_id) - int(arl.min_variant_id)
    half_size = size / 2
    halfway_point = int(arl.min_variant_id) + half_size
    first_at_or_above_halfway = Variant.objects.filter(pk__gte=halfway_point).order_by("pk").first()
    first_below_halfway = Variant.objects.filter(pk__gte=arl.min_variant_id, pk__lt=halfway_point).order_by("pk").last()

    av = arl.version.get_any_annotation_version()
    unannotated_qs = get_variants_qs_for_annotation(av, min_variant_id=first_at_or_above_halfway.pk,
                                                    max_variant_id=arl.max_variant.pk)

    top_half_count = unannotated_qs.count()
    new_lock = AnnotationRangeLock.objects.create(version=arl.version,
                                                  min_variant=first_at_or_above_halfway,
                                                  max_variant=arl.max_variant,
                                                  count=top_half_count)

    arl.max_variant = first_below_halfway
    arl.count -= top_half_count
    arl.save()

    logging.info("Shifted old lock down: %s", arl)
    logging.info("New lock created: %s", new_lock)
    return new_lock
