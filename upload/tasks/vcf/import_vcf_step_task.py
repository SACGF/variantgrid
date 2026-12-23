import logging
import subprocess
from typing import Optional

import celery
from celery.app.task import Task
from celery.canvas import chain
from celery.exceptions import WorkerLostError
from celery.signals import task_failure, task_revoked
from django.db.models.aggregates import Max, Min
from django.db.models.expressions import F
from django.utils import timezone

from library.log_utils import get_traceback
from library.utils import format_called_process_error, full_class_name, import_class
from upload.enums import UploadStepTaskType, VCFPipelineStage
from upload.models import (
    PipelineFailedJobTerminateEarlyException,
    ProcessingStatus,
    SimpleVCFImportInfo,
    SkipUploadStepException,
    UploadPipeline,
    UploadStep,
)
from upload.tasks.upload_step_lease import UploadStepLeaseHeartbeat


class ImportVCFStepTask(Task):
    # Steps that wait for the data to be inserted are skipped when no record is left to insert, unless this is set
    runs_without_vcf_records = False

    def process_items(self, upload_step):
        raise NotImplementedError()

    @staticmethod
    def check_pipeline_stage(upload_pipeline, upload_step):
        """ If you're the last step of your pipeline_stage, kick off any dependencies """

        if upload_step.pipeline_stage_dependency == VCFPipelineStage.FINISH:
            return  # Nothing to kick off

        other_unfinished_upload_steps_qs = upload_pipeline.uploadstep_set.filter(end_date__isnull=True).exclude(pk=upload_step.pk)

        pipeline_stage = upload_step.pipeline_stage
        if pipeline_stage:
            other_unfinished_upload_steps_for_stage_qs = other_unfinished_upload_steps_qs.filter(pipeline_stage=pipeline_stage)
            waiting_upload_steps_qs = other_unfinished_upload_steps_qs.filter(pipeline_stage_dependency=pipeline_stage,
                                                                              status=ProcessingStatus.CREATED,
                                                                              start_date__isnull=True)

            if not other_unfinished_upload_steps_for_stage_qs.exists() and waiting_upload_steps_qs.exists():
                schedule_pipeline_stage_steps.apply_async((upload_pipeline.pk, pipeline_stage))
                return  # don't check finish jobs below

        # Finish jobs - when all steps other than those depending on FINISH are done
        non_finish_jobs_qs = other_unfinished_upload_steps_qs.exclude(pipeline_stage_dependency=VCFPipelineStage.FINISH)
        if not non_finish_jobs_qs.exists():
            schedule_pipeline_stage_steps.apply_async((upload_pipeline.pk, VCFPipelineStage.FINISH))

    def _error(self, upload_step: UploadStep, error_message: str):
        upload_step.error_exception(error_message)

    def run(self, upload_step_id, pipeline_fraction=0):

        def load_upload_step():
            return UploadStep.objects.get(pk=upload_step_id)

        try:
            upload_step = load_upload_step()
        except UploadStep.DoesNotExist:
            # UploadStep was deleted while this task was queued/running (retry/delete race) - nothing to do
            logging.warning("ImportVCFStepTask: UploadStep %s no longer exists (deleted/retried) - aborting",
                            upload_step_id)
            return
        upload_pipeline = upload_step.upload_pipeline
        upload_pipeline_qs = UploadPipeline.objects.filter(id=upload_pipeline.pk)

        try:
            this_task = self.request.id
            if upload_step.celery_task is not None and upload_step.celery_task != this_task:
                params = (upload_step.upload_pipeline.pk, upload_step.pk, this_task, upload_step.celery_task)
                msg = "It appears Pipeline %d, step %d is being run twice - this task='%s', upload_step.celery_task already set to '%s'" % params
                raise Exception(msg)

            upload_step.start()
            upload_step.celery_task = this_task
            upload_step.save()

            if upload_pipeline.status != ProcessingStatus.PROCESSING:
                upload_step.status = ProcessingStatus.SKIPPED
            else:
                with UploadStepLeaseHeartbeat(upload_step, this_task):
                    items_processed = self.process_items(upload_step)
                upload_step = load_upload_step()  # Reload from DB (other processes may have modified)
                upload_step.items_processed = items_processed

                # If expected and actual items processed are provided, check they match
                if upload_step.items_to_process is not None and items_processed is not None:
                    if upload_step.items_to_process != upload_step.items_processed:
                        params = (upload_step.pk, upload_step.items_to_process, upload_step.items_processed)
                        msg = "UploadStep (%d) has items_to_process (%d) != items_processed (%d)" % params
                        raise ValueError(msg)

                upload_step.status = ProcessingStatus.SUCCESS
                if pipeline_fraction:
                    upload_pipeline_qs.update(progress_percent=F('progress_percent') + pipeline_fraction)

        except PipelineFailedJobTerminateEarlyException:
            logging.error("ImportVCFStepTask: Got PipelineFailedJobTerminateEarlyException")
            upload_step.status = ProcessingStatus.TERMINATED_EARLY
        except SkipUploadStepException:
            upload_step.status = ProcessingStatus.SKIPPED
        except subprocess.CalledProcessError as e:
            error_message = f"Error executing: {format_called_process_error(e)}"
            self._error(upload_step, error_message)
        except Exception as e:
            self._error(upload_step, e)
            if not upload_pipeline_qs.exists():
                logging.warning("UploadPipeline was deleted, causing error:")
                logging.warning(str(e))
                return

        upload_step.end_date = timezone.now()
        upload_step.save()

        upload_step.close_sub_steps()

        # Do this after this step is closed, so that if there is a race condition - it'll be to trigger
        # schedule_pipeline_stage_steps >1 times instead of 0 (will be handled ok as it's in a single worker queue)
        upload_pipeline = upload_pipeline_qs.get()  # Reload from DB
        if upload_pipeline.status == ProcessingStatus.PROCESSING:
            self.check_pipeline_stage(upload_pipeline, upload_step)

    @staticmethod
    def _schedule_steps(child_task_class, parent_upload_step, multi_steps: list[tuple[str, int]],
                        name: Optional[str] = None):
        """ If name is None - will use simplified child class name """
        child_class_name = full_class_name(child_task_class)
        if name is None:
            name = child_class_name.split(".")[-1]

        upload_pipeline = parent_upload_step.upload_pipeline
        sort_order = parent_upload_step.upload_pipeline.get_max_step_sort_order()

        pipeline_stage = VCFPipelineStage.DATA_INSERTION
        pipeline_stage_dependency = None
        if parent_upload_step.pipeline_stage != pipeline_stage:
            pipeline_stage_dependency = parent_upload_step.pipeline_stage

        for input_filename, items_to_process in multi_steps:
            sort_order += 1
            child_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                                   name=name,
                                                   sort_order=sort_order,
                                                   task_type=UploadStepTaskType.CELERY,
                                                   pipeline_stage_dependency=pipeline_stage_dependency,
                                                   pipeline_stage=pipeline_stage,
                                                   script=child_class_name,
                                                   input_filename=input_filename,
                                                   items_to_process=items_to_process)

            # If parent/child are in same stage - launch
            # Otherwise, will be kicked off in 'check_pipeline_stage' when current stage is done
            if not pipeline_stage_dependency:
                child_step.launch_task(child_task_class)

    @staticmethod
    def _handle_no_vcf_records(upload_step):
        logging.info("_handle_no_vcf_records")
        message = "Warning: VCF had no records (after filtering)"
        SimpleVCFImportInfo.objects.create(upload_step=upload_step,
                                           message_string=message)

        upload_pipeline = upload_step.upload_pipeline
        other_unfinished_upload_steps_qs = upload_pipeline.uploadstep_set.filter(end_date__isnull=True).exclude(
            pk=upload_step.pk)
        post_vcf_data_stages = [VCFPipelineStage.DATA_INSERTION, VCFPipelineStage.ANNOTATION_COMPLETE]
        post_vcf_data_steps_qs = other_unfinished_upload_steps_qs.filter(
            pipeline_stage_dependency__in=post_vcf_data_stages)
        skip_step_ids = []
        run_stages = set()
        for step in post_vcf_data_steps_qs:
            if import_class(step.script).runs_without_vcf_records:
                run_stages.add(step.pipeline_stage_dependency)
            else:
                skip_step_ids.append(step.pk)
        upload_pipeline.uploadstep_set.filter(pk__in=skip_step_ids).update(
            end_date=timezone.now(), status=ProcessingStatus.SKIPPED, output_text=message + " - skipped")
        for pipeline_stage in run_stages:  # No step in the stage will finish and launch what depends on it
            schedule_pipeline_stage_steps.apply_async((upload_pipeline.pk, pipeline_stage))


def _fail_unfinished_upload_step(upload_step_id, error_message: str):
    """ The worker child running the step died, so run()'s own error handling never ran - without this the
        step and its pipeline stay PROCESSING forever. Runs in the worker's master process. """
    try:
        upload_step = UploadStep.objects.get(pk=upload_step_id)
    except UploadStep.DoesNotExist:
        return
    if upload_step.end_date is not None:
        return  # Finished before the child died

    upload_step.status = ProcessingStatus.ERROR
    upload_step.error_message = error_message
    upload_step.end_date = timezone.now()
    upload_step.save()
    upload_step.close_sub_steps()

    upload_pipeline = upload_step.upload_pipeline
    if upload_pipeline.status == ProcessingStatus.PROCESSING:
        upload_pipeline.error(f"{upload_step}: {error_message}")


@task_failure.connect
def fail_upload_step_on_worker_lost(sender=None, exception=None, args=None, **kwargs):
    if isinstance(sender, ImportVCFStepTask) and isinstance(exception, WorkerLostError) and args:
        _fail_unfinished_upload_step(args[0], f"Worker lost: {exception}")


@task_revoked.connect
def fail_upload_step_on_revoked(sender=None, request=None, terminated=False, signum=None, **kwargs):
    if isinstance(sender, ImportVCFStepTask) and request is not None and request.args:
        reason = f"terminated (signal {signum})" if terminated else "revoked"
        _fail_unfinished_upload_step(request.args[0], f"Celery task {reason}")


@celery.shared_task
def schedule_pipeline_stage_steps(upload_pipeline_id, pipeline_stage):
    """ Only want to do this once per VCF import, so run in own task on single queue to avoid race conditions.
        May be executed multiple times but will only run jobs the 1st time """

    try:
        upload_pipeline = UploadPipeline.objects.get(pk=upload_pipeline_id)
    except UploadPipeline.DoesNotExist:
        # UploadPipeline was deleted while this task was queued/running (retry/delete race) - nothing to do
        logging.warning("schedule_pipeline_stage_steps: UploadPipeline %s no longer exists (deleted/retried) - aborting",
                        upload_pipeline_id)
        return

    try:
        logging.info("schedule_pipeline_stage_steps: %s", pipeline_stage)
        parallel_tasks = []
        # Skipped steps have an end_date without ever starting
        pipeline_stage_dependent_steps_qs = upload_pipeline.uploadstep_set.filter(pipeline_stage_dependency=pipeline_stage,
                                                                                  start_date__isnull=True,
                                                                                  end_date__isnull=True)
        for upload_step in pipeline_stage_dependent_steps_qs.order_by("sort_order"):
            # Set start date so that they will not be loaded in pipeline_stage_dependent_steps_qs, were it to run again.
            upload_step.start_date = timezone.now()
            upload_step.save()

            task_class = import_class(upload_step.script)
            parallel_tasks.append(task_class.si(upload_step.pk, 0))

        if pipeline_stage == VCFPipelineStage.FINISH:
            # Getting infinite celery.chord_unlock - see #175
            # chord_task = chord(parallel_tasks, pipeline_success_task.si(upload_pipeline_id))
            # So using chain to run in sequence not parallel

            # A repeat call finds the FINISH steps already claimed - a lone success task would close the
            # pipeline under the first chain, whose steps would then be SKIPPED
            finish_steps_already_claimed = not parallel_tasks and upload_pipeline.uploadstep_set.filter(
                pipeline_stage_dependency=VCFPipelineStage.FINISH).exists()
            if not finish_steps_already_claimed:
                # Add on pipeline success task at the end of FINISH jobs
                parallel_tasks.append(pipeline_success_task.si(upload_pipeline_id))
                chain_task = chain(parallel_tasks)
                chain_task.apply_async()
        else:
            for task in parallel_tasks:
                task.apply_async()
    except AttributeError:
        message = get_traceback()
        message += "\nYou probably didn't register your Celery class via app.register_task().\n"
        upload_pipeline.error(message)
    except:
        message = get_traceback()
        upload_pipeline.error(message)


@celery.shared_task
def pipeline_start_task(upload_pipeline_id):
    upload_pipeline = UploadPipeline.objects.get(pk=upload_pipeline_id)
    upload_pipeline.start()


@celery.shared_task
def pipeline_success_task(upload_pipeline_id):
    """ The only thing that takes a VCF pipeline out of PROCESSING - it records the timings, fires the
        success event and reclaims the pipeline's scratch dir (@see UploadPipeline.success).

        The PROCESSING guard makes a repeat run a no-op: FINISH can legitimately be scheduled more than
        once (two DATA_INSERTION steps finishing together each call check_pipeline_stage), and while
        schedule_pipeline_stage_steps de-duplicates the steps on start_date it appends this task
        only when it claimed some (or the pipeline has none). #928: a FINISH step that set SUCCESS
        itself made the guard swallow the real close, so none of the above ran. """
    upload_pipeline = UploadPipeline.objects.get(pk=upload_pipeline_id)
    if upload_pipeline.status == ProcessingStatus.PROCESSING:
        steps = upload_pipeline.uploadstep_set.all()
        values = steps.aggregate(pipeline_start=Min('start_date'), pipeline_end=Max('end_date'))
        pipeline_start = values['pipeline_start']
        pipeline_end = values['pipeline_end']
        processing_seconds_wall_time = (pipeline_end - pipeline_start).total_seconds()
        try:
            processing_seconds_cpu_time = sum((s.end_date - s.start_date).total_seconds() for s in steps)
        except TypeError:
            processing_seconds_cpu_time = None

        upload_pipeline.success(processing_seconds_wall_time=processing_seconds_wall_time,
                                processing_seconds_cpu_time=processing_seconds_cpu_time)
