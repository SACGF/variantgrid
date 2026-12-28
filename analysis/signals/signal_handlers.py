import logging

import celery
from django.db import transaction

from analysis.enums import AnalysisTemplateRunTrigger
from analysis.models.models_analysis import AutoLaunchAnalysisTemplate
from analysis.models.nodes.node_utils import cancel_node_tasks
from analysis.models.nodes.node_version import NodeTask
from analysis.tasks.auto_analysis_tasks import (
    auto_run_analyses_for_sample,
    auto_run_analyses_for_vcf,
    auto_run_group_analyses_for_failed_file,
    auto_run_group_analyses_for_sample,
    reload_auto_analyses_for_vcf,
    update_node_warnings_for_replaced_vcfs,
)
from analysis.tasks.karyomapping_tasks import create_genome_karyomapping_for_trio
from analysis.tasks.variant_tag_tasks import (
    analysis_tag_nodes_set_dirty,
    update_analysis_tag_node_count_config,
    variant_tag_created_task,
    variant_tag_deleted_in_analysis_task,
)
from patients.enums import SampleSourceLevel
from snpdb.enums import ImportStatus


def variant_tag_create(sender, instance, created=False, **kwargs):
    if created:
        if instance.analysis:
            analysis_tag_nodes_set_dirty(instance.analysis, instance.tag, visible=True)
            update_analysis_tag_node_count_config(instance.analysis, instance.tag)
        # want to be as quick as we can so do analysis reload + liftover async
        # Need to launch this at end of transaction so we know VariantTag is in DB for celery job
        celery_task = variant_tag_created_task.si(instance.pk)
        transaction.on_commit(lambda: celery_task.apply_async())


def variant_tag_delete(sender, instance, **kwargs):
    if instance.analysis:
        analysis_tag_nodes_set_dirty(instance.analysis, instance.tag, visible=True)
        update_analysis_tag_node_count_config(instance.analysis, instance.tag)
        # want to be as quick as we can so do analysis reload + liftover async
        celery_task = variant_tag_deleted_in_analysis_task.si(instance.analysis_id, instance.tag_id)
        transaction.on_commit(lambda: celery_task.apply_async())


def analysis_pre_delete(sender, instance, **kwargs):  # pylint: disable=unused-argument
    """ Deleting an analysis cascades into NodeCache, and post_delete_node_cache drops that node's
        VariantCollection partition (AccessExclusiveLock). A node mid-load holds AccessShareLock on
        it, so the delete blocks behind the load in the web request, or the two deadlock - stop the
        loads first. Registered from apps.ready() rather than beside the model: models_analysis is
        imported by node_version, which is where NodeTask lives. SACGF/variantgrid_com#2 """
    node_task_qs = NodeTask.objects.filter(node_version__node__analysis=instance, celery_task__isnull=False)
    cancel_node_tasks(node_task_qs)


def handle_vcf_import_success(*args, **kwargs):
    vcf = kwargs["vcf"]

    # Launch tasks using celery, so that it doesn't take down the VCF import if something fails
    # Chain: create new auto-analyses for samples that don't have one, then reload nodes in any
    # existing auto-analyses (handles re-imports where node counts may be stale), then warn on the
    # cards of the nodes left reading a VCF this one replaced
    celery.chain(
        auto_run_analyses_for_vcf.si(vcf.pk, AnalysisTemplateRunTrigger.VCF_IMPORT, skip_already_analysed=True),
        reload_auto_analyses_for_vcf.si(vcf.pk),
        update_node_warnings_for_replaced_vcfs.si(vcf.pk),
    ).apply_async()


def handle_upload_pipeline_failed(sender, upload_pipeline, **kwargs):  # pylint: disable=unused-argument
    """ The last file a group was waiting on failing would otherwise go unreported """
    if not (path := upload_pipeline.file_upload.path):
        return
    if _has_group_auto_launches():
        transaction.on_commit(auto_run_group_analyses_for_failed_file.si(path).apply_async)


def handle_active_sample_gene_list_created(sender, instance, created, **kwargs):  # pylint: disable=unused-argument
    # At the moment, VCFs are sent up by API or found via sequencing scan can be imported BEFORE QCGeneLists
    # which become SampleGeneList/ActiveSampleGeneList
    # So the 1st time we called auto_launch it would have skipped the templates that requires_sample_gene_list
    # As they would have failed. Now we have them, try again to now run previously skipped

    if created:
        sample = instance.sample
        if sample.import_status == ImportStatus.SUCCESS:
            # Launch tasks using celery, so that it doesn't take down the VCF import if something fails
            celery_task = auto_run_analyses_for_sample.si(sample.pk, AnalysisTemplateRunTrigger.SAMPLE_GENE_LIST,
                                                          skip_already_analysed=True)
            transaction.on_commit(lambda: celery_task.apply_async())
        else:
            logging.warning("Skipping auto analysis for sample: %s, import_status=%s",
                            sample, sample.get_import_status_display())


def handle_sample_saved(sender, instance, created, **kwargs):  # pylint: disable=unused-argument
    """ Linking a sample to its extraction / patient (seqauto, a patient import, extraction matching) can come
        after its VCF imported, and the link may be what a group auto-launch was waiting on """
    if created or instance.import_status != ImportStatus.SUCCESS:
        return
    if not (instance.extraction_id or instance.patient_id):
        return
    if not instance.group_link_tracker.changed():
        return
    if _has_group_auto_launches():
        transaction.on_commit(auto_run_group_analyses_for_sample.si(instance.pk).apply_async)


def _has_group_auto_launches() -> bool:
    return AutoLaunchAnalysisTemplate.objects.exclude(launch_level=SampleSourceLevel.SAMPLE).exists()


def trio_post_save_handler(sender, instance, **kwargs):
    created = kwargs.get("created")
    if created:
        celery_task = create_genome_karyomapping_for_trio.si(instance.pk)  # @UndefinedVariable
        transaction.on_commit(celery_task.apply_async)


def handle_vcf_archived(sender, vcf, **kwargs):  # pylint: disable=unused-argument
    """ Refresh existing analyses so cached q-objects/node statuses reflect the archive.
        reload_analysis_nodes (called per-analysis inside) bumps node.version -> invalidates the cache key and
        re-evaluates errors (which include archive checks) """
    reload_auto_analyses_for_vcf.delay(vcf.pk)
