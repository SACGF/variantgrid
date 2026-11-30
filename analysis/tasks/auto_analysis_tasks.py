import celery
from django.db.models import Q

from analysis.auto_launch import (
    auto_launch_analysis_templates_for_sample,
    auto_launch_group_analyses_for_failed_file,
    auto_launch_group_analyses_for_sample,
)
from analysis.enums import AnalysisTemplateRunTrigger
from analysis.models.models_analysis import CohortAnalysisTemplateRun, SampleAnalysisTemplateRun
from analysis.models.nodes.analysis_node import AnalysisNode
from analysis.models.nodes.node_utils import (
    get_nodes_reading_samples_q,
    reload_analysis_nodes,
    update_node_warnings,
)
from annotation.models import AnnotationVersion
from snpdb.models import VCF, Sample


@celery.shared_task
def auto_run_analyses_for_sample(sample_id: int, trigger: AnalysisTemplateRunTrigger, skip_already_analysed: bool):
    sample = Sample.objects.get(pk=sample_id)
    if sample.vcf.data_archived:
        return  # Don't auto-launch analyses against archived data
    user = sample.vcf.user
    auto_launch_analysis_templates_for_sample(user, sample, trigger,
                                              skip_already_analysed=skip_already_analysed)


@celery.shared_task
def auto_run_analyses_for_vcf(vcf_id: int, trigger: AnalysisTemplateRunTrigger, skip_already_analysed: bool):
    vcf = VCF.objects.get(pk=vcf_id)
    if vcf.data_archived:
        return  # Don't auto-launch analyses against archived data

    for sample in vcf.sample_set.all():
        auto_launch_analysis_templates_for_sample(vcf.user, sample, trigger,
                                                  skip_already_analysed=skip_already_analysed)
        auto_launch_group_analyses_for_sample(vcf.user, sample)


@celery.shared_task
def auto_run_group_analyses_for_sample(sample_id: int):
    """ A sample linked to its extraction / patient after import - the link may be what a group was waiting on """
    sample = Sample.objects.get(pk=sample_id)
    auto_launch_group_analyses_for_sample(sample.vcf.user, sample, reload_existing=False)


@celery.shared_task
def auto_run_group_analyses_for_failed_file(path: str):
    """ A failed import may be the file a group is blocked on """
    auto_launch_group_analyses_for_failed_file(path)


@celery.shared_task
def reload_auto_analyses_for_vcf(vcf_id: int):
    """ On VCF re-import, reload nodes in any existing auto-analyses so node counts stay fresh. A run left
        on a superseded annotation version is never looked up again (@see get_sample_analysis), so it stays """
    vcf = VCF.objects.get(pk=vcf_id)
    current = {"analysis_template_run__analysis__annotation_version": AnnotationVersion.latest(vcf.genome_build,
                                                                                               validate=False)}

    for satr in SampleAnalysisTemplateRun.objects.filter(sample__vcf=vcf, **current):
        reload_analysis_nodes(satr.analysis_template_run.analysis_id)

    # The VCF's cohort auto-analysis may also have stale node counts
    for catr in CohortAnalysisTemplateRun.objects.filter(cohort=vcf.cohort, **current):
        reload_analysis_nodes(catr.analysis_template_run.analysis_id)


@celery.shared_task
def update_node_warnings_for_replaced_vcfs(vcf_id: int):
    """ The VCFs this one replaced (#2929), through every earlier re-send: an analysis left reading one isn't
        reloaded, so its nodes' cards would only name the latest VCF once they next load """
    replaced_vcfs = VCF.get_earlier_vcfs([vcf_id])[vcf_id]
    if sample_ids := list(Sample.objects.filter(vcf__in=replaced_vcfs).values_list("pk", flat=True)):
        q = Q(cohortnode__cohort__vcf__in=replaced_vcfs) | get_nodes_reading_samples_q(sample_ids)
        update_node_warnings(AnalysisNode.objects.filter(q).distinct())
