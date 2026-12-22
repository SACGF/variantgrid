import logging
import os

import celery
import cyvcf2

from analysis.tasks.mutational_signatures_task import calculate_mutational_signature
from annotation.models.models_annotation_run import VCFAnnotationStats
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.tasks.calculate_sample_stats import calculate_vcf_stats
from eventlog.models import create_event
from library.log_utils import get_traceback
from library.utils import full_class_name
from snpdb.enums import ImportStatus, VariantOrigin
from snpdb.import_status import set_vcf_and_samples_import_status
from snpdb.models import VCF
from snpdb.tasks.cohort_genotype_tasks import move_variants_classified_during_import
from snpdb.tasks.sample_locus_count_task import do_sample_locus_count_for_vcf_id
from snpdb.tasks.somalier_tasks import somalier_vcf_id
from snpdb.variant_zygosity_count import (
    create_variant_zygosity_counts,
    update_all_variant_zygosity_counts_for_vcf,
)
from upload.enums import UploadStepTaskType, VCFPipelineStage
from upload.models import (
    ModifiedImportedVariants,
    SimpleVCFImportInfo,
    SkipUploadStepException,
    UploadedVCF,
    UploadedVCFPendingAnnotation,
    UploadPipeline,
    UploadStep,
)
from upload.signals.signals import uploaded_vcf_configured_signal, vcf_import_success_signal
from upload.tasks.vcf.import_vcf_step_task import ImportVCFStepTask
from upload.upload_processing import process_upload_pipeline
from upload.vcf.bulk_manual_variant_entry_linking_vcf_processor import (
    BulkNoGenotypeManualVariantEntryLinkingVCFProcessor,
)
from upload.vcf.vcf_import import (
    configure_vcf_from_header,
    create_cohort_genotype_collection_from_vcf,
    create_import_success_message,
    create_vcf_from_vcf,
    genotype_vcf_processor_factory,
    import_vcf_file,
)
from variantgrid.celery import app


class ImportCreateVCFModelForGenotypeVCFTask(ImportVCFStepTask):
    """ Creates the VCF model from the header, plus its Cohort and CohortGenotypeCollection, and schedules the
        steps run once the variants are annotated.

        "Genotype VCF" in the upload code is the import that builds the sample side - VCF, Samples, Cohort and a
        CohortGenotype row per variant - rather than a VCF with GT calls. A sites-only VCF comes this way too,
        its rows written with unknown zygosity by BulkNoGenotypeVCFProcessor. The rename is #2721 """

    def process_items(self, upload_step):
        vcf_filename = upload_step.input_filename
        upload_pipeline = upload_step.upload_pipeline
        vcf_reader = cyvcf2.VCF(vcf_filename)

        try:
            uploaded_vcf = upload_pipeline.uploadedvcf
            vcf = uploaded_vcf.vcf
            _ = vcf.pk  # Throws exception if VCF is None
            logging.info("VCF already existed - reusing!")
            # Maybe reloading really old VCF - need to re-detect format fields etc
            configure_vcf_from_header(vcf, vcf_reader)
            uploaded_vcf_configured_signal.send(sender=os.path.basename(__file__),
                                                uploaded_vcf=uploaded_vcf, upload_step=upload_step)
        except (AttributeError, UploadedVCF.DoesNotExist):
            vcf = create_vcf_from_vcf(upload_step, vcf_reader)

        # If build not set, end
        if vcf.genome_build is None:
            vcf.import_status = ImportStatus.REQUIRES_USER_INPUT
            vcf.save()

            msg = "Couldn't determine genome build - set it on the VCF page"
            upload_pipeline.terminate_early_for_user_input(msg)
            return

        # If past this point - we have VCF w/genome build
        create_cohort_genotype_collection_from_vcf(vcf, vcf_reader)
        self._create_vcf_stats_step(upload_step)
        self._create_mutational_signature_steps(upload_step, vcf)

    @staticmethod
    def _create_vcf_stats_step(upload_step):
        """ CalculateVCFStatsTask - run once the VCF's variants are annotated """
        UploadStep.objects.create(upload_pipeline=upload_step.upload_pipeline,
                                  name="Calculate VCF Stats",
                                  sort_order=upload_step.upload_pipeline.get_max_step_sort_order() + 1,
                                  task_type=UploadStepTaskType.CELERY,
                                  pipeline_stage_dependency=VCFPipelineStage.ANNOTATION_COMPLETE,
                                  script=full_class_name(CalculateVCFStatsTask))

    @staticmethod
    def _create_mutational_signature_steps(upload_step, vcf):
        """ One per somatic sample, run once the VCF's variants are annotated """
        calculate_mutational_signature_task_class_name = full_class_name(CalculateMutationalSignaturesForSampleTask)
        sort_order = upload_step.upload_pipeline.get_max_step_sort_order()
        for sample in vcf.sample_set.all():
            if sample.variants_type == VariantOrigin.SOMATIC_ONLY:
                sort_order += 1
                UploadStep.objects.create(upload_pipeline=upload_step.upload_pipeline,
                                          name="Calculate Mutational Signature",
                                          sort_order=sort_order,
                                          task_type=UploadStepTaskType.CELERY,
                                          pipeline_stage_dependency=VCFPipelineStage.ANNOTATION_COMPLETE,
                                          input_filename=str(sample.pk),
                                          script=calculate_mutational_signature_task_class_name)


class ImportCreateVCFModelForManualVariantEntryTask(ImportCreateVCFModelForGenotypeVCFTask):
    """ Manual Variant Entry "create as sample": the VCF and its one Sample, linked to the collection.
        The sample is a list of variants to look at together, not an individual, so it gets no mutational
        signature and is kept out of the global zygosity counts. It keeps the VCF stats, which SampleNode
        uses as its count cache """

    @staticmethod
    def _create_mutational_signature_steps(upload_step, vcf):
        pass

    def process_items(self, upload_step):
        super().process_items(upload_step)
        vcf = UploadedVCF.objects.get(upload_pipeline=upload_step.upload_pipeline).vcf
        vcf.variant_zygosity_count = False
        vcf.save()

        mvec = upload_step.file_upload.uploadedmanualvariantentrycollection.collection
        mvec.vcf = vcf
        mvec.save()


class VCFCheckAnnotationTask(ImportVCFStepTask):
    """ Check if all of our variants are annotated, and trigger annotation stage steps if so
        Otherwise, will leave a UploadedVCFPendingAnnotation object with finished=NULL
        which will be tested every time 'annotation_run_complete_signal' fires """

    def process_items(self, upload_step):
        uploaded_vcf = upload_step.get_uploaded_vcf()
        # A retry re-runs this step against the UploadedVCF from the earlier run - start pending annotation again
        UploadedVCFPendingAnnotation.objects.filter(uploaded_vcf=uploaded_vcf).delete()
        pending_annotation = UploadedVCFPendingAnnotation.objects.create(uploaded_vcf=uploaded_vcf)
        annotation_version = AnnotationVersion.latest(upload_step.genome_build)
        variant_annotation_version = annotation_version.variant_annotation_version
        pending_annotation.attempt_schedule_annotation_stage_steps(variant_annotation_version)


class ProcessGenotypeVCFDataTask(ImportVCFStepTask):
    """ Processes a VCF for which vcf data from header has already been made
        (ie via ImportGenotypeVCFTask) - this can run in parallel """

    def process_items(self, upload_step):

        upload_pipeline = upload_step.upload_pipeline
        uploaded_vcf = upload_pipeline.uploadedvcf

        vcf = uploaded_vcf.vcf
        preprocess_vcf_import_info = ModifiedImportedVariants.get_for_pipeline(upload_pipeline)
        bulk_inserter = self._get_vcf_processor(upload_step, vcf.cohort.cohort_genotype_collection,
                                                uploaded_vcf, preprocess_vcf_import_info)
        return import_vcf_file(upload_step, bulk_inserter)

    def _get_vcf_processor(self, upload_step, cohort_genotype_collection, uploaded_vcf, preprocess_vcf_import_info):
        return genotype_vcf_processor_factory(upload_step, cohort_genotype_collection,
                                              uploaded_vcf, preprocess_vcf_import_info)


class ProcessManualVariantEntryGenotypeVCFDataTask(ProcessGenotypeVCFDataTask):
    """ Manual Variant Entry "create as sample" - a sites-only VCF whose ID column links each record
        to its ManualVariantEntry """

    def _get_vcf_processor(self, upload_step, cohort_genotype_collection, uploaded_vcf, preprocess_vcf_import_info):
        return BulkNoGenotypeManualVariantEntryLinkingVCFProcessor(upload_step, cohort_genotype_collection,
                                                                   uploaded_vcf, preprocess_vcf_import_info)


class CalculateVCFStatsTask(ImportVCFStepTask):
    """ Called when pipeline_stage ANNOTATION_COMPLETE done """

    def process_items(self, upload_step):
        annotation_version = AnnotationVersion.latest(upload_step.genome_build)
        vcf = upload_step.upload_pipeline.uploadedvcf.vcf
        calculate_vcf_stats(vcf.pk, annotation_version.pk)

        if vcf_annotation_stats := VCFAnnotationStats.objects.filter(vcf=vcf, vep_skipped_count__gt=0).first():
            message_string = f"CalculateVCFStats may not be accurate as VEP was unable to annotate {vcf_annotation_stats.vep_skipped_count} variants."
            SimpleVCFImportInfo.objects.create(type=SimpleVCFImportInfo.ANNOTATION_SKIPPED, has_more_details=True,
                                               upload_step=upload_step, message_string=message_string)


class CalculateMutationalSignaturesForSampleTask(ImportVCFStepTask):
    """ Called when pipeline_stage ANNOTATION_COMPLETE done """

    def process_items(self, upload_step):
        sample_id = upload_step.input_filename
        calculate_mutational_signature(sample_id)


class UpdateVariantZygosityCountsTask(ImportVCFStepTask):

    def process_items(self, upload_step):
        uploaded_vcf = upload_step.get_uploaded_vcf()
        vcf = uploaded_vcf.vcf
        create_variant_zygosity_counts()  # In case they created any new variants - set them zero
        if vcf.variant_zygosity_count is False:
            raise SkipUploadStepException()
        update_all_variant_zygosity_counts_for_vcf(vcf, '+')


class SampleLocusCountsTask(ImportVCFStepTask):

    def process_items(self, upload_step):
        uploaded_vcf = upload_step.get_uploaded_vcf()

        do_sample_locus_count_for_vcf_id(uploaded_vcf.vcf.pk)


class SomalierVCFTask(ImportVCFStepTask):

    def process_items(self, upload_step):
        uploaded_vcf = upload_step.get_uploaded_vcf()
        vcf = uploaded_vcf.vcf
        if vcf.has_genotype:
            somalier_vcf_id(vcf.pk)
            # The all-vs-all relate is beat scheduled nightly rather than run per import (#393)


class ImportGenotypeVCFSuccessTask(ImportVCFStepTask):

    def process_items(self, upload_step):
        uploaded_vcf = upload_step.get_uploaded_vcf()
        vcf = uploaded_vcf.vcf
        logging.info("ImportVCFSuccessTask for VCF = %s", vcf)

        was_archived = vcf.data_archived
        archived_by = vcf.data_archived_by
        archived_from = vcf.data_restorable_from
        if was_archived:
            vcf.data_archived_date = None
            vcf.data_archived_by = None
            vcf.data_archive_reason = None
            vcf.data_restorable_from = None

        # Before the VCF can be analysed
        move_variants_classified_during_import(vcf.cohort.cohort_genotype_collection)

        set_vcf_and_samples_import_status(vcf, ImportStatus.SUCCESS)

        if was_archived:
            create_event(archived_by, "vcf_restored",
                         details=f"vcf_id={vcf.pk} name={vcf.name!r} restored_from={archived_from!r}")

        vcf_import_success_signal.send(sender=os.path.basename(__file__), vcf=vcf)

        create_import_success_message(vcf)


@celery.shared_task
def reload_vcf_task(upload_pipeline_id, vcf_id):
    """ Needs to be done thread safely for zygosity count """

    upload_pipeline = UploadPipeline.objects.get(pk=upload_pipeline_id)
    try:
        if vcf_id:
            vcf = VCF.objects.get(pk=vcf_id)
            vcf.import_status = ImportStatus.IMPORTING
            vcf.save()

            logging.info("VariantCount")
            # A failed first attempt may never have counted, so there is nothing to subtract
            update_all_variant_zygosity_counts_for_vcf(vcf, '-', skip_if_cannot_delete=True)

            logging.info("Delete internal data")
            vcf.delete_internal_data()

        logging.info("Reloading pipeline")
        process_upload_pipeline(upload_pipeline)
    except Exception:
        # The retry already claimed the pipeline as CREATED - put it back to ERROR so it can be retried again
        upload_pipeline.error(get_traceback())


ImportCreateVCFModelForGenotypeVCFTask = app.register_task(ImportCreateVCFModelForGenotypeVCFTask())
ImportCreateVCFModelForManualVariantEntryTask = app.register_task(ImportCreateVCFModelForManualVariantEntryTask())
VCFCheckAnnotationTask = app.register_task(VCFCheckAnnotationTask())
ProcessGenotypeVCFDataTask = app.register_task(ProcessGenotypeVCFDataTask())
ProcessManualVariantEntryGenotypeVCFDataTask = app.register_task(ProcessManualVariantEntryGenotypeVCFDataTask())
CalculateVCFStatsTask = app.register_task(CalculateVCFStatsTask())
CalculateMutationalSignaturesForSampleTask = app.register_task(CalculateMutationalSignaturesForSampleTask())
UpdateVariantZygosityCountsTask = app.register_task(UpdateVariantZygosityCountsTask())
SampleLocusCountsTask = app.register_task(SampleLocusCountsTask())
SomalierVCFTask = app.register_task(SomalierVCFTask())
ImportGenotypeVCFSuccessTask = app.register_task(ImportGenotypeVCFSuccessTask())
