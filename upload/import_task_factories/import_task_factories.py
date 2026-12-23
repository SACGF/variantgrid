
import json

import pandas as pd
from django.conf import settings
from pandas.errors import EmptyDataError

from annotation.tasks.process_manual_variants_task import ManualVariantsCreateVCFTask
from genes.canonical_transcripts.create_canonical_transcripts import is_gene_table
from library.django_utils.django_file_utils import get_import_processing_filename
from library.utils import full_class_name, import_class
from patients.models import PatientColumns
from upload.enums import UploadedFileTypes, UploadStepTaskType, VCFPipelineStage
from upload.import_task_factories.abstract_vcf_import_task_factory import (
    AbstractVCFImportTaskFactory,
)
from upload.import_task_factories.import_task_factory import ImportTaskFactory
from upload.models import (
    UploadedAnalysis,
    UploadedBed,
    UploadedClassificationImport,
    UploadedGeneCoverage,
    UploadedGeneList,
    UploadedGeneTable,
    UploadedLiftover,
    UploadedManualVariantEntryCollection,
    UploadedPatientRecords,
    UploadedPedFile,
    UploadedVariantTags,
    UploadedVCF,
    UploadedWikiCollection,
    UploadPipeline,
    UploadStep,
)
from upload.tasks import import_gene_level_cnv_task, import_splicegirl_vcf_task
from upload.tasks.import_analysis_task import ImportAnalysisTask
from upload.tasks.import_bedfile_task import ImportBedFileTask
from upload.tasks.import_dragen_tso500_all_fusions_task import (
    DragenTSO500AllFusionsCreateVCFTask,
    DragenTSO500AllFusionsInsertTask,
)
from upload.tasks.import_gene_coverage_task import ImportGeneCoverageTask
from upload.tasks.import_gene_level_cnv_task import (
    GeneLevelCNVCreateVCFTask,
    GeneLevelCNVInsertTask,
)
from upload.tasks.import_gene_list_task import ImportGeneListTask
from upload.tasks.import_gene_table_task import ImportGeneTableTask
from upload.tasks.import_patient_records_task import ImportPatientRecords
from upload.tasks.import_ped_task import ImportPedTask
from upload.tasks.import_splicegirl_vcf_task import SpliceGirlCreateVCFTask
from upload.tasks.import_variant_tags_task import VariantTagsCreateVCFTask, VariantTagsInsertTask
from upload.tasks.import_wiki_task import (
    ImportGeneWikiCollection,
    VariantWikiCreateVCFTask,
    VariantWikiInsertTask,
)
from upload.tasks.vcf.genotype_vcf_tasks import (
    ImportCreateVCFModelForGenotypeVCFTask,
    ImportCreateVCFModelForManualVariantEntryTask,
    ImportGenotypeVCFSuccessTask,
    ProcessGenotypeVCFDataTask,
    ProcessManualVariantEntryGenotypeVCFDataTask,
    SampleLocusCountsTask,
    SomalierVCFTask,
    UpdateVariantZygosityCountsTask,
    VCFCheckAnnotationTask,
)
from upload.tasks.vcf.import_vcf_tasks import (
    GeneLevelInsertEventsTask,
    GeneLevelPreprocessVCFTask,
    ImportCreateUploadedVCFTask,
    LiftoverCompleteTask,
    LiftoverCreateVCFTask,
    LiftoverPreprocessVCFTask,
    PreprocessAndAnnotateVCFTask,
    ProcessVCFClinGenAlleleTask,
    ProcessVCFLinkAllelesSetMaxVariantTask,
    ProcessVCFLinkManualVariantEntrySetMaxVariantTask,
    ProcessVCFSetMaxVariantTask,
)
from upload.tso500 import dragen_all_fusions_parser
from upload.upload_metadata import GENOME_BUILD, SEQUENCING_RUN, VCF_METADATA_KEYS


def _csv_header_columns(filename) -> list[str]:
    """ Column names from a CSV's header row, [] for an empty file (pandas raises rather than returning no columns) """
    try:
        return list(pd.read_csv(filename, nrows=1).columns)
    except EmptyDataError:
        return []


class BedImportTaskFactory(ImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.BED

    def get_possible_extensions(self):
        return ['bed']

    def get_data_classes(self):
        return [UploadedBed]

    def create_import_task(self, upload_pipeline):
        return ImportBedFileTask.si(upload_pipeline.pk)


class GeneListImportTaskFactory(ImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.GENE_LIST

    def get_possible_extensions(self):
        return ['tsv', 'csv', 'txt']

    def get_data_classes(self):
        return [UploadedGeneList]

    def get_processing_ability(self, user, filename, file_extension):
        # TODO: Check actually contains genes... but will be overriden by other CSV handlers
        return 1

    def create_import_task(self, upload_pipeline):
        return ImportGeneListTask.si(upload_pipeline.pk)


class GeneTableImportTaskFactory(ImportTaskFactory):
    """ The genes on a panel and the transcript to use for each, imported as a CanonicalTranscriptCollection.

        A tsv full of gene symbols, so GeneListImportTaskFactory would otherwise claim it on its
        default ability of 1 """

    def get_uploaded_file_type(self):
        return UploadedFileTypes.GENE_TABLE

    def get_possible_extensions(self):
        return ['tsv', 'txt']

    def get_metadata_keys(self):
        return frozenset({GENOME_BUILD})

    def get_data_classes(self):
        return [UploadedGeneTable]

    def get_processing_ability(self, user, filename, file_extension):
        if is_gene_table(filename):
            return 1000
        return 0

    def create_import_task(self, upload_pipeline):
        return ImportGeneTableTask.si(upload_pipeline.pk)


class DragenTSO500AllFusionsImportTaskFactory(AbstractVCFImportTaskFactory):
    """ Illumina DRAGEN TSO 500's AllFusions.csv - one vendor's format, not a standard.

        Its rows become gene-level variants, written as a VCF so they go through the normal insert
        pipeline. Only the bcftools stages are skipped - they all need a reference base a gene-level
        locus does not have. @see upload.tasks.import_dragen_tso500_all_fusions_task

        A csv full of gene symbols, so GeneListImportTaskFactory would otherwise claim it on its
        default ability of 1 """

    @property
    def enabled(self) -> bool:
        return settings.VARIANT_GENE_LEVEL_ENABLED

    def get_uploaded_file_type(self):
        return UploadedFileTypes.DRAGEN_TSO500_ALL_FUSIONS

    def get_possible_extensions(self):
        return ['csv']

    def get_data_classes(self):
        return [UploadedVCF]

    def get_metadata_keys(self):
        # Becomes a VCF with a sample, so it takes the same keys a VCF does - including genome_build,
        # which the file itself declares nowhere - and the run, which it names 'NA' and which keys the
        # DragenTSO500CombinedVariantOutput row
        return VCF_METADATA_KEYS | {SEQUENCING_RUN}

    def get_processing_ability(self, user, filename, file_extension):
        if dragen_all_fusions_parser.can_process_file(filename):
            return 1000
        return 0

    def _get_vcf_filename(self, upload_pipeline) -> str:
        return get_import_processing_filename(upload_pipeline.pk, "dragen_tso500_all_fusions.vcf")

    def get_pre_vcf_task(self, upload_pipeline):
        """ Write the fusion variants as a VCF for the pipeline to insert """
        upload_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                                name="Create DRAGEN TSO500 AllFusions Variant VCF",
                                                sort_order=self.get_sort_order(),
                                                task_type=UploadStepTaskType.CELERY,
                                                pipeline_stage=VCFPipelineStage.PRE_DATA_INSERTION,
                                                script=full_class_name(DragenTSO500AllFusionsCreateVCFTask),
                                                input_filename=upload_pipeline.file_upload.get_filename(),
                                                output_filename=self._get_vcf_filename(upload_pipeline))
        return DragenTSO500AllFusionsCreateVCFTask.si(upload_step.pk, 0)

    def get_create_data_from_vcf_header_task_class(self):
        # The VCF we wrote declares its sample and source, so the standard header path makes the
        # VCF/Sample/Cohort/CohortGenotypeCollection the way it does for a lab's VCF
        return ImportCreateVCFModelForGenotypeVCFTask

    def _get_preprocess_class(self) -> type:
        return GeneLevelPreprocessVCFTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        # Each row carries a genotype and its caller's data in INFO, so the standard bulk importer
        # writes the CohortGenotypes by SQL COPY
        return ProcessGenotypeVCFDataTask

    def get_post_data_insertion_classes(self):
        return [DragenTSO500AllFusionsInsertTask, VCFCheckAnnotationTask]

    def get_finish_task_classes(self):
        # pipeline_success_task closes the pipeline off the end of the FINISH chain, so nothing here
        # takes it out of PROCESSING before ImportGenotypeVCFSuccessTask releases the VCF
        return [ImportGenotypeVCFSuccessTask]


class GeneLevelCNVImportTaskFactory(AbstractVCFImportTaskFactory):
    """ A CNV caller's VCF whose records are whole-gene calls - what says so is the segment field
        naming a gene (settings.VCF_GENE_LEVEL_SEGMENT_FIELDS, DRAGEN TSO 500's SEGID).

        The records are rewritten onto the gene-level contig and inserted by the normal pipeline;
        only the bcftools stages are skipped, as they need a reference base a gene-level locus does
        not have. @see upload.tasks.import_gene_level_cnv_task

        An ordinary VCF, so GenotypeVCFImportFactory would otherwise claim it and store the caller's
        target windows as structural variants. """

    @property
    def enabled(self) -> bool:
        return settings.VARIANT_GENE_LEVEL_ENABLED

    def get_uploaded_file_type(self):
        return UploadedFileTypes.GENE_LEVEL_CNV_VCF

    def get_data_classes(self):
        return [UploadedVCF]

    def get_metadata_keys(self):
        return VCF_METADATA_KEYS

    def get_processing_ability(self, user, filename, file_extension):
        if import_gene_level_cnv_task.can_process_file(filename):
            return 1000
        return 0

    def _get_vcf_filename(self, upload_pipeline) -> str:
        return get_import_processing_filename(upload_pipeline.pk, "gene_level_cnv.vcf")

    def get_pre_vcf_task(self, upload_pipeline):
        """ Rewrite the caller's whole-gene calls as gene-level records for the pipeline to insert """
        upload_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                                name="Create Gene-Level CNV VCF",
                                                sort_order=self.get_sort_order(),
                                                task_type=UploadStepTaskType.CELERY,
                                                pipeline_stage=VCFPipelineStage.PRE_DATA_INSERTION,
                                                script=full_class_name(GeneLevelCNVCreateVCFTask),
                                                input_filename=upload_pipeline.file_upload.get_filename(),
                                                output_filename=self._get_vcf_filename(upload_pipeline))
        return GeneLevelCNVCreateVCFTask.si(upload_step.pk, 0)

    def get_create_data_from_vcf_header_task_class(self):
        # The VCF we wrote keeps the caller's samples, contigs and FORMAT lines, so the standard
        # header path makes the VCF/Sample/Cohort/CohortGenotypeCollection it would have made anyway
        return ImportCreateVCFModelForGenotypeVCFTask

    def _get_preprocess_class(self) -> type:
        return GeneLevelPreprocessVCFTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        # Each record carries the sample's copy ratio, so the standard bulk importer writes the
        # CohortGenotypes by SQL COPY
        return ProcessGenotypeVCFDataTask

    def get_post_data_insertion_classes(self):
        return [GeneLevelCNVInsertTask, VCFCheckAnnotationTask]

    def get_finish_task_classes(self):
        # pipeline_success_task closes the pipeline off the end of the FINISH chain, so nothing here
        # takes it out of PROCESSING before ImportGenotypeVCFSuccessTask releases the VCF
        return [ImportGenotypeVCFSuccessTask]


class SpliceGirlImportTaskFactory(AbstractVCFImportTaskFactory):
    """ SpliceGirl's SpliceVariants.vcf - the TSO 500 RNA arm's splice calls, each written as a <DEL>
        from one breakpoint to the other. What says so is the '##source=SpliceGirl' header line.

        The records are rewritten as gene-level splice events and inserted by the normal pipeline;
        only the bcftools stages are skipped, as they need a reference base a gene-level locus does
        not have. @see upload.tasks.import_splicegirl_vcf_task

        An ordinary VCF, so GenotypeVCFImportFactory would otherwise claim it and store each junction
        as a genomic deletion. """

    @property
    def enabled(self) -> bool:
        return settings.VARIANT_GENE_LEVEL_ENABLED

    def get_uploaded_file_type(self):
        return UploadedFileTypes.GENE_LEVEL_SPLICE_VCF

    def get_data_classes(self):
        return [UploadedVCF]

    def get_metadata_keys(self):
        return VCF_METADATA_KEYS

    def get_processing_ability(self, user, filename, file_extension):
        if import_splicegirl_vcf_task.can_process_file(filename):
            return 1000
        return 0

    def _get_vcf_filename(self, upload_pipeline) -> str:
        return get_import_processing_filename(upload_pipeline.pk, "gene_level_splice.vcf")

    def get_pre_vcf_task(self, upload_pipeline):
        """ Rewrite the caller's junctions as gene-level records for the pipeline to insert """
        upload_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                                name="Create Gene-Level Splice VCF",
                                                sort_order=self.get_sort_order(),
                                                task_type=UploadStepTaskType.CELERY,
                                                pipeline_stage=VCFPipelineStage.PRE_DATA_INSERTION,
                                                script=full_class_name(SpliceGirlCreateVCFTask),
                                                input_filename=upload_pipeline.file_upload.get_filename(),
                                                output_filename=self._get_vcf_filename(upload_pipeline))
        return SpliceGirlCreateVCFTask.si(upload_step.pk, 0)

    def get_create_data_from_vcf_header_task_class(self):
        # The VCF we wrote keeps the caller's sample, source, contigs and FORMAT lines, so the standard
        # header path makes the VCF/Sample/Cohort/CohortGenotypeCollection it would have made anyway
        return ImportCreateVCFModelForGenotypeVCFTask

    def _get_preprocess_class(self) -> type:
        return GeneLevelPreprocessVCFTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        # Each record carries the sample's read support, so the standard bulk importer writes the
        # CohortGenotypes by SQL COPY
        return ProcessGenotypeVCFDataTask

    def get_post_data_insertion_classes(self):
        # A splice event has no record of its own - the alt and INFO carry everything
        return [VCFCheckAnnotationTask]

    def get_finish_task_classes(self):
        return [ImportGenotypeVCFSuccessTask]


class AnalysisImportTaskFactory(ImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.ANALYSIS

    def get_possible_extensions(self):
        return ['json']

    def get_data_classes(self):
        return [UploadedAnalysis]

    def get_processing_ability(self, user, filename, file_extension):
        # Analysis exports are small, so read it to claim only our own JSON
        try:
            with open(filename, encoding="utf-8") as f:
                analysis_data = json.load(f)
        except Exception:  # Every JSON factory is asked, so a shape we can't read is someone else's file
            return 0
        if isinstance(analysis_data, dict) and {"analysis", "nodes", "edges"} <= analysis_data.keys():
            return 1
        return 0

    def create_import_task(self, upload_pipeline):
        return ImportAnalysisTask.si(upload_pipeline.pk)


class GeneCoverageImportTaskFactory(ImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.GENE_COVERAGE

    def get_possible_extensions(self):
        return ['txt', 'tsv', 'tsv.gz']

    def get_data_classes(self):
        return [UploadedGeneCoverage]

    def get_processing_ability(self, user, filename, file_extension):
        if ImportGeneCoverageTask.can_process_file(filename):
            return 1000000
        return 0

    def create_import_task(self, upload_pipeline):
        return ImportGeneCoverageTask.si(upload_pipeline.pk)


class PatientRecordsImportTaskFactory(ImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.PATIENT_RECORDS

    def get_possible_extensions(self):
        return ['csv']

    def get_data_classes(self):
        return [UploadedPatientRecords]

    def get_processing_ability(self, user, filename, file_extension):
        try:
            df = pd.read_csv(filename, encoding='unicode_escape')
        except Exception:  # Every CSV factory is asked, so a shape we can't read is someone else's file
            return 0
        if PatientColumns.PATIENT_LAST_NAME in df.columns:
            return 1000
        return 0

    def create_import_task(self, upload_pipeline):
        return ImportPatientRecords.si(upload_pipeline.pk)


class PedImportTaskFactory(ImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.PED

    def get_possible_extensions(self):
        return ['ped']

    def get_data_classes(self):
        return [UploadedPedFile]

    def create_import_task(self, upload_pipeline):
        return ImportPedTask.si(upload_pipeline.pk)


class GenotypeVCFImportFactory(AbstractVCFImportTaskFactory):
    """ This doesn't do anything, just needed to be consistent with the other ones... """

    def get_uploaded_file_type(self):
        return UploadedFileTypes.VCF

    def get_data_classes(self):
        return [UploadedVCF]

    def get_metadata_keys(self):
        # Consumed in vcf_import.create_vcf_from_vcf / configure_vcf_from_header
        return VCF_METADATA_KEYS

    def get_create_data_from_vcf_header_task_class(self):
        return ImportCreateVCFModelForGenotypeVCFTask

    def _get_preprocess_class(self) -> type:
        return PreprocessAndAnnotateVCFTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        return ProcessGenotypeVCFDataTask

    def get_post_data_insertion_classes(self):
        classes = [VCFCheckAnnotationTask,
                   UpdateVariantZygosityCountsTask,
                   SampleLocusCountsTask]
        if settings.SOMALIER.get("enabled"):
            classes.append(SomalierVCFTask)
        return classes

    def get_finish_task_classes(self):
        finish_task_classes = []

        for class_name in settings.FINISH_IMPORT_VCF_STEP_TASKS_CLASSES:
            finish_task_classes.append(import_class(class_name))

        finish_task_classes.append(ImportGenotypeVCFSuccessTask)
        return finish_task_classes


class VCFInsertVariantsOnlyImportFactory(AbstractVCFImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.VCF_INSERT_VARIANTS_ONLY

    def get_data_classes(self):
        return [UploadedManualVariantEntryCollection, UploadedClassificationImport, UploadedVCF]

    def get_processing_ability(self, user, filename, file_extension):
        # Variants Only should only ever be explicitly chosen as a file type
        # Never detected and set on an uploaded file
        return 0

    def get_create_data_from_vcf_header_task_class(self):
        return ImportCreateUploadedVCFTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        return ProcessVCFSetMaxVariantTask

    def get_post_data_insertion_classes(self):
        return [VCFCheckAnnotationTask]


class GeneLevelInsertVariantsOnlyImportFactory(VCFInsertVariantsOnlyImportFactory):
    """ As VCFInsertVariantsOnlyImportFactory, for gene-level variants - a classification naming
        'BCR::ABL1' comes in this way, so that a fusion enters the database by the same pipeline as
        every other variant. @see snpdb.gene_level_variants """

    @property
    def enabled(self) -> bool:
        return settings.VARIANT_GENE_LEVEL_ENABLED

    def get_uploaded_file_type(self):
        return UploadedFileTypes.GENE_LEVEL_INSERT_VARIANTS_ONLY

    def _get_preprocess_class(self) -> type:
        return GeneLevelPreprocessVCFTask

    def get_post_data_insertion_classes(self):
        return [GeneLevelInsertEventsTask, VCFCheckAnnotationTask]


def _get_manual_variants_create_vcf_task(factory: AbstractVCFImportTaskFactory, upload_pipeline: UploadPipeline):
    """ Manual Variant Entry's file is the VCF this step makes from the collection's entries """
    upload_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                            name="Create Manual Variant Entry VCF",
                                            sort_order=factory.get_sort_order(),
                                            task_type=UploadStepTaskType.CELERY,
                                            pipeline_stage=VCFPipelineStage.PRE_DATA_INSERTION,
                                            script=full_class_name(ManualVariantsCreateVCFTask),
                                            output_filename=upload_pipeline.file_upload.get_filename())
    return ManualVariantsCreateVCFTask.si(upload_step.pk, 0)


class ManualVariantEntryImportFactory(AbstractVCFImportTaskFactory):

    def get_uploaded_file_type(self):
        return UploadedFileTypes.MANUAL_VARIANT_ENTRY

    def get_data_classes(self):
        return [UploadedManualVariantEntryCollection, UploadedClassificationImport, UploadedVCF]

    def get_processing_ability(self, user, filename, file_extension):
        # Variants Only should only ever be explicitly chosen as a file type
        # Never detected and set on an uploaded file
        return 0

    def get_pre_vcf_task(self, upload_pipeline):
        return _get_manual_variants_create_vcf_task(self, upload_pipeline)

    def get_create_data_from_vcf_header_task_class(self):
        return ImportCreateUploadedVCFTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        return ProcessVCFLinkManualVariantEntrySetMaxVariantTask

    def get_post_data_insertion_classes(self):
        return [VCFCheckAnnotationTask]


class ManualVariantEntrySampleImportFactory(GenotypeVCFImportFactory):
    """ Manual Variant Entry "create as sample" - the standard VCF import (VCF, one Sample named after the
        upload, cohort genotypes), still linking each record to its ManualVariantEntry.

        The sample is a list of variants to examine together rather than an individual, so none of the
        per-sample steps (zygosity counts, locus counts, somalier, mutational signatures) run """

    def get_uploaded_file_type(self):
        return UploadedFileTypes.MANUAL_VARIANT_ENTRY_SAMPLE

    def get_data_classes(self):
        # The collection has the genome build before the VCF is made from the header
        return [UploadedManualVariantEntryCollection, UploadedVCF]

    def get_processing_ability(self, user, filename, file_extension):
        # Only ever set by create_manual_variants, never detected on an uploaded file
        return 0

    def get_pre_vcf_task(self, upload_pipeline):
        return _get_manual_variants_create_vcf_task(self, upload_pipeline)

    def get_create_data_from_vcf_header_task_class(self):
        return ImportCreateVCFModelForManualVariantEntryTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        return ProcessManualVariantEntryGenotypeVCFDataTask

    def get_post_data_insertion_classes(self):
        return [VCFCheckAnnotationTask]

    def get_finish_task_classes(self):
        return [ImportGenotypeVCFSuccessTask]


class LiftoverImportFactory(AbstractVCFImportTaskFactory):
    """ Converts variants to a different genome build, linking via Allele records
        The Allele PK is written into VCF record column #3 (ID) which BulkAlleleLinkingVCFProcessor uses to
        links the new variant to Allele via VariantAllele @see https://github.com/SACGF/variantgrid/wiki/Liftover """
    def get_uploaded_file_type(self):
        return UploadedFileTypes.LIFTOVER

    def get_data_classes(self):
        return [UploadedLiftover, UploadedVCF]

    def get_processing_ability(self, user, filename, file_extension):
        # Variants Only should only ever be explicitly chosen as a file type
        # Never detected and set on an uploaded file
        return 0

    def get_pre_vcf_task(self, upload_pipeline):
        # If source_vcf/source_genome_build are set, need to convert to produce allele VCF for genome_build
        liftover = upload_pipeline.file_upload.uploadedliftover.liftover
        pre_vcf_task = None
        if liftover.source_genome_build:
            output_filename = upload_pipeline.file_upload.get_filename()
            unknown_variants_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                                              name="Liftover Source VCF",
                                                              sort_order=self.get_sort_order(),
                                                              task_type=UploadStepTaskType.CELERY,
                                                              pipeline_stage=VCFPipelineStage.PRE_DATA_INSERTION,
                                                              script=full_class_name(LiftoverCreateVCFTask),
                                                              input_filename=liftover.source_vcf,
                                                              output_filename=output_filename)
            pre_vcf_task = LiftoverCreateVCFTask.si(unknown_variants_step.pk, 0)
        return pre_vcf_task

    def _get_preprocess_class(self) -> type:
        return LiftoverPreprocessVCFTask

    def get_create_data_from_vcf_header_task_class(self):
        return ImportCreateUploadedVCFTask

    def get_known_variants_parallel_vcf_processing_task_class(self):
        return ProcessVCFLinkAllelesSetMaxVariantTask

    def get_post_data_insertion_classes(self):
        return [VCFCheckAnnotationTask]

    def get_finish_task_classes(self):
        return [LiftoverCompleteTask]


class VariantTagsImportTaskFactory(VCFInsertVariantsOnlyImportFactory):
    """ VariantTags may have variants we don't know about, so need to create a VCF and run them through
        VCFInsertVariantsOnly pipeline, then afterwards we can insert tags """

    def get_uploaded_file_type(self):
        return UploadedFileTypes.VARIANT_TAGS

    def get_possible_extensions(self):
        return ['csv']

    def get_data_classes(self):
        return [UploadedVariantTags, UploadedVCF]

    @staticmethod
    def _has_all_columns(columns, required_columns):
        for c in required_columns:
            if c not in columns:
                return False
        return True

    def get_processing_ability(self, user, filename, file_extension):
        old_tag_columns = ["variant_string", "view_genome_build", "tag__id"]
        new_tag_columns = ["Variant", "Genome Build", "Tag"]

        columns = _csv_header_columns(filename)
        if self._has_all_columns(columns, old_tag_columns) or self._has_all_columns(columns, new_tag_columns):
            return 1000
        return 0

    def _get_vcf_filename(self, upload_pipeline) -> str:
        return get_import_processing_filename(upload_pipeline.pk, "variant_tag_variants.vcf")

    def get_pre_vcf_task(self, upload_pipeline):
        """ Need to write a VCF for variants used in tags """

        variant_tags_filename = upload_pipeline.file_upload.get_filename()
        vcf_filename = self._get_vcf_filename(upload_pipeline)
        upload_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                                name="Create VariantTags Variant VCF",
                                                sort_order=self.get_sort_order(),
                                                task_type=UploadStepTaskType.CELERY,
                                                pipeline_stage=VCFPipelineStage.PRE_DATA_INSERTION,
                                                script=full_class_name(VariantTagsCreateVCFTask),
                                                input_filename=variant_tags_filename,
                                                output_filename=vcf_filename)
        return VariantTagsCreateVCFTask.si(upload_step.pk, 0)

    def get_vcf_split_rows(self) -> int:
        # We want to insert ClinGenAlleles so
        return 10000

    def get_known_variants_parallel_vcf_processing_task_class(self):
        return ProcessVCFClinGenAlleleTask

    def get_post_data_insertion_classes(self):
        post_data_insertion_classes = super().get_post_data_insertion_classes()
        return post_data_insertion_classes + [VariantTagsInsertTask]


class GeneWikiCollectionImportTaskFactory(ImportTaskFactory):
    def get_uploaded_file_type(self):
        return UploadedFileTypes.WIKI_GENE

    def get_possible_extensions(self):
        return ['csv']

    def get_data_classes(self):
        return [UploadedWikiCollection]

    def get_processing_ability(self, user, filename, file_extension):
        columns = _csv_header_columns(filename)
        REQUIRED_COLUMNS = ["Gene Symbol", "Markdown", "User", "Created", "Modified"]
        for c in REQUIRED_COLUMNS:
            if c not in columns:
                return 0
        return 1000

    def create_import_task(self, upload_pipeline):
        return ImportGeneWikiCollection.si(upload_pipeline.pk)


class VariantWikiImportTaskFactory(VCFInsertVariantsOnlyImportFactory):
    """ Variant Wiki CSV may have variants we don't know about, so need to create a VCF and run them through
        VCFInsertVariantsOnly pipeline, then afterwards we can create wiki against known variants """

    def get_uploaded_file_type(self):
        return UploadedFileTypes.WIKI_VARIANT

    def get_possible_extensions(self):
        return ['csv']

    def get_data_classes(self):
        return [UploadedWikiCollection, UploadedVCF]

    def get_processing_ability(self, user, filename, file_extension):
        columns = _csv_header_columns(filename)
        REQUIRED_COLUMNS = ["Variant", "Genome Build", "Markdown", "User", "Created", "Modified"]
        for c in REQUIRED_COLUMNS:
            if c not in columns:
                return 0
        return 1000

    def _get_vcf_filename(self, upload_pipeline) -> str:
        return get_import_processing_filename(upload_pipeline.pk, "variant_tag_variants.vcf")

    def get_pre_vcf_task(self, upload_pipeline):
        """ Need to write a VCF for variants used in tags """

        variant_wiki_filename = upload_pipeline.file_upload.get_filename()
        vcf_filename = self._get_vcf_filename(upload_pipeline)
        upload_step = UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                                name="Create VariantWiki Variant VCF",
                                                sort_order=self.get_sort_order(),
                                                task_type=UploadStepTaskType.CELERY,
                                                pipeline_stage=VCFPipelineStage.PRE_DATA_INSERTION,
                                                script=full_class_name(VariantWikiCreateVCFTask),
                                                input_filename=variant_wiki_filename,
                                                output_filename=vcf_filename)
        return VariantWikiCreateVCFTask.si(upload_step.pk, 0)

    def get_post_data_insertion_classes(self):
        post_data_insertion_classes = super().get_post_data_insertion_classes()
        return post_data_insertion_classes + [VariantWikiInsertTask]
