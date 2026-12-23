import os
from typing import Optional

from django.conf import settings
from django.core.exceptions import PermissionDenied

from annotation.models import ManualVariantEntryType
from annotation.models.models_manual_variant import ManualVariantEntry, ManualVariantEntryCollection
from annotation.tasks.process_manual_variants_task import ManualVariantsPostInsertTask
from library.django_utils.django_file_utils import get_import_processing_dir
from library.utils import full_class_name
from snpdb.enums import ImportSource
from snpdb.models.models_genome import GenomeBuild
from upload.enums import (
    UploadedFileTypes,
    UploadStepOrigin,
    UploadStepTaskType,
    VCFPipelineStage,
)
from upload.models import (
    FileUpload,
    UploadedManualVariantEntryCollection,
    UploadPipeline,
    UploadStep,
)
from upload.upload_metadata import GENOME_BUILD
from upload.upload_processing import process_upload_pipeline


class CreateManualVariantForbidden(PermissionDenied):
    pass


def can_create_variants(user) -> bool:
    can_create = settings.UPLOAD_ENABLED and settings.VARIANT_MANUAL_CREATE
    can_create &= user.is_superuser or settings.VARIANT_MANUAL_CREATE_BY_NON_ADMIN
    return can_create


def check_can_create_variants(user):
    if not can_create_variants(user):
        raise CreateManualVariantForbidden()


def _create_entries(mvec: ManualVariantEntryCollection, entry_lines: list[tuple[int, str, ManualVariantEntryType]]):
    entries = []
    for line_number, line, entry_type in entry_lines:
        error_message = None
        if entry_type == ManualVariantEntryType.UNKNOWN:
            error_message = ManualVariantEntry.get_ambiguous_message(line) or f"Couldn't determine type of '{line}'"
        entries.append(ManualVariantEntry(manual_variant_entry_collection=mvec, line_number=line_number,
                                          entry_text=line, entry_type=entry_type, error_message=error_message))
    ManualVariantEntry.objects.bulk_create(entries, batch_size=settings.SQL_BATCH_INSERT_SIZE)


def create_manual_variants(user, genome_build: GenomeBuild, variants_text: str,
                           sample_name: Optional[str] = None) -> ManualVariantEntryCollection:
    """ Records an entry per line, then launches the upload pipeline that resolves them to coordinates
        (ManualVariantsCreateVCFTask) and imports those as a VCF, so they are normalised and inserted as any other.

        sample_name imports the entries as a VCF with one sample of that name, so they can be analysed """
    check_can_create_variants(user)
    entry_lines = ManualVariantEntry.get_entry_lines(variants_text)
    if all(entry_type == ManualVariantEntryType.UNKNOWN for _, _, entry_type in entry_lines):
        raise ValueError("No valid variants to create!")

    mvec = ManualVariantEntryCollection.objects.create(user=user, genome_build=genome_build)
    _create_entries(mvec, entry_lines)

    working_dir = get_import_processing_dir(mvec.pk, "manual_variants")
    vcf_filename = os.path.join(working_dir, "manual_variant_entry.vcf")
    if sample_name:
        # The VCF header has no contigs to detect the build from
        file_upload_kwargs = {"name": sample_name,
                              "file_type": UploadedFileTypes.MANUAL_VARIANT_ENTRY_SAMPLE,
                              "metadata": {GENOME_BUILD: genome_build.pk}}
    else:
        file_upload_kwargs = {"name": "Manual Variant Entry",
                              "file_type": UploadedFileTypes.MANUAL_VARIANT_ENTRY}
    file_upload = FileUpload.objects.create(path=vcf_filename,
                                            import_source=ImportSource.WEB,
                                            user=user,
                                            **file_upload_kwargs)

    UploadedManualVariantEntryCollection.objects.create(file_upload=file_upload,
                                                        collection=mvec)
    upload_pipeline = UploadPipeline.objects.create(file_upload=file_upload)
    add_manual_variant_upload_steps(upload_pipeline)
    process_upload_pipeline(upload_pipeline)
    return mvec


def add_manual_variant_upload_steps(upload_pipeline):

    mv_post_insert_clazz = ManualVariantsPostInsertTask
    class_name = full_class_name(mv_post_insert_clazz)
    UploadStep.objects.create(upload_pipeline=upload_pipeline,
                              name="ManualVariantsPostInsertTask",
                              origin=UploadStepOrigin.USER_ADDITION,
                              sort_order=10,
                              task_type=UploadStepTaskType.CELERY,
                              pipeline_stage_dependency=VCFPipelineStage.DATA_INSERTION,
                              script=class_name)
