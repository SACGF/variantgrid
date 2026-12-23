"""
The steps a Manual Variant Entry upload pipeline adds to the standard VCF import:
ManualVariantsCreateVCFTask turns the entries into the VCF that is imported, and ManualVariantsPostInsertTask
records which of them made no variant. An entry that fails keeps its reason in ManualVariantEntry.error_message.
"""
import logging
import os

from django.db.models.query_utils import Q

from annotation.models import ManualVariantEntryType
from annotation.models.models_manual_variant import ManualVariantEntry, ManualVariantEntryCollection
from genes.hgvs import HGVSMatcher
from snpdb.clingen_allele import (
    get_clingen_alleles_from_external_code,
    populate_clingen_alleles_for_variants,
)
from snpdb.enums import ClinGenAlleleExternalRecordType, ImportStatus
from snpdb.models import Variant, VariantCoordinate
from snpdb.vcf_utils import write_vcf_from_variant_coordinates
from upload.enums import VCFImportInfoSeverity
from upload.models import SimpleVCFImportInfo
from upload.models.models import UploadUserError
from upload.tasks.vcf.import_vcf_step_task import ImportVCFStepTask
from variantgrid.celery import app


def _get_hgvs_variant_coordinate(mve: ManualVariantEntry) -> VariantCoordinate:
    """ Sets mve.warning_message to whatever was changed about the HGVS to resolve it """
    hgvs_matcher = HGVSMatcher.instance(mve.genome_build)
    hgvs_string, warnings = hgvs_matcher.clean_hgvs(mve.entry_text)
    hgvs_matcher.raise_if_gene_without_transcript(hgvs_string)
    vc_details = hgvs_matcher.get_variant_coordinate_and_details(hgvs_string)
    if message := vc_details.get_transcript_version_change_message(hgvs_string):
        warnings.append(message)
    warnings.extend(vc_details.get_substitution_messages())
    mve.warning_message = "\n".join(warnings) or None
    return vc_details.variant_coordinate


def get_manual_variant_coordinates(mve: ManualVariantEntry) -> list[VariantCoordinate]:
    """ List as dbSNP can return multiple values """
    variant_coordinates = []
    if mve.entry_type == ManualVariantEntryType.DBSNP:
        for clingen_allele in get_clingen_alleles_from_external_code(ClinGenAlleleExternalRecordType.DBSNP_ID,
                                                                     mve.entry_text):
            variant_coordinates.append(clingen_allele.get_variant_coordinate(mve.genome_build))
        if not variant_coordinates:
            raise ValueError(f"No ClinGen Allele Registry record for '{mve.entry_text}'")
    elif mve.entry_type == ManualVariantEntryType.HGVS:
        variant_coordinates.append(_get_hgvs_variant_coordinate(mve))
    elif mve.entry_type == ManualVariantEntryType.VARIANT:
        vc = VariantCoordinate.from_string(mve.entry_text, mve.genome_build)
        if message := vc.unsupported_symbolic_alt_message:
            raise ValueError(message)
        variant_coordinates.append(vc)
    else:
        raise ValueError(f"Could not convert entry type of {mve.entry_type}")
    return variant_coordinates


class ManualVariantsCreateVCFTask(ImportVCFStepTask):
    """ Writes the VCF the rest of the pipeline imports, its ID column holding the ManualVariantEntry pk.
        An entry that can't be resolved is left out of it, and doesn't stop the others """

    def process_items(self, upload_step):
        mvec = upload_step.file_upload.uploadedmanualvariantentrycollection.collection
        mvec.import_status = ImportStatus.IMPORTING
        mvec.save()

        entries = list(mvec.manualvariantentry_set.exclude(entry_type=ManualVariantEntryType.UNKNOWN)
                       .select_related("manual_variant_entry_collection__genome_build").order_by("line_number"))
        variant_coordinates = []
        vcf_ids = []
        for mve in entries:
            mve.warning_message = None
            mve.error_message = None
            try:
                entry_coordinates = get_manual_variant_coordinates(mve)
            except Exception as e:
                logging.info("%s line %d: %s", mvec, mve.line_number, e)
                mve.error_message = f"Error parsing {mve.get_entry_type_display()}: {e}"
            else:
                variant_coordinates.extend(entry_coordinates)
                vcf_ids.extend([mve.pk] * len(entry_coordinates))
        ManualVariantEntry.objects.bulk_update(entries, ["warning_message", "error_message"],
                                               batch_size=1000)

        if not variant_coordinates:
            if len(entries) == 1:
                message = entries[0].error_message
            else:
                message = f"None of the {len(entries)} entries could be converted to a variant"
            raise UploadUserError(message, summary="No valid variants")

        os.makedirs(os.path.dirname(upload_step.output_filename), exist_ok=True)
        write_vcf_from_variant_coordinates(upload_step.output_filename, variant_coordinates, vcf_ids=vcf_ids)
        return len(entries)


class ManualVariantsPostInsertTask(ImportVCFStepTask):
    """ Variants have already been normalised and inserted via UploadPipeline

        CreatedManualVariant records are made by the processors in
        upload/vcf/bulk_manual_variant_entry_linking_vcf_processor.py
    """
    runs_without_vcf_records = True  # So the entries say they failed, and the collection finishes
    MAX_FAILURES_IN_MESSAGE = 10

    def _record_failed_entries(self, mvec: ManualVariantEntryCollection, upload_step):
        failed_entries = mvec.manualvariantentry_set.filter(createdmanualvariant__isnull=True)
        failed_entries.filter(error_message__isnull=True).update(
            error_message="The import didn't create a variant for this entry")

        num_failed = failed_entries.count()
        if not num_failed:
            return
        details = [f"Line {mve.line_number}: '{mve.entry_text}' ({mve.error_message})"
                   for mve in failed_entries.order_by("line_number")[:self.MAX_FAILURES_IN_MESSAGE]]
        if num_not_shown := num_failed - len(details):
            details.append(f"and {num_not_shown} more")
        message = f"Failed to match {num_failed} manual variant entries to variants. {'; '.join(details)}"
        logging.warning("%s: %s", mvec, message)
        SimpleVCFImportInfo.objects.create(severity=VCFImportInfoSeverity.WARNING, upload_step=upload_step,
                                           message_string=message)

    def process_items(self, upload_step):
        mvec = upload_step.file_upload.uploadedmanualvariantentrycollection.collection
        logging.info("ManualVariantsPostInsertTask: mvec_id = %s", mvec)
        self._record_failed_entries(mvec, upload_step)

        mvec.import_status = ImportStatus.SUCCESS
        mvec.save()

        # Ensure ClinGen alleles are set (typically only a small number here,
        # plus people may have created via searching for CAid)
        q = Q(createdmanualvariant__manual_variant_entry__manual_variant_entry_collection=mvec)
        variants_qs = Variant.objects.filter(q)
        populate_clingen_alleles_for_variants(mvec.genome_build, variants_qs)

        return 0  # don't know how many we were supposed to process


ManualVariantsCreateVCFTask = app.register_task(ManualVariantsCreateVCFTask())
ManualVariantsPostInsertTask = app.register_task(ManualVariantsPostInsertTask())
