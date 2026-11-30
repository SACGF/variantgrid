import os
import tempfile
from contextlib import redirect_stdout
from unittest.mock import patch

import cyvcf2
from django.conf import settings
from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase, override_settings

from annotation.fake_data import get_fake_annotation_version
from library.genomics.vcf_enums import UNDECLARED_FILTERS_INFO, VCFSymbolicAllele
from library.utils import sha256sum_str
from patients.enums import Zygosity
from snpdb.enums import ImportSource
from snpdb.models import CohortGenotype, GenomeBuild, Sequence, VCFFilter
from snpdb.models.models_vcf import SamplePloidy
from upload.enums import ModifiedImportedVariantOperation, UploadedFileTypes
from upload.models import (
    FileUpload,
    ModifiedImportedVariants,
    SimpleVCFImportInfo,
    UploadedVCF,
    UploadPipeline,
    UploadStep,
)
from upload.tasks.vcf.unknown_variants_task import (
    InsertUnknownVariantsTask,
    SeparateUnknownVariantsTask,
)
from upload.tests.test_vcf_clean_and_filter import (
    _fake_annotation_settings_grch38,
    _write_placeholder_fasta_grch38,
)
from upload.vcf.bulk_genotype_vcf_processor import BulkGenotypeVCFProcessor
from upload.vcf.bulk_no_genotype_vcf_processor import BulkNoGenotypeVCFProcessor
from upload.vcf.sql_copy_files import COHORT_GENOTYPE_HEADER
from upload.vcf.vcf_import import create_cohort_genotype_collection_from_vcf, create_vcf_from_vcf
from upload.vcf.vcf_preprocess import clear_unused_format_fields


def _run_step_in_process(upload_step, task_clazz):
    """ UploadStep.launch_task without celery - the unknown variant insert without its cache lock """
    if task_clazz is InsertUnknownVariantsTask:
        InsertUnknownVariantsTask.process_items_in_lock(upload_step)
    else:
        task_clazz.process_items(upload_step)


class TestVCFProcessors(TestCase):
    TEST_DATA_DIR = os.path.join(settings.BASE_DIR, "upload", "test_data", "vcf")
    TSO500_RNA_DIR = os.path.join(settings.BASE_DIR, "upload", "test_data", "tso500",
                                  "ExampleSample_2600000001", "ExampleSample_RNA_2600000001B")
    TSO500_DNA_DIR = os.path.join(settings.BASE_DIR, "upload", "test_data", "tso500",
                                  "ExampleSample_2600000001", "ExampleSample_DNA_2600000001C")

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()

        for base in "GATC":
            Sequence.objects.get_or_create(seq=base, seq_sha256_hash=sha256sum_str(base))

    @classmethod
    def _create_fake_upload_step(cls, vcf_filename, metadata=None) -> UploadStep:
        user = User.objects.get_or_create(username='testuser')[0]
        file_upload = FileUpload.objects.create(path=vcf_filename,
                                                import_source=ImportSource.COMMAND_LINE,
                                                user=user,
                                                file_type=UploadedFileTypes.VCF,
                                                metadata=metadata or {})

        upload_pipeline = UploadPipeline.objects.create(file_upload=file_upload)
        return UploadStep.objects.create(upload_pipeline=upload_pipeline,
                                         input_filename=vcf_filename,
                                         sort_order=0)

    @classmethod
    def _create_fake_upload_step_and_vcf(cls, vcf_filename, vcf_reader) -> tuple[UploadStep, UploadedVCF]:
        upload_step = cls._create_fake_upload_step(vcf_filename)
        vcf = create_vcf_from_vcf(upload_step, vcf_reader)
        get_fake_annotation_version(vcf.genome_build)
        create_cohort_genotype_collection_from_vcf(vcf, vcf_reader)
        uploaded_vcf = UploadedVCF.objects.get(upload_pipeline=upload_step.upload_pipeline)
        return upload_step, uploaded_vcf

    def _test_genotype_processor(self, vcf_filename, processor_klass):
        """ I keep forgetting to adjust the columns to match the CSV """
        fast_vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, fast_vcf_reader)
        cohort_genotype_collection = uploaded_vcf.vcf.cohort.cohort_genotype_collection
        processor = processor_klass(upload_step, cohort_genotype_collection, uploaded_vcf, None)

        for v in fast_vcf_reader:
            processor.process_entry(v)
            break

        cg = None
        for field_name in ["locus_cohort_genotypes", "cohort_genotypes"]:
            if f := getattr(processor, field_name, None):
                cg = f[0]
                break
        if cg is None:
            raise ValueError("Couldn't find array to retrieve cohort genotype")
        len_genotype_cols = len(cg)
        len_columns = len(COHORT_GENOTYPE_HEADER) - BulkGenotypeVCFProcessor.COHORT_GT_NUM_ADDED_FIELDS
        message = f"{processor_klass} CohortGenotypeData ({len_genotype_cols} cols) !=  CSV columns ({len_columns})"
        self.assertEqual(len_genotype_cols, len_columns, message)

    def test_no_genotype_processor(self):
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "no_genotype.GRCh37.vcf")
        self._test_genotype_processor(vcf_filename, BulkNoGenotypeVCFProcessor)

    def test_no_genotype_processor_finish(self):
        """ The pipeline always passes ModifiedImportedVariants, and finishing the last locus
            must cope with a processor that never had allele depths #1865 """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "no_genotype.GRCh37.vcf")
        vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, vcf_reader)
        cohort_genotype_collection = uploaded_vcf.vcf.cohort.cohort_genotype_collection
        modified_imported_variants = ModifiedImportedVariants.objects.create(upload_step=upload_step)
        processor = BulkNoGenotypeVCFProcessor(upload_step, cohort_genotype_collection, uploaded_vcf,
                                               modified_imported_variants)
        for v in vcf_reader:
            processor.process_entry(v)
        processor.finished_locus()
        self.assertEqual(processor.modified_imported_variants, [])

    def test_genotype_processor(self):
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "sample1_hg19.vcf")
        self._test_genotype_processor(vcf_filename, BulkGenotypeVCFProcessor)

    @override_settings(ANNOTATION=_fake_annotation_settings_grch38())
    def test_dragen_ploidy_imports_into_an_empty_database(self):
        """ #2908 - the trisomy's <DUP> over all of chr21 is the <DUP:CHROM> Variant.
            #2915 - each euploid chromosome's reference span is <CNV:CHROM>, HOM_REF as it has no GT.
            #2922 - the step creating unknown variants reads each record as the genotype step does """
        genome_build = GenomeBuild.grch38()
        _write_placeholder_fasta_grch38(genome_build)
        source_filename = os.path.join(self.TEST_DATA_DIR, "dragen_ploidy", "trisomy21.ploidy.vcf")
        vcf_filename = os.path.join(self.enterContext(tempfile.TemporaryDirectory()), "trisomy21.cleaned.vcf")
        with open(vcf_filename, "w", encoding="utf-8") as f, redirect_stdout(f):
            call_command("vcf_clean_and_filter", vcf=source_filename, genome_build=genome_build.name)

        vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, vcf_reader)
        with patch("upload.tasks.vcf.unknown_variants_task.USE_THREADS", False), \
                patch.object(UploadStep, "launch_task", _run_step_in_process):
            SeparateUnknownVariantsTask.process_items(upload_step)
            cohort_genotype_collection = uploaded_vcf.vcf.cohort.cohort_genotype_collection
            processor = BulkGenotypeVCFProcessor(upload_step, cohort_genotype_collection, uploaded_vcf, None)
            for record in vcf_reader:
                processor.process_entry(record)
            processor.finish()

        calls = {}
        cohort_genotypes = CohortGenotype.objects.filter(collection=cohort_genotype_collection)
        for cg in cohort_genotypes.select_related("variant__locus__contig", "variant__alt"):
            variant = cg.variant
            calls[variant.locus.contig.name] = (variant.locus.position, variant.alt.seq, variant.svlen, cg.samples_zygosity)
        contig_lengths = dict(genome_build.standard_contigs.values_list("name", "length"))
        self.assertEqual((1, VCFSymbolicAllele.DUP_CHROM, contig_lengths["21"] - 1, Zygosity.UNKNOWN_ZYGOSITY),
                         calls.pop("21"))
        self.assertEqual(23, len(calls))
        for chrom, call in calls.items():
            self.assertEqual((1, VCFSymbolicAllele.CNV_CHROM, contig_lengths[chrom] - 1, Zygosity.HOM_REF), call)
        self.assertEqual("NDC", uploaded_vcf.vcf.copy_number_field)
        self.assertEqual([], processor.whole_chromosome_near_misses)

    def test_dragen_ploidy_header_is_the_samples_karyotype(self):
        """ #2911 - the header's estimated sex karyotype is kept on the sample """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "dragen_ploidy", "trisomy21.ploidy.vcf")
        upload_step = self._create_fake_upload_step(vcf_filename)
        vcf = create_vcf_from_vcf(upload_step, cyvcf2.VCF(vcf_filename))
        ploidy = SamplePloidy.objects.get(sample__vcf=vcf)
        self.assertEqual(("XY", "XY", 35.1771), (ploidy.sex_karyotype, ploidy.reference_sex_karyotype,
                                                 ploidy.autosome_depth_of_coverage))

    def test_whole_chromosome_near_miss_is_reported(self):
        """ #2908 - a <DUP> over 92% of chr2 is stored as written, and the uploader and Rollbar are told """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "whole_chromosome_near_miss.vcf")
        vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, vcf_reader)
        processor = BulkGenotypeVCFProcessor(upload_step, uploaded_vcf.vcf.cohort.cohort_genotype_collection,
                                             uploaded_vcf, None)
        for v in vcf_reader:
            processor.process_entry(v)
        with patch("upload.vcf.abstract_bulk_vcf_processor.report_message") as report_message:
            processor._report_whole_chromosome_near_misses()

        info = SimpleVCFImportInfo.objects.get(type=SimpleVCFImportInfo.WHOLE_CHROMOSOME_NEAR_MISS)
        self.assertTrue(info.message.startswith("2:1000-223001000 <DUP> covers most of chr2"))
        self.assertEqual(["2:1000-223001000 <DUP>"], report_message.call_args.kwargs["extra_data"]["variants"])

    def test_genotype_processor_several_batches(self):
        """ Each batch must start with empty per-variant lists, or the 2nd fails the length check """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "t2t_brca2.vcf")
        vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, vcf_reader)
        cohort_genotype_collection = uploaded_vcf.vcf.cohort.cohort_genotype_collection
        processor = BulkGenotypeVCFProcessor(upload_step, cohort_genotype_collection, uploaded_vcf, None,
                                             batch_size=2)
        variant_ids = iter(range(1, 1_000_000))
        with patch.object(processor.variant_pk_lookup, "get_variant_ids",
                          side_effect=lambda hashes: [next(variant_ids) for _ in hashes]), \
                patch.object(processor, "set_max_variant"), \
                patch.object(processor, "create_cohort_genotype_job") as create_cohort_genotype_job:
            for v in vcf_reader:
                processor.process_entry(v)
        self.assertGreater(create_cohort_genotype_job.call_count, 1)

    def test_duplicate_in_batch_with_different_genotype(self):
        """ Three records normalised to one variant: the identical repeat is RMDUP, the one with another call is
            CONFLICTING_DUPLICATE with the differing columns recorded, and the upload is warned """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "t2t_brca2.vcf")
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, cyvcf2.VCF(vcf_filename))
        processor = BulkGenotypeVCFProcessor(upload_step, uploaded_vcf.vcf.cohort.cohort_genotype_collection,
                                             uploaded_vcf, None)
        array = "{20,30}"
        het_ref = ["1", "1", "0", "0", "ER", array, array, array, array, array, "", "{}", "{}"]
        ref_het = ["1", "1", "0", "0", "RE", array, array, array, array, array, "", "{}", "{}"]
        processor.cohort_genotypes = [het_ref, list(het_ref), ref_het]
        processor.variant_filters = [None] * 3
        processor.variant_gnomad_af = [None] * 3
        with patch.object(processor, "create_cohort_genotype_job"):
            processor.process_cohort_genotypes(["a", "b", "c"], [1, 1, 1])

        self.assertEqual(["b", "c"], processor.modified_imported_variant_hashes)
        (rmdup_op, *_, rmdup_detail), (conflict_op, *_, conflict_detail) = processor.modified_imported_variants
        self.assertEqual((ModifiedImportedVariantOperation.RMDUP, None), (rmdup_op, rmdup_detail))
        self.assertEqual(ModifiedImportedVariantOperation.CONFLICTING_DUPLICATE, conflict_op)
        self.assertEqual("samples_zygosity: kept ER, removed RE", conflict_detail)
        info = SimpleVCFImportInfo.objects.get(type=SimpleVCFImportInfo.CONFLICTING_GENOTYPES)
        self.assertEqual(1, info.count)

    def _create_vcf_with_metadata(self, vcf_filename, metadata):
        upload_step = self._create_fake_upload_step(vcf_filename, metadata)
        return create_vcf_from_vcf(upload_step, cyvcf2.VCF(vcf_filename))

    def _clear_unused_format_fields(self, vcf_filename, record_format_fields: list[str]):
        upload_step = self._create_fake_upload_step(vcf_filename)
        vcf = create_vcf_from_vcf(upload_step, cyvcf2.VCF(vcf_filename))
        with tempfile.NamedTemporaryFile("w", suffix=".txt") as f:
            f.write("".join(f"{field}\n" for field in record_format_fields))
            f.flush()
            clear_unused_format_fields(upload_step, f.name, upload_step)
        vcf.refresh_from_db()
        return vcf, SimpleVCFImportInfo.objects.filter(upload_step=upload_step)

    def test_header_format_fields_no_record_uses_are_unbound(self):
        """ TSO500 cnv.vcf declares GT, AD, DP and GQ in the shared DRAGEN header, but every record is only FC """
        vcf, import_infos = self._clear_unused_format_fields(
            os.path.join(self.TEST_DATA_DIR, "symbolic_alt", "TSO500_cnv.vcf"), ["FC"])
        self.assertFalse(vcf.has_genotype)
        self.assertFalse(vcf.has_depth)
        self.assertIsNone(vcf.genotype_quality_field)
        self.assertEqual(vcf.copy_number_field, "FC")
        self.assertEqual([i.message_string for i in import_infos],
                         ["Not using FORMAT AD, DP, GQ, GT: declared in the VCF header, but no record has them"])

    def test_format_fields_records_use_are_kept(self):
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "sample1_hg19.vcf")
        vcf, import_infos = self._clear_unused_format_fields(vcf_filename, ["GT", "AD", "DP", "GQ", "PL"])
        self.assertTrue(vcf.has_genotype)
        self.assertTrue(vcf.has_depth)
        self.assertFalse(import_infos.exists())

    def test_declared_genome_build_reaches_the_vcf(self):
        """ _DragenExonCNV.vcf has no contigs and an unresolvable '##reference', so without a declared
            build create_vcf_from_vcf leaves it null and the pipeline stops at REQUIRES_USER_INPUT """
        vcf_filename = os.path.join(self.TSO500_DNA_DIR,
                                    "ExampleSample_DNA_2600000001C_DragenExonCNV.vcf")
        vcf = self._create_vcf_with_metadata(vcf_filename, {"genome_build": "GRCh37"})
        self.assertEqual("GRCh37", vcf.genome_build.name)

    def test_declared_source_reaches_the_vcf(self):
        """ cnv.vcf declares no '##source' at all, so nothing keyed on the caller can reach it """
        vcf_filename = os.path.join(self.TSO500_DNA_DIR, "ExampleSample_DNA_2600000001C.cnv.vcf")
        self.assertEqual("", self._create_vcf_with_metadata(vcf_filename, {}).source)
        vcf = self._create_vcf_with_metadata(vcf_filename, {"source": "DRAGEN TSO500 CNV"})
        self.assertEqual("DRAGEN TSO500 CNV", vcf.source)

    def test_declared_source_wins_over_header(self):
        vcf_filename = os.path.join(self.TSO500_RNA_DIR, "ExampleSample_RNA_2600000001B_SpliceVariants.vcf")
        vcf = self._create_vcf_with_metadata(vcf_filename, {"source": "SpliceGirl"})
        self.assertEqual("SpliceGirl", vcf.source)
        self.assertIn("SpliceGirl 1.0.0.614", vcf.header, "Header text is kept either way")

    @override_settings(VARIANT_SYMBOLIC_ALT_SIZE=1)
    def _process_splice_vcf(self):
        """ Runs every record through the processor, returning its (chrom, pos) list alongside it.

            VARIANT_SYMBOLIC_ALT_SIZE keeps the <DEL>s symbolic - a real deployment expands the shorter
            ones against the reference fasta, which is a different question from the VAF being tested """
        for symbolic_alt in [VCFSymbolicAllele.DEL]:
            Sequence.objects.get_or_create(seq=symbolic_alt, seq_sha256_hash=sha256sum_str(symbolic_alt))

        vcf_filename = os.path.join(self.TSO500_RNA_DIR, "ExampleSample_RNA_2600000001B_SpliceVariants.vcf")
        fast_vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, fast_vcf_reader)
        cohort_genotype_collection = uploaded_vcf.vcf.cohort.cohort_genotype_collection
        preprocess_vcf_import_info = ModifiedImportedVariants.objects.create(upload_step=upload_step)
        processor = BulkGenotypeVCFProcessor(upload_step, cohort_genotype_collection, uploaded_vcf,
                                             preprocess_vcf_import_info)

        positions = []
        for v in fast_vcf_reader:
            processor.process_entry(v)
            positions.append((v.CHROM, v.POS))
        processor.finished_locus()
        return positions, processor

    @staticmethod
    def _vaf(cohort_genotype, index) -> float:
        return float(cohort_genotype[index].strip("{}"))

    def test_shared_locus_is_recorded(self):
        """ SpliceGirl's chr2:47637511 appears twice with different END. Read as a plain VCF,
            process_entry keys the locus on (CHROM, POS, ref), so both join one locus and their depths
            sum - each record's VAF comes out 1/182 rather than 1/91. Recorded so it stays
            reconstructable. (A SpliceGirl upload is claimed by upload.tasks.import_splicegirl_vcf_task,
            where they are two junctions) """

        positions, processor = self._process_splice_vcf()
        vaf_index = processor.cohort_gt_vaf_index
        shared = [cg for position, cg in zip(positions, processor.cohort_genotypes)
                  if position == ("chr2", 47637511)]
        self.assertEqual(2, len(shared))
        for cohort_genotype in shared:
            self.assertAlmostEqual(1 / 182, self._vaf(cohort_genotype, vaf_index), places=4)

        shared_locus_mivs = [miv for miv in processor.modified_imported_variants
                             if miv[0] == ModifiedImportedVariantOperation.SHARED_LOCUS]
        self.assertEqual(2, len(shared_locus_mivs), "One per record sharing the locus")
        for miv in shared_locus_mivs:
            detail = miv[-1]
            self.assertIn("summed across 2 VCF records", detail)
            self.assertIn("[182]", detail, "Denominator recorded")
            self.assertIn("ref=[90], alt=[1]", detail, "This record's own depths recorded")

    def test_no_shared_locus_records_for_ordinary_vcf(self):
        """ Decomposed multi-allelics are what the summing is *for* and already get a NORMALIZATION
            row, so an ordinary one-record-per-locus VCF records nothing """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "sample1_hg19.vcf")
        fast_vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, fast_vcf_reader)
        processor = BulkGenotypeVCFProcessor(upload_step, uploaded_vcf.vcf.cohort.cohort_genotype_collection,
                                             uploaded_vcf,
                                             ModifiedImportedVariants.objects.create(upload_step=upload_step))
        for v in fast_vcf_reader:
            processor.process_entry(v)
        processor.finished_locus()

        operations = {miv[0] for miv in processor.modified_imported_variants}
        self.assertNotIn(ModifiedImportedVariantOperation.SHARED_LOCUS, operations)

    def test_undeclared_filters_restored_from_info(self):
        """ vcf_clean_and_filter moved them to INFO so bcftools norm wouldn't die on them - the
            processor puts them back and creates the VCFFilter rows """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "sample1_hg19.vcf")
        fast_vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, fast_vcf_reader)
        processor = BulkGenotypeVCFProcessor(upload_step, uploaded_vcf.vcf.cohort.cohort_genotype_collection,
                                             uploaded_vcf, None)

        class _FakeVariant:
            def __init__(self, vcf_filter, info):
                self.FILTER = vcf_filter
                self.INFO = info

        restore = processor._restore_undeclared_filters
        self.assertEqual("LowQ;LowUniqueAlignments",
                         restore(_FakeVariant("LowQ", {UNDECLARED_FILTERS_INFO: "LowUniqueAlignments"})))
        self.assertEqual("LowUniqueAlignments;base_quality",
                         restore(_FakeVariant(None,
                                              {UNDECLARED_FILTERS_INFO: "LowUniqueAlignments|base_quality"})))
        self.assertEqual("LowQ", restore(_FakeVariant("LowQ", {})))
        self.assertIsNone(restore(_FakeVariant(None, {})), "cyvcf2 gives PASS as None - stays None")

        # Each restored value gets a filter code, via the same path an undeclared filter already took
        filters = processor.convert_filters(
            restore(_FakeVariant("LowQ", {UNDECLARED_FILTERS_INFO: "LowUniqueAlignments"})))
        self.assertEqual(2, len(filters))
        self.assertTrue(uploaded_vcf.vcf.vcffilter_set.filter(filter_id="LowUniqueAlignments").exists())

    def test_undeclared_filters_info_kept_out_of_cohort_genotype_info(self):
        """ It's our own pipe-stage plumbing, not the caller's data """
        variant = next(iter(cyvcf2.VCF(os.path.join(self.TEST_DATA_DIR, "sample1_hg19.vcf"))))
        info_json = BulkGenotypeVCFProcessor._get_info_json(variant)
        self.assertNotIn(UNDECLARED_FILTERS_INFO, info_json)

    def test_genotype_processor_undeclared_filter(self):
        """ A FILTER value the header doesn't declare gets its own VCFFilter record, and the record
            is stored against that code """
        vcf_filename = os.path.join(self.TEST_DATA_DIR, "undeclared_filter.vcf")
        vcf_reader = cyvcf2.VCF(vcf_filename)
        upload_step, uploaded_vcf = self._create_fake_upload_step_and_vcf(vcf_filename, vcf_reader)
        processor = BulkGenotypeVCFProcessor(upload_step, uploaded_vcf.vcf.cohort.cohort_genotype_collection,
                                             uploaded_vcf, None)
        processor.process_entry(next(iter(vcf_reader)))

        vcf_filter = VCFFilter.objects.get(vcf=uploaded_vcf.vcf, filter_id="UNDECLARED_FILTER")
        self.assertEqual(processor.locus_filters, [vcf_filter.filter_code])

