""" Manual Variant Entry: each entry is resolved and imported on its own, so one that fails keeps its reason and
    the others carry on. "Create as sample" (#2719): the entries become a VCF with one sample, linked to the
    collection and kept out of the global zygosity counts. The default path stays variants only """
import os
import tempfile
from typing import Optional
from unittest.mock import patch

import cyvcf2
from django.contrib.auth.models import User
from django.core.files.uploadedfile import SimpleUploadedFile
from django.test import TestCase, override_settings
from django.urls import reverse
from django.utils.timezone import now

from annotation.enums import ManualVariantEntryType
from annotation.fake_data import get_fake_annotation_version
from annotation.manual_variant_entry import create_manual_variants
from annotation.models.models_manual_variant import (
    CreatedManualVariant,
    ManualVariantEntry,
    ManualVariantEntryCollection,
)
from annotation.tasks.process_manual_variants_task import (
    ManualVariantsCreateVCFTask,
    ManualVariantsPostInsertTask,
)
from library.utils import full_class_name
from snpdb.enums import ImportSource, ImportStatus
from snpdb.forms import ManualVariantEntryForm
from snpdb.models.models_genome import GenomeBuild
from snpdb.models.models_variant import VariantCoordinate
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant
from snpdb.vcf_utils import write_vcf_from_variant_coordinates
from upload.enums import UploadedFileTypes
from upload.models import (
    FileUpload,
    UploadedManualVariantEntryCollection,
    UploadPipeline,
    UploadStep,
)
from upload.tasks.vcf.genotype_vcf_tasks import ImportCreateVCFModelForManualVariantEntryTask
from upload.tasks.vcf.import_vcf_tasks import ScheduleMultiFileOutputTasksTask
from upload.upload_processing import get_upload_processing_task
from upload.vcf.bulk_manual_variant_entry_linking_vcf_processor import (
    BulkManualVariantEntryLinkingVCFProcessor,
)

VARIANTS_TEXT = "1:169519049 T>C\n13:32914438 T>TA"


@override_settings(UPLOAD_ENABLED=True, VARIANT_MANUAL_CREATE=True, VARIANT_MANUAL_CREATE_BY_NON_ADMIN=True)
class ManualVariantEntryTestCase(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.create_user(username="manual_variant_entry_sample_user")
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")

    def setUp(self):
        import_processing_dir = tempfile.TemporaryDirectory()
        self.addCleanup(import_processing_dir.cleanup)
        settings_override = override_settings(IMPORT_PROCESSING_DIR=import_processing_dir.name)
        settings_override.enable()
        self.addCleanup(settings_override.disable)

    def _create_manual_variants(self, variants_text=VARIANTS_TEXT, sample_name=None) -> ManualVariantEntryCollection:
        with patch("annotation.manual_variant_entry.process_upload_pipeline"):
            return create_manual_variants(self.user, self.grch37, variants_text, sample_name=sample_name)

    @staticmethod
    def _run_create_vcf_step(mvec: ManualVariantEntryCollection) -> str:
        """ Returns the VCF's filename """
        file_upload = mvec.uploadedmanualvariantentrycollection.file_upload
        upload_pipeline = file_upload.uploadpipeline
        get_upload_processing_task(file_upload.file_type, upload_pipeline)  # Creates the factory's steps
        upload_pipeline.start()
        step = upload_pipeline.uploadstep_set.get(script=full_class_name(ManualVariantsCreateVCFTask))
        ManualVariantsCreateVCFTask.run(step.pk)
        mvec.refresh_from_db()
        return file_upload.get_filename()


class ManualVariantEntryErrorsTest(ManualVariantEntryTestCase):
    VALID = "1:169519049 T>C"
    ONE_POSITION_INSERTION = "NM_000492.3(CFTR):c.1438insA"

    def test_bad_entries_dont_stop_the_others(self):
        mvec = self._create_manual_variants(f"{self.ONE_POSITION_INSERTION}\n\nnot a variant\n{self.VALID}")
        vcf_filename = self._run_create_vcf_step(mvec)

        entries = {mve.line_number: mve for mve in mvec.manualvariantentry_set.all()}
        self.assertEqual({1, 3, 4}, set(entries))  # numbered as the user's lines, blank ones included
        self.assertTrue(entries[1].error_message)
        self.assertTrue(entries[3].error_message)
        self.assertIsNone(entries[4].error_message)
        self.assertEqual([str(entries[4].pk)], [v.ID for v in cyvcf2.VCF(vcf_filename)])

    def test_hgvs_needing_cleaning_is_recognised(self):
        for line in ["NM_000492.3 c.1438G>T", "NM000492.3:c.1438G>T", "NM_000492.3;c.1438G>T",
                     "CFTR(NM_000492.3):c.1438G>T", "NM_000492.3(CFTR)c.1438G>T", '"NM_000492.3:c.1438G>T"',
                     "hg19 NM_000492.3:c.1438G>T"]:
            with self.subTest(line):
                self.assertEqual(ManualVariantEntryType.HGVS, ManualVariantEntry.get_entry_type(line))

        for line in ["not a variant", "1 169519049 T C", "chr1\t169519049\tT\tC", "BRCA1", "rs"]:
            with self.subTest(line):
                self.assertEqual(ManualVariantEntryType.UNKNOWN, ManualVariantEntry.get_entry_type(line))

    def test_gene_without_transcript_is_ambiguous(self):
        for line in ["CFTR:c.1438G>T", "CFTR c.1438G>T", "HLA-A:c.10del"]:
            with self.subTest(line):
                self.assertEqual(ManualVariantEntryType.UNKNOWN, ManualVariantEntry.get_entry_type(line))
                self.assertIn("transcript", ManualVariantEntry.get_ambiguous_message(line))

        for line in ["not a variant", "BRCA1", "LRG_663t1:c.1438G>T", "NR_026818.1:n.10G>T", "chr7:g.117199563G>T"]:
            with self.subTest(line):
                self.assertIsNone(ManualVariantEntry.get_ambiguous_message(line))

        mvec = self._create_manual_variants(f"CFTR:c.1438G>T\n{self.VALID}")
        self.assertIn("transcript", mvec.manualvariantentry_set.get(line_number=1).error_message)

    def test_nothing_valid_fails_the_collection(self):
        """ Otherwise the page watching it polls forever """
        mvec = self._create_manual_variants(self.ONE_POSITION_INSERTION)
        self._run_create_vcf_step(mvec)
        self.assertEqual(ImportStatus.ERROR, mvec.import_status)

        self.client.force_login(self.user)
        url = reverse("api_manual_variant_entry_collection", kwargs={"pk": mvec.pk})
        self.assertEqual(mvec.first_entry.error_message, self.client.get(url).json()["first_entry_error"])

    @override_settings(CELERY_TASK_ALWAYS_EAGER=True)
    def test_no_records_left_to_insert(self):
        """ An entry that resolved but was dropped later in the import, eg a position off the end of the contig """
        mvec = self._create_manual_variants(self.VALID)
        self._run_create_vcf_step(mvec)
        upload_pipeline = mvec.uploadedmanualvariantentrycollection.file_upload.uploadpipeline
        steps = upload_pipeline.uploadstep_set
        schedule_step = steps.get(script=full_class_name(ScheduleMultiFileOutputTasksTask))
        steps.exclude(pk=schedule_step.pk).filter(pipeline_stage_dependency__isnull=True).update(end_date=now())
        ScheduleMultiFileOutputTasksTask.run(schedule_step.pk)

        mvec.refresh_from_db()
        self.assertEqual(ImportStatus.SUCCESS, mvec.import_status)
        self.assertTrue(mvec.manualvariantentry_set.get().error_message)

    def test_entries_grid(self):
        mvec = self._create_manual_variants(f"{self.VALID}\n<b>not a variant</b>")
        url = reverse("manual_variant_entries_datatable", kwargs={"mvec_id": mvec.pk})
        self.client.force_login(self.user)
        rows = self.client.get(url).json()["data"]
        self.assertEqual([2, 1], [row["line_number"] for row in rows])  # Failures first
        self.assertNotIn("<b>", rows[0]["messages"])

        self.client.force_login(User.objects.create_user(username="manual_variant_entry_other_user"))
        self.assertEqual(403, self.client.get(url).status_code)


class ManualVariantEntryFormTest(ManualVariantEntryTestCase):

    def _form(self, variants_text="", file_content: Optional[bytes] = None) -> ManualVariantEntryForm:
        files = {}
        if file_content is not None:
            files["variants_file"] = SimpleUploadedFile("variants.txt", file_content)
        return ManualVariantEntryForm({"variants_text": variants_text, "genome_build": self.grch37.pk}, files,
                                      user=self.user)

    def test_needs_something_to_import(self):
        self.assertFalse(self._form().is_valid())
        self.assertFalse(self._form("not a variant").is_valid())
        self.assertTrue(self._form(f"not a variant\n\n{VARIANTS_TEXT}").is_valid())

    def test_file(self):
        windows_file = b"\xef\xbb\xbf" + VARIANTS_TEXT.replace("\n", "\r\n").encode()
        form = self._form(file_content=windows_file)
        self.assertTrue(form.is_valid(), form.errors)
        lines = ManualVariantEntry.get_entry_lines(form.cleaned_data["variants_text"])
        self.assertEqual(VARIANTS_TEXT.split("\n"), [line for _, line, _ in lines])

        self.assertFalse(self._form(file_content=b"\xff\xfe\x00").is_valid())
        self.assertFalse(self._form(VARIANTS_TEXT, file_content=windows_file).is_valid())


class ManualVariantEntrySampleTest(ManualVariantEntryTestCase):

    def test_default_imports_variants_only(self):
        mvec = self._create_manual_variants()
        file_upload = mvec.uploadedmanualvariantentrycollection.file_upload
        self.assertEqual(file_upload.file_type, UploadedFileTypes.MANUAL_VARIANT_ENTRY)

    def _create_as_sample_vcf(self, sample_name) -> ManualVariantEntryCollection:
        """ Runs the import as far as the VCF and its sample being made """
        mvec = self._create_manual_variants(sample_name=sample_name)
        self._run_create_vcf_step(mvec)
        file_upload = mvec.uploadedmanualvariantentrycollection.file_upload
        header_step = file_upload.uploadpipeline.uploadstep_set.get(
            script=full_class_name(ImportCreateVCFModelForManualVariantEntryTask))
        ImportCreateVCFModelForManualVariantEntryTask.process_items(header_step)
        mvec.refresh_from_db()
        return mvec

    def test_create_as_sample_imports_one_sample_vcf(self):
        sample_name = "my variant list"
        mvec = self._create_as_sample_vcf(sample_name)
        file_upload = mvec.uploadedmanualvariantentrycollection.file_upload
        self.assertEqual(file_upload.file_type, UploadedFileTypes.MANUAL_VARIANT_ENTRY_SAMPLE)
        upload_pipeline = file_upload.uploadpipeline

        # A list of variants, not an individual - none of the per-sample steps (counts, somalier), but the VCF stats
        step_names = set(upload_pipeline.uploadstep_set.values_list("name", flat=True))
        self.assertEqual(step_names, {"Create Manual Variant Entry VCF", "Create Data from VCF Header",
                                      UploadStep.PREPROCESS_VCF_NAME,
                                      "CheckStartAnnotationTask", "Schedule Parallel VCF Processing tasks",
                                      "VCFCheckAnnotationTask", "ManualVariantsPostInsertTask",
                                      "ImportGenotypeVCFSuccessTask", "Calculate VCF Stats"})

        vcf = mvec.vcf
        self.assertEqual(vcf.genome_build, self.grch37)  # From the upload - the VCF header has no contigs
        self.assertFalse(vcf.variant_zygosity_count)
        self.assertEqual(list(vcf.sample_set.values_list("name", flat=True)), [sample_name])
        self.assertEqual(mvec.sample.cohortsample_set.get().cohort, vcf.cohort)

    def test_watch_page_redirects_to_sample_once_imported(self):
        mvec = self._create_as_sample_vcf("my variant list")
        self.client.force_login(self.user)
        watch_url = reverse("watch_manual_variant_entry", kwargs={"pk": mvec.pk})
        self.assertEqual(self.client.get(watch_url).status_code, 200)  # Importing - keeps polling

        mvec.sample.import_status = ImportStatus.SUCCESS
        mvec.sample.save()
        self.assertRedirects(self.client.get(watch_url), reverse("view_sample", kwargs={"sample_id": mvec.sample.pk}),
                             fetch_redirect_response=False)

    def test_create_as_sample_needs_a_name(self):
        data = {"variants_text": VARIANTS_TEXT, "genome_build": self.grch37.pk, "create_as_sample": True}
        form = ManualVariantEntryForm(data, user=self.user)
        self.assertFalse(form.is_valid())
        self.assertIn("sample_name", form.errors)

        form = ManualVariantEntryForm(data | {"sample_name": "my variant list"}, user=self.user)
        self.assertTrue(form.is_valid(), form.errors)


class ManualVariantEntryLinkingTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(cls.grch37)
        cls.user = User.objects.create_user(username="manual_variant_entry_linking_user")

    def test_each_entry_linked_across_batches(self):
        """ Two entries for the same variant each get linked, and the entry ids stay in step with
            the variants when the records span several batches """
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)

        mvec = ManualVariantEntryCollection.objects.create(user=self.user, genome_build=self.grch37)
        coordinates = [("1", 169519049, "T", "C"), ("1", 169519049, "T", "C"), ("13", 32914438, "T", "TA")]
        expected = set()
        variant_coordinates = []
        vcf_ids = []
        for line_number, (chrom, position, ref, alt) in enumerate(coordinates, start=1):
            variant = slowly_create_test_variant(chrom, position, ref, alt, self.grch37)
            mve = ManualVariantEntry.objects.create(manual_variant_entry_collection=mvec, line_number=line_number,
                                                    entry_text=f"{chrom}:{position} {ref}>{alt}")
            expected.add((mve.pk, variant.pk))
            variant_coordinates.append(VariantCoordinate.from_explicit_no_svlen(chrom, position, ref, alt))
            vcf_ids.append(mve.pk)

        vcf_filename = os.path.join(temp_dir.name, "manual_variant_entry.vcf")
        write_vcf_from_variant_coordinates(vcf_filename, variant_coordinates, vcf_ids=vcf_ids)
        file_upload = FileUpload.objects.create(path=vcf_filename, import_source=ImportSource.WEB, user=self.user,
                                                file_type=UploadedFileTypes.MANUAL_VARIANT_ENTRY)
        UploadedManualVariantEntryCollection.objects.create(file_upload=file_upload, collection=mvec)
        upload_pipeline = UploadPipeline.objects.create(file_upload=file_upload)
        upload_step = UploadStep.objects.create(upload_pipeline=upload_pipeline, sort_order=0,
                                                input_filename=vcf_filename)

        processor = BulkManualVariantEntryLinkingVCFProcessor(upload_step, None, batch_size=2)
        for v in cyvcf2.VCF(vcf_filename):
            processor.process_entry(v)
        processor.finish()

        created = set(CreatedManualVariant.objects.filter(manual_variant_entry__manual_variant_entry_collection=mvec)
                      .values_list("manual_variant_entry_id", "variant_id"))
        self.assertEqual(created, expected)
