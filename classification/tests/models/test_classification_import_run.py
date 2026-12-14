from datetime import timedelta
from unittest.mock import patch

from django.db.models import F
from django.dispatch import receiver
from django.test import TestCase
from django.urls import reverse
from django.utils.timezone import now

from annotation.fake_data import get_fake_annotation_version
from classification.enums import ClassificationImportRunStatus, SubmissionSource
from classification.models.classification import Classification
from classification.models.classification_import_run import (
    MAX_IMPORT_AGE,
    ClassificationImportRun,
    classification_imports_complete_signal,
)
from classification.models.classification_inserter import BulkClassificationInserter
from classification.models.classification_variant_info_models import (
    ImportedAlleleInfo,
    allele_info_changed_signal,
)
from classification.models.uploaded_classifications_unmapped import (
    UploadedClassificationsUnmapped,
    UploadedClassificationsUnmappedStatus,
)
from classification.tasks.classification_import_task import (
    close_abandoned_classification_import_runs_task,
)
from classification.tests.models.test_utils import ClassificationTestUtils
from eventlog.models import Event
from snpdb.models import GenomeBuild, GenomeBuildPatchVersion
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant


class ClassificationImportRunAlreadyWithdrawnTest(TestCase):

    def setUp(self):
        ClassificationTestUtils.setUp()

    @patch("classification.models.classification_import_run.MAX_LAB_RECORD_IDS_ALREADY_WITHDRAWN", 1)
    def test_lab_record_ids_already_withdrawn(self):
        lab, user = ClassificationTestUtils.lab_and_user()
        for lab_record_id in ["withdrawn_1", "withdrawn_2"]:
            classification = Classification.create(user=user, lab=lab, lab_record_id=lab_record_id,
                                                   data={"condition": "x"}, save=True,
                                                   source=SubmissionSource.API)
            classification.publish_latest(user=user)
            classification.set_withdrawn(user=user, withdraw=True)

        upload = UploadedClassificationsUnmapped.objects.create(
            url="file:///test.json", filename="test.json", lab=lab, user=user,
            status=UploadedClassificationsUnmappedStatus.Processed, validation_summary={"message_counts": {}})
        import_run = ClassificationImportRun.objects.create(identifier="test_already_withdrawn", from_file=upload)
        inserter = BulkClassificationInserter(user=user)
        for lab_record_id in ["withdrawn_1", "withdrawn_2"]:
            response = inserter.insert({"id": f"{lab.group_name}/{lab_record_id}", "upsert": {"condition": "y"}},
                                       submission_source=SubmissionSource.API, import_run=import_run)
            import_run.increment_status(response)
        inserter.finish()
        import_run.save()

        self.assertEqual(import_run.row_count_already_withdrawn, 2)
        self.assertEqual(import_run.lab_record_ids_already_withdrawn, ["withdrawn_1"], "Capped at max")
        self.assertTrue(import_run.lab_record_ids_already_withdrawn_truncated)

        self.client.force_login(user)
        response = self.client.get(reverse("classification_upload_unmapped_status_detail",
                                           kwargs={"uploaded_classification_unmapped_id": upload.pk}))
        withdrawn_1 = Classification.objects.get(lab=lab, lab_record_id="withdrawn_1")
        self.assertContains(response, reverse("view_classification", kwargs={"classification_id": withdrawn_1.pk}))
        self.assertContains(response, "Only the first 1 are listed")


class ClassificationImportRunAbandonedTest(TestCase):

    def test_abandoned_run_closed_without_another_import(self):
        abandoned = ClassificationImportRun.objects.create(identifier="abandoned")
        recent = ClassificationImportRun.objects.create(identifier="recent")
        ClassificationImportRun.objects.filter(pk=abandoned.pk).update(modified=now() - MAX_IMPORT_AGE - timedelta(minutes=1))

        close_abandoned_classification_import_runs_task()
        abandoned.refresh_from_db()
        self.assertEqual(abandoned.status, ClassificationImportRunStatus.UNFINISHED)
        self.assertEqual(ClassificationImportRun.ongoing_imports(), "recent")

        ClassificationImportRun.objects.filter(pk=recent.pk).update(modified=now() - MAX_IMPORT_AGE - timedelta(minutes=1))
        with patch.object(classification_imports_complete_signal, "send") as complete_signal:
            close_abandoned_classification_import_runs_task()
        complete_signal.assert_called_once()


class ClassificationImportRunRunningTest(TestCase):
    """ #3010 - work that isn't an import holds a run open so per-classification work is done once at the end """

    def test_nested_run_does_not_end_outer_run(self):
        with patch.object(classification_imports_complete_signal, "send") as complete_signal:
            with ClassificationImportRun.running("outer"):
                with ClassificationImportRun.running("outer"):
                    pass
                self.assertEqual(ClassificationImportRun.ongoing_imports(), "outer")
                complete_signal.assert_not_called()
            complete_signal.assert_called_once()
        self.assertIsNone(ClassificationImportRun.ongoing_imports())

    def test_run_completes_on_error(self):
        with self.assertRaises(ValueError):
            with ClassificationImportRun.running("fails"):
                raise ValueError()
        self.assertIsNone(ClassificationImportRun.ongoing_imports())

    def test_heartbeat_keeps_long_run_open(self):
        with ClassificationImportRun.running("long", notify=False) as import_run:
            long_ago = now() - MAX_IMPORT_AGE + timedelta(seconds=30)
            ClassificationImportRun.objects.filter(pk=import_run.pk).update(modified=long_ago)
            import_run.refresh_from_db()
            import_run.heartbeat()
            ClassificationImportRun.objects.filter(pk=import_run.pk).update(modified=F("modified") - timedelta(minutes=1))
            close_abandoned_classification_import_runs_task()
            self.assertEqual(ClassificationImportRun.ongoing_imports(), "long")

    def test_internal_run_sends_no_notifications(self):
        with ClassificationImportRun.running("internal", notify=False):
            pass
        self.assertFalse(Event.objects.filter(name="Import started").exists())


class RelinkVariantsImportRunTest(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        genome_build = GenomeBuild.grch37()
        get_fake_annotation_version(genome_build)
        patch_version = GenomeBuildPatchVersion.get_unspecified_patch_version_for(genome_build)
        for pos in (32890572, 32890573):
            variant = slowly_create_test_variant("13", pos, "G", "A", genome_build)
            allele_info = ImportedAlleleInfo.objects.create(imported_genome_build_patch_version=patch_version,
                                                            imported_g_hgvs=f"NC_000013.10:g.{pos}G>A")
            allele_info.set_variant_and_save(matched_variant=variant)

    def test_relink_defers_per_record_work_to_one_catch_up(self):
        ongoing_during_relink = []

        @receiver(allele_info_changed_signal, sender=ImportedAlleleInfo)
        def record_ongoing(sender, allele_info, **kwargs):
            ongoing_during_relink.append(ClassificationImportRun.ongoing_imports())

        try:
            with patch.object(classification_imports_complete_signal, "send") as complete_signal:
                relinked = ImportedAlleleInfo.relink_variants(force_update=True)
        finally:
            allele_info_changed_signal.disconnect(record_ongoing, sender=ImportedAlleleInfo)

        self.assertEqual(len(ongoing_during_relink), 2)
        self.assertTrue(all(ongoing_during_relink))
        self.assertEqual(relinked, 2)
        complete_signal.assert_called_once()
        self.assertIsNone(ClassificationImportRun.ongoing_imports())
