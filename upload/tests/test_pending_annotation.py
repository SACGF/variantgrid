"""
An upload waiting for annotation (UploadedVCFPendingAnnotation) moves on when the annotation run covering its new
variants finishes, whichever way it finishes - including a run with nothing to annotate, closed by the count lane
(#2932).
"""
from datetime import timedelta
from unittest import mock

from django.contrib.auth.models import User
from django.test import TestCase, override_settings
from django.utils import timezone

from annotation.enums import AnnotationStatus, VariantAnnotationPipelineType
from annotation.fake_data import get_fake_vep_version, retire_seeded_annotation_version
from annotation.models import AnnotationVersion, VariantAnnotationVersion
from annotation.models.models_annotation_run import AnnotationRangeLock, AnnotationRun
from annotation.tasks.annotation_scheduler_task import COUNT_LEASE_PREFIX, count_annotation_runs
from genes.enums import AnnotationConsortium
from library.genomics.vcf_enums import VCFSymbolicAllele
from snpdb.enums import ImportSource, ImportStatus
from snpdb.models import VCF, GenomeBuild, VariantCoordinate
from snpdb.tests.utils.vcf_testing_utils import (
    slowly_create_test_variant,
    slowly_create_test_variant_from_coordinate,
)
from upload.enums import UploadedFileTypes, VCFPipelineStage
from upload.models import (
    FileUpload,
    ProcessingStatus,
    UploadedVCF,
    UploadedVCFPendingAnnotation,
    UploadedVCFPipelineMaxVariant,
    UploadPipeline,
)

STRUCTURAL = VariantAnnotationPipelineType.STRUCTURAL_VARIANT
SV_MAX_SIZE = 1000


@override_settings(ANNOTATION_VEP_SV_MAX_SIZE=SV_MAX_SIZE)
class PendingAnnotationTestCase(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        cls.user = User.objects.create_user(username="pending_annotation_user", password="x")
        retire_seeded_annotation_version(cls.grch37)
        kwargs = get_fake_vep_version(cls.grch37, AnnotationConsortium.ENSEMBL, 2)
        kwargs["status"] = VariantAnnotationVersion.Status.ACTIVE
        kwargs["sv_max_size"] = SV_MAX_SIZE
        cls.vav = VariantAnnotationVersion.objects.create(**kwargs)
        AnnotationVersion.objects.create(genome_build=cls.grch37, variant_annotation_version=cls.vav)

        cls.snv = slowly_create_test_variant("1", 100000, 'A', 'T', cls.grch37)
        # A ploidy VCF's aneuploidy: too long for VEP, so the SV run over it has nothing to dump
        trisomy_21 = VariantCoordinate(chrom="21", position=1, ref="N", alt=VCFSymbolicAllele.DUP_CHROM,
                                       svlen=48129894)
        cls.whole_chromosome = slowly_create_test_variant_from_coordinate(trisomy_21, cls.grch37)

    def test_empty_run_finished_by_count_lane_releases_upload(self):
        file_upload = FileUpload.objects.create(user=self.user, name="agent_test_ploidy.vcf",
                                                file_type=UploadedFileTypes.VCF,
                                                import_source=ImportSource.WEB_UPLOAD)
        pipeline = UploadPipeline.objects.create(status=ProcessingStatus.PROCESSING, file_upload=file_upload)
        vcf = VCF.objects.create(name="agent_test_ploidy", genotype_samples=1, genome_build=self.grch37,
                                 import_status=ImportStatus.IMPORTING, user=self.user, date=timezone.now())
        uploaded_vcf = UploadedVCF.objects.create(file_upload=file_upload, upload_pipeline=pipeline, vcf=vcf)
        UploadedVCFPipelineMaxVariant.objects.create(uploaded_vcf=uploaded_vcf, pipeline_type=STRUCTURAL,
                                                     max_variant=self.whole_chromosome)

        lock = AnnotationRangeLock.objects.create(version=self.vav, min_variant=self.snv,
                                                  max_variant=self.whole_chromosome, count=2)
        sv_run = AnnotationRun.objects.create(annotation_range_lock=lock, pipeline_type=STRUCTURAL)

        pending = UploadedVCFPendingAnnotation.objects.create(uploaded_vcf=uploaded_vcf)
        with mock.patch("upload.models.models.app.send_task") as send_task:
            send_task.return_value.id = "schedule-annotation-complete"
            pending.attempt_schedule_annotation_stage_steps(self.vav)
            send_task.assert_not_called()  # the SV run is still pending

            token = f"{COUNT_LEASE_PREFIX}test"
            AnnotationRun.objects.filter(pk=sv_run.pk).update(
                leased_by=token, lease_expires=timezone.now() + timedelta(seconds=60))
            count_annotation_runs([sv_run.pk], token)

        sv_run.refresh_from_db()
        self.assertEqual(AnnotationStatus.FINISHED, sv_run.status)
        pending.refresh_from_db()
        self.assertIsNotNone(pending.finished)
        send_task.assert_called_once()
        self.assertEqual((pipeline.pk, VCFPipelineStage.ANNOTATION_COMPLETE), send_task.call_args.kwargs["args"])
