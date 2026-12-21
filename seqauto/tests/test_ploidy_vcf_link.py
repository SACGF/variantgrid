"""
    A DRAGEN ploidy VCF sent by a pipeline as a second SingleSampleVCF off the sample's BAM (its own variant caller):
    the small variant VCF's sample takes its sex karyotype through the shared sequencing sample, with no extraction
    linked (#2992)
"""
import os

from django.contrib.auth.models import User
from django.test import TestCase, override_settings
from django.utils import timezone

from patients.enums import Sex
from seqauto.models import Aligner, AlignmentFile, SingleSampleVCF, VariantCaller
from seqauto.tests.test_extraction_link import make_sample_sheet, make_sequencing_run
from seqauto.upload_links import create_backend_vcf_links, link_samples_and_vcfs_to_sequencing
from snpdb.enums import ImportSource
from snpdb.models import VCF, Sample
from snpdb.models.models_vcf import SamplePloidy
from upload.models import FileUpload, UploadedVCF


@override_settings(SEQAUTO_ENABLED=True)
class PloidyVCFFromSequencingSampleTest(TestCase):
    def setUp(self):
        self.user = User.objects.create_user(username="ploidy_link_user")
        self.sequencing_run = make_sequencing_run("WGS_PLOIDY_RUN")
        _, self.sequencing_samples = make_sample_sheet(self.sequencing_run, ["SMP5008", "SMP5009"])
        self.aligner, _ = Aligner.objects.get_or_create(name="dragen", version="4.2.7")
        self.small_variant_caller = VariantCaller.objects.create(name="WGS_dragen_caller", version="4.2.7")
        self.ploidy_caller = VariantCaller.objects.create(name="WGS_dragen_ploidy_caller", version="4.2.7")

    def _send_vcf(self, sequencing_sample, suffix, variant_caller) -> Sample:
        """ Register the VCF off the sample's BAM, then import and link it the way the upload pipeline does """
        name = sequencing_sample.sample_name
        alignment_file, _ = AlignmentFile.objects.get_or_create(path=f"/data/wgs/{name}.bam",
                                                                defaults={"name": f"{name}.bam",
                                                                          "sequencing_run": self.sequencing_run,
                                                                          "sequencing_sample": sequencing_sample,
                                                                          "aligner": self.aligner})
        path = f"/data/wgs/{name}.{suffix}.vcf.gz"
        single_sample_vcf = SingleSampleVCF.objects.create(path=path, sequencing_run=self.sequencing_run,
                                                           sequencing_sample=sequencing_sample,
                                                           variant_caller=variant_caller)
        single_sample_vcf.alignment_files.add(alignment_file)

        vcf = VCF.objects.create(name=os.path.basename(path), date=timezone.now(), user=self.user,
                                 genotype_samples=1)
        sample = Sample.objects.create(vcf=vcf, name=name, vcf_sample_name=name)
        file_upload = FileUpload.objects.create(path=path, name=vcf.name, user=self.user,
                                                import_source=ImportSource.SEQAUTO)
        uploaded_vcf = UploadedVCF.objects.create(file_upload=file_upload, vcf=vcf)
        link_samples_and_vcfs_to_sequencing(create_backend_vcf_links(uploaded_vcf))
        return Sample.objects.get(pk=sample.pk)

    def _send_ploidy_vcf(self, sequencing_sample, sex_karyotype) -> Sample:
        sample = self._send_vcf(sequencing_sample, "ploidy", self.ploidy_caller)
        SamplePloidy.objects.create(sample=sample, sex_karyotype=sex_karyotype, reference_sex_karyotype="XY")
        return sample

    def test_small_variant_sample_takes_ploidy_sex_from_its_sequencing_sample(self):
        sequencing_sample = self.sequencing_samples[0]
        small_variant_sample = self._send_vcf(sequencing_sample, "hard-filtered", self.small_variant_caller)
        ploidy_sample = self._send_ploidy_vcf(sequencing_sample, "XXY")
        self.assertIsNone(small_variant_sample.extraction)

        small_variant_sample = Sample.objects.get(pk=small_variant_sample.pk)
        sex, detail = small_variant_sample.get_detected_sex()
        self.assertEqual(Sex.MALE, sex)
        self.assertIn(f"of sample {ploidy_sample.name}, which shares this sample's sequencing sample", detail)
        self.assertEqual("sequencing sample", small_variant_sample.ploidy_shared_through)  # the sample page's karyotype row

    def test_another_sequencing_samples_ploidy_is_not_shared(self):
        small_variant_sample = self._send_vcf(self.sequencing_samples[0], "hard-filtered", self.small_variant_caller)
        self._send_ploidy_vcf(self.sequencing_samples[1], "XXY")
        self.assertEqual(Sex.UNKNOWN, Sample.objects.get(pk=small_variant_sample.pk).detected_sex)
