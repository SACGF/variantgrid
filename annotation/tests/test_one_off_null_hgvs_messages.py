from io import StringIO

from django.core.management import call_command
from django.test import TestCase

from annotation.fake_data import get_fake_annotation_version
from annotation.models.models import VariantAnnotation, VariantTranscriptAnnotation
from annotation.models.models_annotation_run import AnnotationRangeLock, AnnotationRun
from library.genomics.vcf_enums import VCFSymbolicAllele
from snpdb.models import GenomeBuild, VariantCoordinate
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant_from_coordinate

TOO_LONG = "HGVS not calculated due to length"
ERROR = "Error creating HGVS"
G_HGVS = "NC_000003.11:g.128200001_128210000del"
C_HGVS = "NM_032638.4(GATA2):c.1_100del"


class OneOffNullHGVSMessagesTest(TestCase):
    """ Rows as annotation wrote them before #3002: a message where the HGVS would be """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        cls.vav = get_fake_annotation_version(grch37).variant_annotation_version

        def create_variant(position, alt):
            vc = VariantCoordinate(chrom="3", position=position, ref="A", alt=alt, svlen=10_000)
            return slowly_create_test_variant_from_coordinate(vc, grch37)

        cls.variants = {
            "cnv": create_variant(128200000, VCFSymbolicAllele.CNV),
            "too_long": create_variant(128300000, VCFSymbolicAllele.DUP),
            "has_hgvs": create_variant(128400000, VCFSymbolicAllele.DEL),
        }
        lock = AnnotationRangeLock.objects.create(version=cls.vav, min_variant=cls.variants["cnv"],
                                                  max_variant=cls.variants["has_hgvs"], count=3)
        run = AnnotationRun.objects.create(annotation_range_lock=lock)
        for name, hgvs_c, hgvs_g in [("cnv", None, ERROR), ("too_long", TOO_LONG, TOO_LONG),
                                     ("has_hgvs", C_HGVS, G_HGVS)]:
            kwargs = {"version": cls.vav, "variant": cls.variants[name], "annotation_run": run, "hgvs_c": hgvs_c}
            VariantAnnotation.objects.create(hgvs_g=hgvs_g, **kwargs)
            VariantTranscriptAnnotation.objects.create(**kwargs)

    def _hgvs(self, model, name) -> tuple:
        fields = ["hgvs_c", "hgvs_g"] if model is VariantAnnotation else ["hgvs_c"]
        return model.objects.values_list(*fields).get(version=self.vav, variant=self.variants[name])

    def test_messages_cleared_and_hgvs_kept(self):
        call_command("one_off_null_hgvs_messages", stdout=StringIO())

        self.assertEqual((None, None), self._hgvs(VariantAnnotation, "cnv"))
        self.assertEqual((None, None), self._hgvs(VariantAnnotation, "too_long"))
        self.assertEqual((None,), self._hgvs(VariantTranscriptAnnotation, "too_long"))
        self.assertEqual((C_HGVS, G_HGVS), self._hgvs(VariantAnnotation, "has_hgvs"))
        self.assertEqual((C_HGVS,), self._hgvs(VariantTranscriptAnnotation, "has_hgvs"))

    def test_every_pk_range_is_covered(self):
        """ Rows land in different batches once the range is smaller than their pk spread """
        call_command("one_off_null_hgvs_messages", batch_size=1, stdout=StringIO())

        self.assertEqual((None, None), self._hgvs(VariantAnnotation, "cnv"))
        self.assertEqual((None, None), self._hgvs(VariantAnnotation, "too_long"))
        self.assertEqual((None,), self._hgvs(VariantTranscriptAnnotation, "too_long"))

    def test_dry_run_writes_nothing(self):
        out = StringIO()
        call_command("one_off_null_hgvs_messages", dry_run=True, stdout=out)

        self.assertIn("VariantAnnotation.hgvs_g: 2", out.getvalue())
        self.assertEqual((None, ERROR), self._hgvs(VariantAnnotation, "cnv"))
        self.assertEqual((TOO_LONG,), self._hgvs(VariantTranscriptAnnotation, "too_long"))
