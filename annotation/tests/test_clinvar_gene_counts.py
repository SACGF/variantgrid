from django.test import TestCase
from django.utils import timezone

from annotation.clinvar_gene_counts import count_clinvar_genes, count_clinvar_genes_if_ready
from annotation.enums import Pathogenicity
from annotation.fake_data import (
    create_fake_variants,
    get_fake_annotation_version,
)
from annotation.models import (
    AnnotationRangeLock,
    AnnotationRun,
    ClinVar,
    ClinVarGeneCount,
    VariantAnnotation,
)
from genes.models import GeneSymbol
from library.django_utils.django_partition import bulk_create_in_partition
from snpdb.models import GenomeBuild, Variant


class ClinVarGeneCountsTest(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.grch37()
        cls.annotation_version = get_fake_annotation_version(cls.genome_build)
        cls.clinvar_version = cls.annotation_version.clinvar_version
        create_fake_variants(cls.genome_build)
        for symbol in ("CVGENEA", "CVGENEB"):
            GeneSymbol.objects.get_or_create(symbol=symbol)

        records = [
            ("CVGENEA", Pathogenicity.PATHOGENIC),
            ("cvgenea", Pathogenicity.LIKELY_PATHOGENIC),  # VEP's case can differ from ours
            ("CVGENEA", Pathogenicity.UNCERTAIN),
            ("CVGENEB", Pathogenicity.BENIGN),
            ("NOSUCHGENE", Pathogenicity.PATHOGENIC),
            ("CVGENEB", 0),  # No germline classification
        ]
        variants = list(Variant.objects.filter(Variant.get_no_reference_q()).order_by("pk")[:len(records)])
        records = records[:len(variants)]
        vav = cls.annotation_version.variant_annotation_version
        range_lock = AnnotationRangeLock.objects.create(version=vav, min_variant=variants[0],
                                                        max_variant=variants[-1], count=len(variants))
        cls.annotation_run = AnnotationRun.objects.create(annotation_range_lock=range_lock)
        bulk_create_in_partition(vav, VariantAnnotation, "annotation_variantannotation", [
            VariantAnnotation(version=vav, variant=variant, annotation_run=cls.annotation_run, symbol=symbol)
            for variant, (symbol, _) in zip(variants, records, strict=True)])
        bulk_create_in_partition(cls.clinvar_version, ClinVar, "annotation_clinvar", [
            ClinVar(version=cls.clinvar_version, variant=variant, clinvar_variation_id=i, clinvar_allele_id=i,
                    highest_pathogenicity=pathogenicity)
            for i, (variant, (_, pathogenicity)) in enumerate(zip(variants, records, strict=True))])

    def _counts(self) -> dict[str, tuple]:
        qs = ClinVarGeneCount.objects.filter(clinvar_version=self.clinvar_version)
        return {str(symbol): tuple(counts) for symbol, *counts in
                qs.values_list("gene_symbol_id", "pathogenic", "uncertain", "benign")}

    def test_counts_by_gene_and_classification(self):
        expected = {"CVGENEA": (2, 1, 0), "CVGENEB": (0, 0, 1)}
        count_clinvar_genes(self.annotation_version)
        self.assertEqual(self._counts(), expected)
        count_clinvar_genes(self.annotation_version)  # A recount replaces
        self.assertEqual(self._counts(), expected)

    def _finish_annotation(self):
        now = timezone.now()
        for field in ("dump_start", "dump_end", "annotation_start", "annotation_end", "upload_start", "upload_end"):
            setattr(self.annotation_run, field, now)
        self.annotation_run.dump_count = 6
        self.annotation_run.vcf_dump_filename = "fake.vcf"
        self.annotation_run.vcf_annotated_filename = "fake_annotated.vcf"
        self.annotation_run.save()

    def test_waits_for_the_import_and_annotation(self):
        self.clinvar_version.import_finished = timezone.now()
        self.clinvar_version.save()
        count_clinvar_genes_if_ready(self.genome_build)
        self.assertEqual(self._counts(), {}, "Annotation is still running")

        self.clinvar_version.import_finished = None
        self.clinvar_version.save()
        self._finish_annotation()
        count_clinvar_genes_if_ready(self.genome_build)
        self.assertEqual(self._counts(), {}, "ClinVar is still being imported")

        self.clinvar_version.import_finished = timezone.now()
        self.clinvar_version.save()
        count_clinvar_genes_if_ready(self.genome_build)
        self.assertEqual(set(self._counts()), {"CVGENEA", "CVGENEB"})
