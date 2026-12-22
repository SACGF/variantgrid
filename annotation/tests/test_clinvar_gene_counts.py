from django.test import TestCase
from django.utils import timezone

from annotation.clinvar_gene_counts import count_clinvar_genes, count_clinvar_genes_if_ready
from annotation.enums import Pathogenicity
from annotation.fake_data import get_fake_annotation_version
from annotation.models import (
    AnnotationRangeLock,
    AnnotationRun,
    ClinVar,
    ClinVarGeneCount,
    VariantAnnotation,
)
from genes.enums import AnnotationConsortium
from genes.fake_data import create_fake_gene_version
from genes.gene_symbol_view_info import GeneSymbolViewInfo
from genes.models import GeneSymbol
from library.django_utils.django_partition import bulk_create_in_partition
from snpdb.models import GenomeBuild
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant

CONFLICTING = "Conflicting_classifications_of_pathogenicity"


class ClinVarGeneCountsTest(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.grch37()
        cls.annotation_version = get_fake_annotation_version(cls.genome_build)
        cls.clinvar_version = cls.annotation_version.clinvar_version
        # CVGENEA has a gene in each consortium
        cls.refseq_a = create_fake_gene_version(cls.genome_build, "990001", "CVGENEA", AnnotationConsortium.REFSEQ).gene
        cls.ensembl_a = create_fake_gene_version(cls.genome_build, "ENSG99000000001", "CVGENEA",
                                                 AnnotationConsortium.ENSEMBL).gene
        cls.gene_b = create_fake_gene_version(cls.genome_build, "990002", "CVGENEB", AnnotationConsortium.REFSEQ).gene
        cls.gene_c = create_fake_gene_version(cls.genome_build, "990003", "CVGENEC", AnnotationConsortium.REFSEQ).gene

        records = [
            ("CVGENEA", cls.refseq_a, Pathogenicity.PATHOGENIC, "Pathogenic"),
            ("CVOLDNAME", cls.refseq_a, Pathogenicity.LIKELY_PATHOGENIC, "Likely_pathogenic"),  # VEP can have a gene's previous symbol
            ("CVGENEA", cls.ensembl_a, Pathogenicity.UNCERTAIN, "Uncertain_significance"),
            # A conflicting variant's highest_pathogenicity is its highest submission, or 0 in older imports
            ("CVGENEA", cls.refseq_a, Pathogenicity.PATHOGENIC, CONFLICTING),
            ("CVGENEC", cls.gene_c, 0, CONFLICTING),
            ("CVGENEB", cls.gene_b, Pathogenicity.BENIGN, "Benign"),
            ("CVGENEB", cls.gene_b, Pathogenicity.LIKELY_BENIGN, "Likely_benign"),
            (None, None, Pathogenicity.PATHOGENIC, "Pathogenic"),  # Intergenic
            ("CVGENEB", cls.gene_b, 0, "not_provided"),  # No germline classification
        ]
        variants = [slowly_create_test_variant("3", 128198980 + i, "A", "T", cls.genome_build)
                    for i in range(len(records))]
        vav = cls.annotation_version.variant_annotation_version
        range_lock = AnnotationRangeLock.objects.create(version=vav, min_variant=variants[0],
                                                        max_variant=variants[-1], count=len(variants))
        cls.annotation_run = AnnotationRun.objects.create(annotation_range_lock=range_lock)
        bulk_create_in_partition(vav, VariantAnnotation, "annotation_variantannotation", [
            VariantAnnotation(version=vav, variant=variant, annotation_run=cls.annotation_run, symbol=symbol,
                              gene=gene)
            for variant, (symbol, gene, _, _) in zip(variants, records, strict=True)])
        bulk_create_in_partition(cls.clinvar_version, ClinVar, "annotation_clinvar", [
            ClinVar(version=cls.clinvar_version, variant=variant, clinvar_variation_id=i, clinvar_allele_id=i,
                    highest_pathogenicity=pathogenicity, clinical_significance=clinical_significance)
            for i, (variant, (_, _, pathogenicity, clinical_significance)) in enumerate(zip(variants, records, strict=True))])

    def _counts(self) -> dict[str, dict]:
        """ {gene id: its non-zero counts} """
        columns = ["benign", "likely_benign", "uncertain", "likely_pathogenic", "pathogenic", "conflicting"]
        qs = ClinVarGeneCount.objects.filter(clinvar_version=self.clinvar_version)
        return {row.pop("gene_id"): {column: count for column, count in row.items() if count}
                for row in qs.values("gene_id", *columns)}

    def test_counts_by_gene_and_classification(self):
        expected = {
            self.refseq_a.pk: {"pathogenic": 1, "likely_pathogenic": 1, "conflicting": 1},
            self.ensembl_a.pk: {"uncertain": 1},
            self.gene_b.pk: {"benign": 1, "likely_benign": 1},
            self.gene_c.pk: {"conflicting": 1},
        }
        count_clinvar_genes(self.annotation_version)
        self.assertEqual(self._counts(), expected)
        count_clinvar_genes(self.annotation_version)  # A recount replaces
        self.assertEqual(self._counts(), expected)

    def test_gene_page_sums_the_symbols_genes(self):
        count_clinvar_genes(self.annotation_version)
        gene_symbol = GeneSymbol.objects.get(symbol="CVGENEA")
        view_info = GeneSymbolViewInfo(gene_symbol, self.genome_build, user=None)
        self.assertEqual(view_info.clinvar_gene_count,
                         {"clinvar_version": self.clinvar_version, "pathogenic": 2, "uncertain": 1, "benign": 0,
                          "conflicting": 1})

    def _finish_annotation(self):
        now = timezone.now()
        for field in ("dump_start", "dump_end", "annotation_start", "annotation_end", "upload_start", "upload_end"):
            setattr(self.annotation_run, field, now)
        self.annotation_run.dump_count = 10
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
        self.assertEqual(set(self._counts()), {self.refseq_a.pk, self.ensembl_a.pk, self.gene_b.pk, self.gene_c.pk})
