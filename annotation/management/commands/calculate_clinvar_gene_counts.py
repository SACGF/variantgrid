"""
Counts each build's latest ClinVar version per gene (#1565) now. New versions are counted when they're imported and
annotated, so this is for one imported before that, or to recount.
"""
from django.core.management import BaseCommand

from annotation.clinvar_gene_counts import count_clinvar_genes
from annotation.models import AnnotationVersion
from snpdb.models import GenomeBuild


class Command(BaseCommand):
    help = "Count pathogenic / uncertain / benign ClinVar variants per gene"

    def handle(self, *args, **options):
        for genome_build in GenomeBuild.builds_with_annotation():
            annotation_version = AnnotationVersion.latest(genome_build, validate=False)
            clinvar_version = annotation_version and annotation_version.clinvar_version
            if clinvar_version is None or clinvar_version.data_archived:
                self.stdout.write(f"{genome_build}: no ClinVar")
                continue
            num_genes = count_clinvar_genes(annotation_version)
            self.stdout.write(f"{genome_build}: {clinvar_version} - {num_genes} genes")
