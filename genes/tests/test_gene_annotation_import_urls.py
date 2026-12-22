from django.test import TestCase

from genes.gene_annotation_import_urls import (
    canonical_import_url,
    release_name_date,
    release_name_from_url,
)


class CanonicalImportUrlTest(TestCase):
    def test_scheme_becomes_https(self):
        self.assertEqual(
            "https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz",
            canonical_import_url(
                "ftp://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz"))

    def test_ensembl_gff3_becomes_gtf(self):
        self.assertEqual(
            "https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz",
            canonical_import_url(
                "ftp://ftp.ensembl.org/pub/release-112/gff3/homo_sapiens/Homo_sapiens.GRCh38.112.gff3.gz"))

    def test_refseq_archive_gff3_is_left_alone(self):
        """ RefSeq archive files are named '.gff3.gz' but have no GTF equivalent, so rewriting the
            extension would invent a url that doesn't exist """
        archive_url = ("ftp://ftp.ncbi.nlm.nih.gov/genomes/archive/old_refseq/Homo_sapiens/ARCHIVE/"
                       "ANNOTATION_RELEASE.105/GFF/ref_GRCh37.p13_top_level.gff3.gz")
        self.assertEqual(archive_url.replace("ftp://", "https://"), canonical_import_url(archive_url))

    def test_uta_connection_string_untouched(self):
        """ Not a file - a database connection """
        uta = "postgresql://uta.biocommons.org/uta_20241220"
        self.assertEqual(uta, canonical_import_url(uta))


class ReleaseNameTest(TestCase):
    def test_name_and_date_from_url(self):
        ncbi = "https://ftp.ncbi.nlm.nih.gov/genomes"
        ensembl = "https://ftp.ensembl.org/pub"
        # A date only where the name has one, and no more precise than the name
        for url, name, name_date in [
            (f"{ncbi}/all/annotation_releases/9606/GCF_000001405.40-RS_2025_08/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
             "RS_2025_08", "August 2025"),
            (f"{ncbi}/all/annotation_releases/9606/105.20220307/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.gff.gz",
             "105.20220307", "7 March 2022"),
            (f"{ncbi}/all/annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gff.gz",
             "110", None),
            (f"{ncbi}/archive/old_refseq/Homo_sapiens/ARCHIVE/ANNOTATION_RELEASE.105/GFF/ref_GRCh37.p13_top_level.gff3.gz",
             "105", None),
            (f"{ensembl}/grch37/release-87/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz", "87", None),
            (f"{ensembl}/rapid-release/species/Homo_sapiens/GCA_009914755.4/ensembl/geneset/2022_06/"
             "Homo_sapiens-GCA_009914755.4-2022_06-genes.gtf.gz", "2022_06", "June 2022"),
        ]:
            with self.subTest(name=name):
                self.assertEqual(name, release_name_from_url(url))
                self.assertEqual(name_date, release_name_date(name))

    def test_url_without_a_release(self):
        self.assertIsNone(release_name_from_url("postgresql://uta.biocommons.org/uta_20241220"))

    def test_digits_that_are_not_a_date(self):
        self.assertIsNone(release_name_date("109.20201399"))
