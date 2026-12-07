"""
Tests for the 'vcf_clean_and_filter' management command's sorted check (#127) - the marker file it writes
so preprocess_vcf can tell an unsorted VCF apart from any other failure, and the --allow-unsorted pass
that runs downstream of 'bcftools sort'.

The command only needs the fasta *index* (to rename chroms to fasta sequence names), so these tests point
the build at a placeholder fasta with a .fai built from the build's own contigs.
"""
import copy
import os
import tempfile
from contextlib import redirect_stdout
from io import StringIO

from django.conf import settings
from django.core.management import call_command
from django.core.management.base import CommandError
from django.test import TestCase, override_settings

from library.genomics.vcf_enums import UNDECLARED_FILTERS_INFO, VCFColumns
from snpdb.models import GenomeBuild
from upload.management.commands.vcf_clean_and_filter import (
    REFERENCE_SPAN_SKIP_REASON,
    SYMBOLIC_ALT_WITHOUT_LENGTH_SKIP_REASON,
)

_TEST_DIR = tempfile.mkdtemp(prefix="test_vcf_clean_and_filter_")
_TEST_FASTA = os.path.join(_TEST_DIR, "placeholder.fna")

VCF_HEADER = """##fileformat=VCFv4.2
##contig=<ID=1,length=249250621>
##contig=<ID=2,length=243199373>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
"""

SORTED_RECORDS = [("1", 200000), ("1", 154560345), ("1", 154560359), ("2", 100000)]
POSITION_BACKWARDS_RECORDS = [("1", 154560359), ("1", 154560345), ("2", 100000)]
UNGROUPED_CONTIG_RECORDS = [("1", 100000), ("2", 100000), ("1", 200000)]


def _write_atomically(filename: str, content: str):
    """ _TEST_DIR is created at import, before the parallel test runner forks, so every worker shares these
        files - write then rename, so a worker never reads one another is half way through rewriting """
    fd, tmp_filename = tempfile.mkstemp(dir=_TEST_DIR)
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        f.write(content)
    os.replace(tmp_filename, filename)


def _write_placeholder_fasta(genome_build):
    _write_atomically(_TEST_FASTA, ">placeholder\nN\n")  # Sequence is never read - only the index below
    fai_lines = [f"{accession}\t{length}\t0\t60\t61\n"
                 for accession, length in genome_build.standard_contigs.values_list("refseq_accession", "length")]
    _write_atomically(_TEST_FASTA + ".fai", "".join(fai_lines))


def _fake_annotation_settings() -> dict:
    annotation = copy.deepcopy(settings.ANNOTATION)
    annotation[settings.BUILD_GRCH37]["reference_fasta"] = _TEST_FASTA
    return annotation


_TEST_FASTA_GRCH38 = os.path.join(_TEST_DIR, "placeholder_grch38.fna")


def _write_placeholder_fasta_grch38(genome_build):
    _write_atomically(_TEST_FASTA_GRCH38, ">placeholder\nN\n")
    fai_lines = [f"{accession}\t{length}\t0\t60\t61\n"
                 for accession, length in genome_build.standard_contigs.values_list("refseq_accession", "length")]
    _write_atomically(_TEST_FASTA_GRCH38 + ".fai", "".join(fai_lines))


def _fake_annotation_settings_grch38() -> dict:
    annotation = copy.deepcopy(settings.ANNOTATION)
    annotation[settings.BUILD_GRCH38]["reference_fasta"] = _TEST_FASTA_GRCH38
    return annotation


@override_settings(ANNOTATION=_fake_annotation_settings())
class TestVCFCleanAndFilterSortedCheck(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.get_name_or_alias("GRCh37")
        _write_placeholder_fasta(cls.genome_build)

    def setUp(self):
        super().setUp()
        self.marker_file = os.path.join(_TEST_DIR, f"{self.id()}.unsorted.txt")

    def _write_vcf(self, records) -> str:
        vcf_filename = os.path.join(_TEST_DIR, f"{self.id()}.vcf")
        with open(vcf_filename, "w", encoding="utf-8") as f:
            f.write(VCF_HEADER)
            for chrom, position in records:
                f.write(f"{chrom}\t{position}\t.\tA\tT\t.\tPASS\t.\n")
        return vcf_filename

    def _run(self, records, **kwargs) -> str:
        """ Returns the written records (header stripped) """
        stdout = StringIO()
        with redirect_stdout(stdout):
            call_command("vcf_clean_and_filter", vcf=self._write_vcf(records),
                         genome_build=self.genome_build.name, **kwargs)
        return "".join(line for line in stdout.getvalue().splitlines(keepends=True) if not line.startswith("#"))

    def test_sorted_vcf_writes_records_and_no_marker(self):
        records = self._run(SORTED_RECORDS, unsorted_marker_file=self.marker_file)
        self.assertEqual(len(records.splitlines()), len(SORTED_RECORDS))
        self.assertFalse(os.path.exists(self.marker_file))

    def test_position_backwards_writes_marker(self):
        with self.assertRaises(CommandError):
            self._run(POSITION_BACKWARDS_RECORDS, unsorted_marker_file=self.marker_file)

        self.assertTrue(os.path.exists(self.marker_file))
        with open(self.marker_file, encoding="utf-8") as f:
            reason = f.read()
        self.assertIn("1:154560345", reason)
        self.assertIn("1:154560359", reason)

    def test_ungrouped_contigs_writes_marker(self):
        with self.assertRaises(CommandError):
            self._run(UNGROUPED_CONTIG_RECORDS, unsorted_marker_file=self.marker_file)

        self.assertTrue(os.path.exists(self.marker_file))
        with open(self.marker_file, encoding="utf-8") as f:
            self.assertIn("grouped together", f.read())

    def test_unsorted_fails_without_marker_file_option(self):
        with self.assertRaises(CommandError):
            self._run(POSITION_BACKWARDS_RECORDS)
        self.assertFalse(os.path.exists(self.marker_file))

    def test_allow_unsorted_writes_all_records(self):
        records = self._run(POSITION_BACKWARDS_RECORDS, allow_unsorted=True)
        self.assertEqual(len(records.splitlines()), len(POSITION_BACKWARDS_RECORDS))
        self.assertFalse(os.path.exists(self.marker_file))

    def test_allow_unsorted_renames_chroms_to_fasta_names(self):
        records = self._run(UNGROUPED_CONTIG_RECORDS, allow_unsorted=True)
        chroms = [line.split("\t")[0] for line in records.splitlines()]
        genome_fasta = self.genome_build.genome_fasta
        expected = [genome_fasta.convert_chrom_to_fasta_sequence(chrom)
                    for chrom, _ in UNGROUPED_CONTIG_RECORDS]
        self.assertEqual(chroms, expected)


@override_settings(ANNOTATION=_fake_annotation_settings())
class TestUndeclaredFiltersMovedToInfo(TestCase):
    """ An undeclared FILTER can't stay in the FILTER column - bcftools norm dies on one rather than
        warning - and dropping it loses real calls. So the record carries it in INFO past norm, and the
        genotype processor puts it back at insert. """

    FILTER_COLUMN = "LowQ;LowUniqueAlignments"

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.get_name_or_alias("GRCh37")
        _write_placeholder_fasta(cls.genome_build)

    def _run(self, filter_column: str, info: str = ".") -> tuple[list[str], dict]:
        """ Returns (written record columns, undeclared filter counts) """
        vcf_filename = os.path.join(_TEST_DIR, f"{self.id()}.vcf")
        with open(vcf_filename, "w", encoding="utf-8") as f:
            f.write(VCF_HEADER.replace(
                "#CHROM", '##FILTER=<ID=LowQ,Description="Below the passing threshold.">\n#CHROM'))
            f.write(f"1\t100000\t.\tT\tA\t0\t{filter_column}\t{info}\n")

        stats_filename = os.path.join(_TEST_DIR, f"{self.id()}.skipped_filters.txt")
        stdout = StringIO()
        with redirect_stdout(stdout):
            call_command("vcf_clean_and_filter", vcf=vcf_filename, genome_build=self.genome_build.name,
                         allow_unsorted=True, skipped_filters_stats_file=stats_filename)

        records = [line for line in stdout.getvalue().splitlines() if not line.startswith("#")]
        self.assertEqual(1, len(records))
        skipped = {}
        if os.path.exists(stats_filename):
            with open(stats_filename, encoding="utf-8") as f:
                for line in f:
                    name, count = line.rstrip("\n").split("\t")
                    skipped[name] = int(count)
        return records[0].split("\t"), skipped

    def test_undeclared_filter_moved_to_info(self):
        columns, skipped = self._run(self.FILTER_COLUMN)
        self.assertEqual("LowQ", columns[VCFColumns.FILTER], "Declared value stays in FILTER")
        self.assertEqual(f"{UNDECLARED_FILTERS_INFO}=LowUniqueAlignments", columns[VCFColumns.INFO].strip())
        self.assertEqual({"LowUniqueAlignments": 1}, skipped, "Still counted for the pipeline page")

    def test_appended_to_existing_info(self):
        columns, _ = self._run(self.FILTER_COLUMN, info="SVTYPE=DEL;END=200")
        self.assertEqual(f"SVTYPE=DEL;END=200;{UNDECLARED_FILTERS_INFO}=LowUniqueAlignments",
                         columns[VCFColumns.INFO].strip())

    def test_filter_column_becomes_missing_when_all_undeclared(self):
        columns, _ = self._run("LowUniqueAlignments;base_quality")
        self.assertEqual(".", columns[VCFColumns.FILTER])
        self.assertEqual(f"{UNDECLARED_FILTERS_INFO}=LowUniqueAlignments|base_quality",
                         columns[VCFColumns.INFO].strip())

    def test_declared_filters_untouched(self):
        columns, skipped = self._run("LowQ")
        self.assertEqual("LowQ", columns[VCFColumns.FILTER])
        self.assertEqual(".", columns[VCFColumns.INFO].strip(), "No INFO added when nothing was undeclared")
        self.assertEqual({}, skipped)

    def test_pass_untouched(self):
        columns, _ = self._run("PASS")
        self.assertEqual("PASS", columns[VCFColumns.FILTER])
        self.assertEqual(".", columns[VCFColumns.INFO].strip())


@override_settings(ANNOTATION=_fake_annotation_settings())
class TestVCFCleanAndFilterReferenceSpans(TestCase):
    """ A reference call over a span carries no call and loses its span on import, so it's skipped -
        the same statement the importer already makes about gVCF reference blocks. """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.get_name_or_alias("GRCh37")
        _write_placeholder_fasta(cls.genome_build)

    def _run(self, records) -> tuple[str, dict]:
        """ Returns (written records with header stripped, skipped record counts) """
        vcf_filename = os.path.join(_TEST_DIR, f"{self.id()}.vcf")
        with open(vcf_filename, "w", encoding="utf-8") as f:
            f.write(VCF_HEADER)
            for alt, info in records:
                f.write(f"1\t100000\t.\tN\t{alt}\t.\tPASS\t{info}\n")

        stats_filename = os.path.join(_TEST_DIR, f"{self.id()}.skipped.txt")
        stdout = StringIO()
        with redirect_stdout(stdout):
            call_command("vcf_clean_and_filter", vcf=vcf_filename, genome_build=self.genome_build.name,
                         allow_unsorted=True, skipped_records_stats_file=stats_filename)

        written = "".join(line for line in stdout.getvalue().splitlines(keepends=True)
                          if not line.startswith("#"))
        skipped = {}
        if os.path.exists(stats_filename):
            with open(stats_filename, encoding="utf-8") as f:
                for line in f:
                    name, count = line.rstrip("\n").split("\t")
                    skipped[name] = int(count)
        return written, skipped

    def test_copy_neutral_segment_skipped(self):
        """ cnv.vcf's copy-neutral rows - ALT='.' over a span with no SVTYPE """
        written, skipped = self._run([(".", "END=104714;REFLEN=4715;SEGID=TNFRSF14")])
        self.assertEqual(written, "")
        self.assertEqual(skipped, {REFERENCE_SPAN_SKIP_REASON: 1})

    def test_undetermined_cnv_call_kept(self):
        """ _DragenExonCNV.vcf's 'Undetermined' BRCA2 row - SVTYPE means the caller is describing an
            event rather than a segmentation interval, so 'we looked and could not tell' survives """
        written, skipped = self._run([(".", "SVTYPE=CNV;END=104714;GENE=BRCA2")])
        self.assertEqual(len(written.splitlines()), 1)
        self.assertEqual(skipped, {})

    def test_single_position_reference_record_kept(self):
        """ Reference variants are first class - only a reference call over a *span* is dropped """
        written, skipped = self._run([(".", ".")])
        self.assertEqual(len(written.splitlines()), 1)
        self.assertEqual(skipped, {})

    def test_symbolic_alts_unaffected(self):
        written, skipped = self._run([("<DUP>", "SVTYPE=CNV;END=104714"),
                                      ("<DEL>", "SVTYPE=CNV;END=104714")])
        self.assertEqual(len(written.splitlines()), 2)
        self.assertEqual(skipped, {})

    def test_symbolic_alt_without_length_skipped(self):
        """ Without SVLEN or END a symbolic alt has no length - skipped and counted, rather than failing
            the whole import when the record is read (#2981). SVLEN alone or END alone is enough """
        written, skipped = self._run([("<DEL>", "SVTYPE=DEL"),
                                      ("<DUP>", "SVTYPE=DUP;SVLEN=0"),
                                      ("<DEL>", "SVTYPE=DEL;SVLEN=-500"),
                                      ("<DUP>", "SVTYPE=DUP;END=104714")])
        self.assertEqual(len(written.splitlines()), 2)
        self.assertEqual(skipped, {SYMBOLIC_ALT_WITHOUT_LENGTH_SKIP_REASON: 2})

    def test_gvcf_non_ref_alt_kept(self):
        """ <*> and <NON_REF> aren't alts we import - they're dropped after the split, keeping the real alt """
        written, skipped = self._run([("G,<*>", "."), ("G,<NON_REF>", "DP=10")])
        self.assertEqual(len(written.splitlines()), 2)
        self.assertEqual(skipped, {})


@override_settings(ANNOTATION=_fake_annotation_settings())
class TestVCFCleanAndFilterRecordFormatFields(TestCase):
    """ The FORMAT keys the records use, which preprocess binds the VCF's sample fields to (#2833) """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.get_name_or_alias("GRCh37")
        _write_placeholder_fasta(cls.genome_build)

    def test_keys_of_kept_records_only(self):
        header = VCF_HEADER.replace("#CHROM", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM')
        header = header.replace("\tINFO\n", "\tINFO\tFORMAT\tSAMPLE\n")
        vcf_filename = os.path.join(_TEST_DIR, f"{self.id()}.vcf")
        with open(vcf_filename, "w", encoding="utf-8") as f:
            f.write(header)
            f.write("1\t100000\t.\tA\t<CNV>\t.\tPASS\tEND=200000\tFC\t1.29\n")
            f.write("1\t300000\t.\tA\t<CNV>\t.\tPASS\tEND=400000\tFC:SM\t1.3:0.9\n")
            f.write("MT_NOT_A_CONTIG\t100\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\n")  # Skipped, so its GT doesn't count

        record_format_fields_file = os.path.join(_TEST_DIR, f"{self.id()}.format_fields.txt")
        with redirect_stdout(StringIO()):
            call_command("vcf_clean_and_filter", vcf=vcf_filename, genome_build=self.genome_build.name,
                         allow_unsorted=True, record_format_fields_file=record_format_fields_file)
        with open(record_format_fields_file, encoding="utf-8") as f:
            self.assertEqual(f.read().splitlines(), ["FC", "SM"])


@override_settings(ANNOTATION=_fake_annotation_settings_grch38())
class TestVCFCleanAndFilterDragenPloidy(TestCase):
    """ A DRAGEN ploidy VCF (#2908): the euploid chromosomes are reference spans, the aneuploid one a <DUP> """

    def test_every_whole_chromosome_record_kept(self):
        """ #2915 - a euploid chromosome's reference span is kept, where any other span is skipped """
        genome_build = GenomeBuild.grch38()
        _write_placeholder_fasta_grch38(genome_build)
        vcf_filename = os.path.join(settings.BASE_DIR, "upload", "test_data", "vcf", "dragen_ploidy",
                                    "trisomy21.ploidy.vcf")
        stats_filename = os.path.join(_TEST_DIR, f"{self.id()}.skipped.txt")
        stdout = StringIO()
        with redirect_stdout(stdout):
            call_command("vcf_clean_and_filter", vcf=vcf_filename, genome_build=genome_build.name,
                         skipped_records_stats_file=stats_filename)
        records = [line.split("\t") for line in stdout.getvalue().splitlines() if not line.startswith("#")]
        alts = {r[0]: r[4] for r in records}
        self.assertEqual(24, len(alts))
        self.assertEqual("<DUP>", alts.pop("NC_000021.9"))
        self.assertEqual({"."}, set(alts.values()))
        self.assertFalse(os.path.exists(stats_filename))
