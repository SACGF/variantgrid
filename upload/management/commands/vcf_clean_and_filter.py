"""
Uploaded VCFs are first passed through this command to fix things that will cause bcftools to die (eg bad contigs)

It also fails the import early on unsorted VCFs, which would otherwise only be noticed by 'bcftools index'
several pipeline stages later. When '--unsorted-marker-file' is given, the reason is written there before
failing, so the caller can tell an unsorted VCF apart from any other failure and retry through 'bcftools sort'
(pass '--allow-unsorted' on that second pass).

It writes the FORMAT keys the records it keeps actually use ('--record-format-fields-file'), as a header can
declare ones no record carries - @see upload.vcf.vcf_import.clear_format_fields_not_in_records

We also rename chromosomes to the RefSeq contig IDs used in our fasta file

We don't use "bcftools annotate --rename-chrs" to do this as it fails if contigs are not defined in the header
Which we unfortunately see sometimes.

"""
import re
import sys
from collections import Counter
from typing import Optional

from django.conf import settings
from django.core.management.base import BaseCommand, CommandError

from library.genomics.vcf_enums import (
    UNDECLARED_FILTERS_INFO,
    UNDECLARED_FILTERS_SEPARATOR,
    VCFColumns,
)
from snpdb.models import Cytoband, GenomeBuild, GenomeFasta
from snpdb.vcf_utils import (
    UnsortedVCFError,
    VCFSortChecker,
    parse_vcf_info_column,
    vcf_header_filter_ids,
)
from snpdb.whole_chromosome_variants import is_whole_chromosome_span

REFERENCE_SPAN_SKIP_REASON = "reference call over a span (ALT='.' with END)"
SYMBOLIC_ALT_WITHOUT_LENGTH_SKIP_REASON = "symbolic ALT with neither SVLEN nor END"


class Command(BaseCommand):
    category = "maintenance"

    def add_arguments(self, parser):
        parser.add_argument('--vcf', help='VCF file, default: - (stdin)', default="-")
        parser.add_argument('--replace-header', help='VCF header file', required=False)
        parser.add_argument('--genome-build', help='GenomeBuild name', required=True)
        parser.add_argument('--skipped-contigs-stats-file', help='File name')
        parser.add_argument('--skipped-records-stats-file', help='File name')
        parser.add_argument('--skipped-filters-stats-file', help='File name')
        parser.add_argument('--record-format-fields-file', help='Write the FORMAT keys records use here, one per line')
        parser.add_argument('--unsorted-marker-file', help='Write reason here if VCF is unsorted')
        parser.add_argument('--allow-unsorted', action='store_true', help='Skip the sorted check')

    @staticmethod
    def _write_header(vcf_header_lines: list[str]):
        for header_line in vcf_header_lines:
            sys.stdout.write(header_line)

    def handle(self, *args, **options):
        QUICK_ACCEPT_FILTERS = {".", "PASS"}
        vcf_filename = options["vcf"]
        build_name = options["genome_build"]
        replace_header = options["replace_header"]
        skipped_contigs_stats_file = options.get("skipped_contigs_stats_file")
        skipped_records_stats_file = options.get("skipped_records_stats_file")
        skipped_filters_stats_file = options.get("skipped_filters_stats_file")
        record_format_fields_file = options.get("record_format_fields_file")
        unsorted_marker_file = options.get("unsorted_marker_file")
        allow_unsorted = options.get("allow_unsorted")

        genome_build = GenomeBuild.get_name_or_alias(build_name)
        genome_fasta = GenomeFasta.get_for_genome_build(genome_build)
        chrom_to_contig_id = genome_build.get_chrom_contig_id_mappings(standard_contigs_only=True)
        contig_lengths = {contig_id: int(length) for contig_id, length in genome_build.contigs.values_list("pk", "length")}
        contig_to_fasta_names = genome_fasta.get_contig_id_to_name_mappings()
        whole_chromosome_spans = {contig.pk: Cytoband.get_whole_chromosome_span(genome_build, contig)
                                  for contig in genome_build.contigs.filter(pk__in=chrom_to_contig_id.values())}

        if vcf_filename == '-':
            f = sys.stdin
        else:
            f = open(vcf_filename)

        skipped_contigs = Counter()
        skipped_records = Counter()
        skipped_filters = Counter()
        record_format_columns = set()  # Whole FORMAT column - a caller writes very few distinct ones

        ref_standard_bases_pattern = re.compile(r"[GATCN]")  # Reference can be N (and FreeBayes often writes these)

        skip_patterns = {}
        if skip_regex := getattr(settings, "VCF_IMPORT_SKIP_RECORD_REGEX", {}):
            for name, regex in skip_regex.items():
                skip_patterns[name] = re.compile(regex)

        vcf_header_lines = []
        if replace_header:
            with open(replace_header) as rh_f:
                vcf_header_lines = rh_f.readlines()

        first_non_header_line = True
        defined_filters = None
        sort_checker = None if allow_unsorted else VCFSortChecker()
        for line_number, line in enumerate(f, start=1):
            if line[0] == '#':
                if not replace_header:
                    vcf_header_lines.append(line)
            else:
                if first_non_header_line:
                    self._write_header(vcf_header_lines)
                    defined_filters = self._get_defined_vcf_filters(vcf_header_lines)
                    first_non_header_line = False

                columns = line.split("\t")
                chrom = columns[VCFColumns.CHROM]
                fasta_chrom = None
                if contig_id := chrom_to_contig_id.get(chrom):
                    valid_position = False
                    try:
                        position = int(columns[VCFColumns.POS])
                        length = contig_lengths[contig_id]
                        valid_position = 0 < position < length
                    except ValueError:
                        pass
                    if not valid_position:
                        skipped_records["position out of range"] += 1
                        continue
                    fasta_chrom = contig_to_fasta_names.get(contig_id)

                if not fasta_chrom:
                    if skipped_contigs_stats_file:
                        skipped_contigs[chrom] += 1
                    continue
                columns[VCFColumns.CHROM] = fasta_chrom

                if skip_patterns:
                    if skip_reason := self._check_skip_line(skip_patterns, line):
                        skipped_records[skip_reason] += 1
                        continue

                if (end := self._reference_span_end(columns)) is not None:
                    # A euploid chromosome from a ploidy caller is kept - @see snpdb.whole_chromosome_variants
                    if not is_whole_chromosome_span(position, end, whole_chromosome_spans.get(contig_id)):
                        skipped_records[REFERENCE_SPAN_SKIP_REASON] += 1
                        continue

                if self._symbolic_alt_without_length(columns):
                    skipped_records[SYMBOLIC_ALT_WITHOUT_LENGTH_SKIP_REASON] += 1
                    continue

                # Check ref bases are ok
                # Alts are checked in 'vcf_remove_non_standard_alts', which happens after split multi-allelic
                ref = columns[VCFColumns.REF]
                if ref_standard_bases_pattern.sub("", ref):
                    if ref.startswith("<") and ref.endswith(">"):
                        skip_reason = f"REF = {ref}"
                    else:
                        skip_reason = "non-standard bases in REF sequence"
                    skipped_records[skip_reason] += 1
                    continue

                # Move filters not in the header into INFO. They can't stay in the FILTER column -
                # bcftools norm dies on an undeclared FILTER rather than warning - but dropping them
                # loses real calls, so the record carries them past norm and the genotype processor
                # puts them back via _add_undeclared_filter_code
                filter_column = columns[VCFColumns.FILTER]
                if filter_column not in QUICK_ACCEPT_FILTERS:
                    cleaned_filters = []
                    undeclared_filters = []
                    for fc in filter_column.split(";"):
                        if fc in defined_filters:
                            cleaned_filters.append(fc)
                        else:
                            undeclared_filters.append(fc)
                            skipped_filters[fc] += 1

                    columns[VCFColumns.FILTER] = ";".join(cleaned_filters) if cleaned_filters else "."
                    if undeclared_filters:
                        columns[VCFColumns.INFO] = self._add_undeclared_filters_info(
                            columns[VCFColumns.INFO], undeclared_filters)

                # Only the records we write need to be sorted - skipped ones can't break the downstream index
                if sort_checker:
                    try:
                        sort_checker.check(contig_id, position, chrom, line_number)
                    except UnsortedVCFError as e:
                        reason = f"VCF is not sorted. {e}"
                        self._write_unsorted_marker(unsorted_marker_file, reason)
                        raise CommandError(reason) from e

                if len(columns) > VCFColumns.FORMAT:
                    record_format_columns.add(columns[VCFColumns.FORMAT])
                sys.stdout.write("\t".join(columns))

        if first_non_header_line:
            # Handle case where there were no records at all - still need to write header
            self._write_header(vcf_header_lines)

        self._write_skip_counts(skipped_contigs, skipped_contigs_stats_file)
        self._write_skip_counts(skipped_records, skipped_records_stats_file)
        self._write_skip_counts(skipped_filters, skipped_filters_stats_file)
        self._write_record_format_fields(record_format_columns, record_format_fields_file)

    @staticmethod
    def _add_undeclared_filters_info(info_column: str, undeclared_filters: list[str]) -> str:
        # INFO is the last column when a VCF has no samples, so it can be carrying the line's newline
        info, newline, _ = info_column.partition("\n")
        value = f"{UNDECLARED_FILTERS_INFO}={UNDECLARED_FILTERS_SEPARATOR.join(undeclared_filters)}"
        if info not in (".", ""):
            value = f"{info};{value}"
        return value + newline

    @staticmethod
    def _reference_span_end(columns: list[str]) -> Optional[int]:
        """ END of a reference call over a span, else None. A span is a no-call region, not a variant - the same
            statement we already make about gVCF reference blocks - so is skipped unless it is a whole chromosome.
            This is 406 of 500 records in a real TSO 500 cnv.vcf.

            SVTYPE present means the caller is describing an event rather than a segmentation interval
            (e.g. an 'Undetermined' per-gene CNV call), so those are kept. A reference record at a single
            position - no END - is a normal reference variant and also kept. """

        if columns[VCFColumns.ALT] != ".":
            return None
        info = parse_vcf_info_column(columns[VCFColumns.INFO])
        if "SVTYPE" in info:
            return None
        try:
            return int(info["END"])
        except (KeyError, ValueError):
            return None

    @staticmethod
    def _symbolic_alt_without_length(columns: list[str]) -> bool:
        """ A symbolic alt we import takes its length from SVLEN or END, so without either it isn't a variant.
            Other symbolic alts (gVCF <*> / <NON_REF>) are dropped after the multi-allelic split, keeping the
            record's real alts, so they're left alone here """
        alts = columns[VCFColumns.ALT].split(",")
        if not any(alt in settings.VARIANT_SYMBOLIC_ALT_VALID_TYPES for alt in alts):
            return False
        info = parse_vcf_info_column(columns[VCFColumns.INFO].rstrip("\n"))
        # SVLEN=0 reads as absent, as vcf_get_ref_alt_svlen_and_modification does
        return info.get("SVLEN") in (None, "", ".", "0") and info.get("END") in (None, "", ".")

    @staticmethod
    def _get_defined_vcf_filters(vcf_header_lines) -> set:
        return {"PASS"} | vcf_header_filter_ids(vcf_header_lines)

    @staticmethod
    def _write_unsorted_marker(filename, reason: str):
        if filename:
            with open(filename, "w") as f:
                f.write(reason + "\n")

    @staticmethod
    def _write_skip_counts(counts, filename):
        if counts and filename:
            with open(filename, "w") as f:
                for name, count in counts.items():
                    f.write('%s\t%d\n' % (name, count))

    @staticmethod
    def _write_record_format_fields(record_format_columns: set[str], filename):
        if filename:
            fields = {field for column in record_format_columns for field in column.rstrip("\n").split(":")}
            fields.discard(".")
            with open(filename, "w") as f:
                for field in sorted(fields):
                    f.write(field + "\n")

    @staticmethod
    def _check_skip_line(skip_patterns: dict, line: str):
        for name, pattern in skip_patterns.items():
            if pattern.findall(line):
                return name
        return None
