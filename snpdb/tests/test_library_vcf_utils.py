import operator
import tempfile

import cyvcf2
from django.conf import settings
from django.test import TestCase, override_settings

from snpdb.models import GenomeBuild, Sequence, VariantCoordinate
from snpdb.vcf_utils import (
    vcf_get_ref_alt_svlen_and_modification,
    vcf_to_variant_coordinates_and_records,
    write_vcf_from_variant_coordinates,
)
from upload.models import ModifiedImportedVariant


def _read_variant_coordinates(filename) -> list[tuple[VariantCoordinate, str]]:
    """ Read (VariantCoordinate, id) tuples from a VCF, deriving svlen for symbolic alts.
        id is None when the VCF ID column is '.' """
    records = []
    for v in cyvcf2.Reader(filename):
        svlen = v.INFO.get("SVLEN")
        if isinstance(svlen, tuple):  # SVLEN declared Number=. comes back as a tuple
            svlen = svlen[0]
        vc = VariantCoordinate(chrom=v.CHROM, position=v.POS, ref=v.REF, alt=v.ALT[0],
                               svlen=int(svlen) if svlen is not None else None)
        records.append((vc, v.ID))
    return records


class TestVCFUtils(TestCase):
    """ Test for library.utils - Django unit tests are run in apps so this needs to be here """
    def test_write_vcf_no_ids(self):
        variant_coordinates = [
            VariantCoordinate(chrom='1', position=123456, ref='A', alt='T'),
            VariantCoordinate(chrom='1', position=123457, ref='G', alt='T'),
            VariantCoordinate(chrom='2', position=123456, ref='A', alt='T'),
            VariantCoordinate(chrom='3', position=123456, ref='A', alt='T'),
        ]

        with tempfile.NamedTemporaryFile(delete=True) as temp_file:
            write_vcf_from_variant_coordinates(temp_file.name, variant_coordinates)
            out_vc = [vc for vc, _ in vcf_to_variant_coordinates_and_records(temp_file.name)]
            self.assertEqual(variant_coordinates, out_vc)

    def test_write_vcf_with_ids(self):
        variant_coordinates = [
            VariantCoordinate(chrom='1', position=123456, ref='A', alt='T'),
            VariantCoordinate(chrom='1', position=123457, ref='G', alt='T'),
            VariantCoordinate(chrom='2', position=456789, ref='A', alt='T'),
            VariantCoordinate(chrom='3', position=789456, ref='A', alt='T'),
        ]
        vcf_ids = [
            "1_123456",
            "1_123457",
            "2_456789",
            "3_789456",
        ]
        with tempfile.NamedTemporaryFile(delete=True) as temp_file:
            write_vcf_from_variant_coordinates(temp_file.name, variant_coordinates=variant_coordinates, vcf_ids=vcf_ids)
            out_vc_r = vcf_to_variant_coordinates_and_records(temp_file.name)
            for (in_vc, in_id), (out_vc, out_record) in zip(zip(variant_coordinates, vcf_ids), out_vc_r):
                self.assertEqual(in_vc, out_vc)
                self.assertEqual(in_id, out_record.ID)

    def test_write_vcf_with_integer_ids(self):
        variant_coordinates = [
            VariantCoordinate(chrom='1', position=123456, ref='A', alt='T'),
        ]
        vcf_ids = [
            42,
        ]
        with tempfile.NamedTemporaryFile(delete=True) as temp_file:
            write_vcf_from_variant_coordinates(temp_file.name, variant_coordinates=variant_coordinates,
                                               vcf_ids=vcf_ids)
            (out_vc, out_record), = vcf_to_variant_coordinates_and_records(temp_file.name)
            self.assertEqual(out_vc, variant_coordinates[0])
            self.assertEqual(out_record.ID, "42")

    def test_write_vcf_sort_coordinates(self):
        """ Make sure that if you have out of order coordinates they are sorted, and IDs still match """
        variant_coordinates = [
            VariantCoordinate(chrom='1', position=123457, ref='G', alt='T'),
            VariantCoordinate(chrom='1', position=123456, ref='A', alt='T'),
            VariantCoordinate(chrom='3', position=789456, ref='A', alt='T'),
            VariantCoordinate(chrom='2', position=456789, ref='A', alt='T'),
        ]
        vcf_ids = [
            "1_123457",
            "1_123456",
            "3_789456",
            "2_456789",
        ]
        with tempfile.NamedTemporaryFile(delete=True) as temp_file:
            write_vcf_from_variant_coordinates(temp_file.name, variant_coordinates=variant_coordinates, vcf_ids=vcf_ids)
            previous_out_vc = None
            for out_vc, out_record in vcf_to_variant_coordinates_and_records(temp_file.name):
                # Check that IDs match the coordinate
                expected_id = f"{out_vc.chrom}_{out_vc.position}"
                self.assertEqual(expected_id, out_record.ID)

                # Check that they are in order
                if previous_out_vc is not None:
                    self.assertLess(previous_out_vc, out_vc)
                previous_out_vc = out_vc

    def test_write_vcf_has_end(self):
        variant_coordinates = [
            VariantCoordinate(chrom='1', position=123456, ref='A', alt='<DEL>', svlen=5000),
        ]

        with tempfile.NamedTemporaryFile(delete=True) as temp_file:
            write_vcf_from_variant_coordinates(temp_file.name, variant_coordinates)
            out = vcf_to_variant_coordinates_and_records(temp_file.name)
            for in_vc, (_out_vc, out_record) in zip(variant_coordinates, out):
                self.assertEqual(out_record.INFO["END"], in_vc.end)

    def test_vcf_split_multi_get_ref_alt_svlen_and_modification(self):
        filename = "snpdb/tests/test_data/svlen_split_multi_allele.vcf"
        for v in cyvcf2.Reader(filename):
            _ref, _alt, svlen, _modification = vcf_get_ref_alt_svlen_and_modification(GenomeBuild.grch38(), v, old_variant_info=ModifiedImportedVariant.BCFTOOLS_OLD_VARIANT_TAG)
            self.assertTrue(isinstance(svlen, int))

    def _assert_del_svlen(self, alt, svlen):
        if Sequence.allele_is_symbolic(alt):
            self.assertTrue(isinstance(svlen, int))
            if alt == "<DEL>":
                if settings.VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE:
                    self.assertGreater(svlen, 0)
                else:
                    self.assertLess(svlen, 0)

    @override_settings(VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE=False)
    def test_vcf_manta_get_ref_alt_svlen_and_modification(self):
        """ Manta writes a positive SVLEN for a <DEL>: the sign is corrected, and reported as a change to the file """
        filename = "snpdb/tests/test_data/manta.vcf"
        modifications = []
        for v in cyvcf2.Reader(filename):
            _ref, alt, svlen, modification = vcf_get_ref_alt_svlen_and_modification(GenomeBuild.grch38(), v, old_variant_info=ModifiedImportedVariant.BCFTOOLS_OLD_VARIANT_TAG)
            self._assert_del_svlen(alt, svlen)
            if alt == "<DEL>":
                modifications.append(modification)
        self.assertTrue(modifications)
        self.assertTrue(all(modifications))

    @override_settings(VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE=False)
    def test_vcf_no_svlen_del_only_end_get_ref_alt_svlen_and_modification(self):
        """ A <DEL> described by END alone has a deletion's length, and nothing in the file was wrong (#2981) """
        filename = "snpdb/tests/test_data/symbolic_alt_del_no_svlen_only_end.vcf"
        for v in cyvcf2.Reader(filename):
            _ref, alt, svlen, modification = vcf_get_ref_alt_svlen_and_modification(GenomeBuild.grch38(), v, old_variant_info=ModifiedImportedVariant.BCFTOOLS_OLD_VARIANT_TAG)
            self._assert_del_svlen(alt, svlen)
            self.assertEqual(-svlen, v.INFO["END"] - v.POS)
            self.assertIsNone(modification)

    def test_write_vcf_roundtrip(self):
        """ Round-trip real VCFs (a plain indel and Manta symbolic SVs) through
            write_vcf_from_variant_coordinates: read the records, write them back, and confirm
            the re-read coordinates/ids match. Safety net for the issue #1068 consolidation. """
        for filename in ["upload/test_data/vcf/indel_GRCh37.vcf",
                         "upload/test_data/vcf/symbolic_alt/manta.vcf"]:
            with self.subTest(filename=filename):
                source = _read_variant_coordinates(filename)
                variant_coordinates = [vc for vc, _ in source]
                vcf_ids = [vid if vid is not None else "." for _, vid in source]
                with tempfile.NamedTemporaryFile(mode="wt", suffix=".vcf", delete=True) as temp_file:
                    write_vcf_from_variant_coordinates(temp_file.name,
                                                       variant_coordinates=variant_coordinates, vcf_ids=vcf_ids)
                    written = _read_variant_coordinates(temp_file.name)
                # the writer sorts by coordinate, so compare against the sorted source
                self.assertEqual(sorted(source, key=operator.itemgetter(0)), written)
