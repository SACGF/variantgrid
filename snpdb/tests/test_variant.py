from bioutils.sequences import reverse_complement
from django.conf import settings
from django.test import SimpleTestCase, TestCase, override_settings

from annotation.fake_data import get_fake_annotation_version
from library.genomics.vcf_enums import VCFSymbolicAllele
from snpdb.enums import AlleleOrigin
from snpdb.models import GenomeBuild, Variant, VariantAllele, VariantCoordinate
from snpdb.models.models_variant import HGVS_TOO_LONG_MESSAGE
from snpdb.tests.utils.vcf_testing_utils import create_mock_allele, slowly_create_test_variant
from snpdb.variant_filters import GENE_LEVEL_VARIANT_TYPES, get_all_variant_types


class VariantTestCase(TestCase):

    @classmethod
    def setUpTestData(cls):
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        cls.variant = slowly_create_test_variant("3", 128198980, 'A', 'T', cls.grch37)
        cls.ref_variant = slowly_create_test_variant("3", 128198980, 'A', 'A', cls.grch37)
        cls.deletion_variant = slowly_create_test_variant("3", 128198990, 'GAG', 'G', cls.grch37)
        cls.insertion_variant = slowly_create_test_variant("3", 128198995, 'G', 'GAG', cls.grch37)

        cls.contig_1 = cls.grch37.contigs.get(name="1")

        # GRCh37 Babelfish (as_internal_symbolic dup detection) takes its patch name from the annotation version
        get_fake_annotation_version(cls.grch37)

    def test_variant_string(self):
        variant_string = "3:128198980 A>T"
        v = Variant.get_from_string(variant_string, self.grch37)
        self.assertEqual(self.variant, v)

    def test_variant_coordinate(self):
        vc = self.variant.coordinate
        v = Variant.get_from_variant_coordinate(vc, self.grch37)
        self.assertEqual(self.variant, v)

    def test_preview_abbreviates_long_alt(self):
        long_alt = "G" + "ACGT" * 6
        long_insertion = slowly_create_test_variant("3", 128199100, 'G', long_alt, self.grch37)
        preview = long_insertion.preview
        self.assertEqual(preview.identifier, "3:128199100 G>GAC...CGT")
        self.assertEqual(preview.identifier_tooltip, f"3:128199100 G>{long_alt}")
        self.assertIsNone(self.insertion_variant.preview.identifier_tooltip)

    def test_ref_variant_coordinate_explicit(self):
        vc_explicit = self.ref_variant.coordinate.as_external_explicit(self.grch37)
        self.assertEqual(vc_explicit.ref, vc_explicit.alt)

    def test_ref_variant_coordinate_internal(self):
        vc_symbolic = self.ref_variant.coordinate.as_internal_symbolic(self.grch37)
        self.assertEqual(vc_symbolic.alt, Variant.REFERENCE_ALT)

    def _test_internal_to_external_and_back(self, variant_coordinate, genome_build):
        internal = variant_coordinate.as_internal_symbolic(genome_build)
        external = variant_coordinate.as_external_explicit(genome_build)
        internal2 = external.as_internal_symbolic(genome_build)
        self.assertEqual(internal, internal2, msg="internal->external->internal")

        external2 = internal2.as_external_explicit(genome_build)
        self.assertEqual(external, external2, msg="external->internal->external")

    def _test_to_and_from_string(self, variant_coordinate, genome_build):
        variant_string = str(variant_coordinate)
        new_vc = VariantCoordinate.from_string(variant_string, genome_build)
        self.assertEqual(variant_coordinate, new_vc, msg="to/from string")

    def _test_coordinate_conversion(self, variant_coordinate, genome_build):
        self._test_internal_to_external_and_back(variant_coordinate, genome_build)
        self._test_to_and_from_string(variant_coordinate, genome_build)

    def test_internal_representation_ref(self):
        vc_ref = VariantCoordinate(chrom='21', position=47532744, ref='T', alt='T')
        vc_internal = vc_ref.as_internal_canonical_form(self.grch37)
        self.assertEqual(vc_internal.alt, Variant.REFERENCE_ALT)

    def test_del(self):
        vc = VariantCoordinate(chrom='21', position=47532744, ref='T', alt='<DEL>', svlen=-1224)
        self._test_coordinate_conversion(vc, self.grch37)

        vc2 = VariantCoordinate(chrom='7', position=23000505, ref='C', alt='<DEL>', svlen=-4084)
        self._test_coordinate_conversion(vc2, self.grch37)

    def test_dup(self):
        vc = VariantCoordinate(chrom='1', position=1000000, ref='T', alt='<DUP>', svlen=1000)
        self._test_coordinate_conversion(vc, self.grch37)

        vc2 = VariantCoordinate(chrom='7', position=41200841, ref='C', alt='<DUP>', svlen=2646)
        self._test_coordinate_conversion(vc2, self.grch37)

    def test_inv(self):
        vc = VariantCoordinate(chrom='10', position=89714001, ref='A', alt='<INV>', svlen=9549)
        self._test_coordinate_conversion(vc, self.grch37)

        vc = VariantCoordinate(chrom='1', position=100000, ref='C', alt='<INV>', svlen=1000)
        self._test_coordinate_conversion(vc, self.grch37)

    def test_multi_variant(self):
        ref = 'AACCGGTT'
        long_alt = "GATTACA" * 200  # 1.4kb
        vc = VariantCoordinate(chrom='10', position=89714001, ref=ref, alt=long_alt)
        vc_s = vc.as_internal_symbolic(self.grch37)
        # This is not symbolic, it's a multi-alt
        self.assertEqual(vc.ref, vc_s.ref)
        self.assertEqual(vc.alt, vc_s.alt)

    def test_delins(self):
        # clinvar variation 869248
        ref = 'AATATTTATATGCAGAGATATTGCTATTGCCTTAACCCAGAAATTATCACTGTTATTCTTTAGAATGGTGCAAAGAGGCATGATACATTGTATCATTATTGCCCTGAAAGAAAGAGATTAGGGAAAGTATTAGAAATAAGATAAACAAAAAAGTATATTAAAAGAAGAAAGCATTTTTTAAAATTACAAATGCAAAATTACCCTGATTTGGTCAATATGTGTACACATATTAAAACATTACACTTTAACCCATAAATATGTATAATGATTATGTATCAATTAAAAATAAAAGAAAATAAAGTAGGGAGATTATGAATATGCAAATAAGCACACATATATTCCAAATAGTAATGTACTAGGCAGACTGTGTAAAGTTTTTTTTTAAGTTACTTAATGTATCTCAGAGATATTTCCTTTTGTTATACACAATGTTAAGGCATTAAGTATAATAGTAAAAATTGCGGAGAAGAAAAAAAAAGAAAGCAAGAATTAAACAAAAGAAAACAATTGTTATGAACAGCAAATAAAAGAAACTAAAACGATCCTGAGACTTCCACACTGATGCAATCATTCGTCTGTTTCCCATTCTAAACTGTACCCTGTTACTTATCCCCTTCCTATGACATGAACTTAACCATAGAAAAGAAGGGGAAAGAAAACATCAAGCGTCCCATAGACTCACCCTGAAGTTCTCAGGATCCACGTGCAGCTTGTCACAGTGCAGCTCACTCAGTGTGGCAAAGGTGCCCTTGAGGTTGTCCAGGTGAGCCAGGCCATCACTAAAGGCACCGAGCACTTTCTTGCCATGAGCCTTCACCTTAGGGTTGCCCATAACAGCATCAGGAGTGGACAGATCCCCAAAGGACTCAAAGAACCTCTGGGTCCAAGGGTAGACCACCAGCAGCCTAAGGGTGGGAAAATAGACCAATAGGCAGAGAGAGTCAGTGCCTATCAGAAACCCAAGAGTCTTCTCTGTCTCCACATGCCCAGTTTCTATTGGTCTCCTTAAACCTGTCTTGTAACCTTGATACCAACCTGCCCAGGGCCTCACCACCAACTTCATCCACGTTCACCTTGCCCCACAGGGCAGTAACGGCAGACTTCTCCTCAGGAGTCAGATGCACCATGGTGTCTGTTTGAGGTTGCTAGTGAACACAGTTGTGTCAGAAGCAAATGTAAGCAATAGATGGCTCTGCCCTGACTTTTATGCCCAGCCCTGGCTCCTGCCCTCCCTGCTCCTGGGAGTAGATTGGCCAACCCTAGGGTGTGGCTCCACAGGGTGAGGTCTAAGTGATGACAGCCGTACCTGTCCTTGGCTCTTCTGGCACTGGCTTAGGAGTTGGACTTCAAACCCTCAGCCCTCCCTCTAAGATATATCTCTTGGCCCCATACCATCAGTACAAATTGCTACTAAAAACATCCTCCTTTGCAAGTGTATTTACGTAATATTTGGAATCACAGCTTGGTAAGCATATTGAAGATCGTTTTCCCAATTTTCTTATTACACAAATAAGAAG'
        vc = VariantCoordinate(chrom="11", position=5247125, ref=ref, alt="T")
        self._test_coordinate_conversion(vc, self.grch37)

    @override_settings(VARIANT_SYMBOLIC_ALT_SIZE=1000)  # The dup below is a real one of 999 bases
    def test_dup_threshold_matches_canonical_form(self):
        """ A dup of VARIANT_SYMBOLIC_ALT_SIZE - 1 bases is stored explicit (canonical form), so as_internal_symbolic
            - which Variant.qs_from_variant_coordinate looks up with - must leave it explicit too """
        alt = 'AGACAGAGTCTCGCTCTGTCGCCCAGGCTGGAGTGCAGTGCACAATCTTGGCTCACTGCAAGCTCCGCCTCCCAGGTTCACACCATTCTCCTGCCTCAGCCTCCCGAGTAGCCGGGACTACAGGCGCCCACCACCACGCCCAGCTAATTTTTTGTATTTTTAGTAGAGACGGGGTTTCACCATGTTAGTTAGCCAGGATGGTCTCGATCTCCTGACCTCGTGATCCACCCACCTCGGCCTCCCAAAGCACTGGGATTACAGGCATGAGCCACCGCGCCGAGCCCCAAGACCTTTCTTTATTACCAGGGCTTCCACAGACCTGACACATGGTAGTTCCTCAATAAATAATTGCAGAATTACTGAAAAATTTTACTGTTAACTTAGGCAGTGGTAAAACCATTGTTTGGTAGCTCAGAACTCAGCAAGTAAATAGCAACATTTGCTGGAAGAACAGATAGTTTTTCAAATCCAATTCAAGGACTGGGTATGGTGGCTCATGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCAGGCGTATCCAGGAGTTCGAGACTAGCCTGACCAACATGGTGAAACTCCGTCTCTACTAAAAATACAAAATTAGCCAGGTGTGGTGGTGGGCACCTGTAATCTCAGCTACTTGGGAGGCTGAGGCAGGAGAATCGCTTGAACCTGGTAGGCGGAGGTTGTAGTGAGCTGAGATTGTGCCATTGCTCTCCAGCCTGGGAAACAAGAGCAAAACTCCGTCTCAAAAAAAAAAAAAATCCAATTCAAATGATTATGGAAGTAGTGGAGAAATAAACAGGAAAATGATAAATAATTAAGATAATATATAATATGGCTATATTTTAATCTATTGTTGATATGATTTTCTCTTTTCCCCTTGGGATTAGTATCTATCTCTCTACTGGATATTAATTTGTTATATTTTCTCATTAGAGCAAGTTACTCAGATGGAAAACTGAAAGCCCCTCCTAAACCATGTGCTGGCAATCAAGG'
        self.assertEqual(len(alt) - 1, settings.VARIANT_SYMBOLIC_ALT_SIZE - 1)  # If this fails, the test below won't work
        vc = VariantCoordinate(chrom='3', position=37047542, ref='A', alt=alt)
        self.assertEqual(vc, vc.as_internal_symbolic(self.grch37))
        self.assertEqual(vc, vc.as_internal_canonical_form(self.grch37))

        next_base = self.grch37.genome_fasta.fasta['3'][37047542 + len(alt) - 1:37047542 + len(alt)].upper()
        vc_one_longer = VariantCoordinate(chrom='3', position=37047542, ref='A', alt=alt + next_base)
        self.assertEqual(VCFSymbolicAllele.DUP, vc_one_longer.as_internal_symbolic(self.grch37).alt)

    def test_insertion_longer_than_its_position_stays_explicit(self):
        """ The dup check looks for a copy preceding the insertion - there is no room for one this close to the
            start of the contig, and the FASTA must not be asked for a negative start (davmlaw/dave-admin#247) """
        alt = 'T' + 'ACGT' * 2_600  # Longer than position
        vc = VariantCoordinate(chrom='1', position=10_001, ref='T', alt=alt)
        self.assertEqual(vc, vc.as_internal_canonical_form(self.grch37))

    def test_short_symbolic_alt(self):
        vc = VariantCoordinate(chrom='3', position=37047542, ref='A', alt="<DUP>",
                               svlen=settings.VARIANT_SYMBOLIC_ALT_SIZE-1)
        vc = vc.as_internal_canonical_form(self.grch37)
        self.assertIsNone(vc.svlen)

    def test_inv_at_exactly_symbolic_alt_size_stays_explicit(self):
        # INV intentionally uses strictly > (not >=) so an inversion of exactly
        # VARIANT_SYMBOLIC_ALT_SIZE stays as an explicit sequence.  Changing
        # the threshold would require re-checking/converting existing INV records.
        # "AC" repeats have reverse complement "GT" repeats — non-palindromic.
        size = settings.VARIANT_SYMBOLIC_ALT_SIZE
        ref = ("AC" * (size // 2 + 1))[:size]
        vc = VariantCoordinate(chrom="1", position=1_000_000, ref=ref, alt=reverse_complement(ref))
        vc_s = vc.as_internal_symbolic(self.grch37)
        self.assertNotEqual(vc_s.alt, VCFSymbolicAllele.INV,
            "INV threshold was deliberately left as strictly > (not >=). If you changed it to >=, "
            "existing production databases may contain explicit INV sequences of exactly "
            f"VARIANT_SYMBOLIC_ALT_SIZE={size} bp that will no longer round-trip correctly. "
            "You must write a migration to convert those records to <INV> symbolic form before "
            "changing this threshold.")

    def test_inv_above_symbolic_alt_size_becomes_symbolic(self):
        size = settings.VARIANT_SYMBOLIC_ALT_SIZE + 1
        ref = ("AC" * (size // 2 + 1))[:size]
        vc = VariantCoordinate(chrom="1", position=1_000_000, ref=ref, alt=reverse_complement(ref))
        vc_s = vc.as_internal_symbolic(self.grch37)
        self.assertEqual(vc_s.alt, VCFSymbolicAllele.INV)

    def test_as_internal_canonical_form(self):
        # test for issue #1214 - however we get there, it should end up the same
        vc_symbolic = VariantCoordinate(chrom='1', position=1000000, ref='T', alt='<DUP>', svlen=999)
        vc_explicit = vc_symbolic.as_external_explicit(self.grch37)

        vc_from_symbolic = vc_symbolic.as_internal_canonical_form(self.grch37)
        vc_from_explicit = vc_explicit.as_internal_canonical_form(self.grch37)
        self.assertEqual(vc_from_symbolic, vc_from_explicit)

    def test_vcf_coordinate_round_trip(self):
        """ <INV> gains the VCF padding base and '=' becomes '.' - and both come back """
        vc_inv = VariantCoordinate(chrom='10', position=89714001, ref='A', alt='<INV>', svlen=9549)
        vcf_inv = vc_inv.as_vcf_coordinate(self.grch37)
        self.assertEqual((89714000, vc_inv.end), (vcf_inv.position, vcf_inv.end))

        vc_ref = VariantCoordinate(chrom='3', position=128198980, ref='A', alt=Variant.REFERENCE_ALT)
        self.assertEqual('.', vc_ref.as_vcf_coordinate(self.grch37).alt)

        for vc in (vc_inv, vc_ref,
                   VariantCoordinate(chrom='21', position=47532744, ref='T', alt='<DEL>', svlen=-1224),
                   VariantCoordinate(chrom='7', position=41200841, ref='C', alt='<DUP>', svlen=2646)):
            self.assertEqual(vc, VariantCoordinate.from_vcf_coordinate(vc.as_vcf_coordinate(self.grch37), self.grch37))

    @override_settings(VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE=True)
    def test_vcf_coordinate_del_svlen_always_positive(self):
        vc = VariantCoordinate(chrom='21', position=47532744, ref='T', alt='<DEL>', svlen=1224)
        self.assertEqual(vc, VariantCoordinate.from_vcf_coordinate(vc.as_vcf_coordinate(self.grch37), self.grch37))

    def test_vcf_coordinate_inv_at_exactly_symbolic_alt_size_is_explicit(self):
        size = settings.VARIANT_SYMBOLIC_ALT_SIZE
        vc_inv = VariantCoordinate(chrom='1', position=1_000_000, ref='N', alt='<INV>', svlen=size - 1)
        vc = VariantCoordinate.from_vcf_coordinate(vc_inv.as_vcf_coordinate(self.grch37), self.grch37)
        self.assertEqual(vc_inv.as_external_explicit(self.grch37), vc)

    def test_cnv_has_no_vcf_coordinate(self):
        vc_cnv = VariantCoordinate(chrom='1', position=1000000, ref='T', alt=VCFSymbolicAllele.CNV, svlen=5000)
        with self.assertRaises(ValueError):
            vc_cnv.as_vcf_coordinate(self.grch37)

    def test_insertion_copying_preceding_bases_is_dup_of_them(self):
        """ The inserted sequence duplicates the bases before the insertion point, not after it """
        position = 128200125
        length = settings.VARIANT_SYMBOLIC_ALT_SIZE
        contig_sequence = self.grch37.genome_fasta.fasta['3']
        ref = contig_sequence[position - 1:position].upper()
        vc = VariantCoordinate(chrom='3', position=position, ref=ref,
                               alt=ref + contig_sequence[position - length:position].upper())
        vc_s = vc.as_internal_symbolic(self.grch37)
        self.assertEqual(('<DUP>', position - length, length), (vc_s.alt, vc_s.position, vc_s.svlen))

    def test_cnv_cannot_be_made_explicit(self):
        """ <CNV> is a copy-number-variable region with no unambiguous explicit ref/alt expansion -
            as_external_explicit() must keep its contract and raise rather than return symbolic """
        vc_cnv = VariantCoordinate(chrom='1', position=1000000, ref='T', alt=VCFSymbolicAllele.CNV, svlen=5000)
        self.assertFalse(vc_cnv.can_be_made_explicit)
        with self.assertRaises(ValueError):
            vc_cnv.as_external_explicit(self.grch37)

        vc_dup = VariantCoordinate(chrom='1', position=1000000, ref='T', alt=VCFSymbolicAllele.DUP, svlen=999)
        self.assertTrue(vc_dup.can_be_made_explicit)

    def test_hgvs_skip_reason(self):
        """ No HGVS for an alt HGVS can't write, or for explicit sequence over the limit - a symbolic
            del/dup/inv is HGVS from its coordinates, whatever its size """
        max_length = 10
        vc_cnv = VariantCoordinate(chrom='1', position=1000000, ref='T', alt=VCFSymbolicAllele.CNV, svlen=5)
        self.assertIsNotNone(vc_cnv.hgvs_skip_reason(max_length))

        vc_long_explicit = VariantCoordinate(chrom='1', position=1000000, ref='T', alt='T' + 'A' * max_length)
        self.assertEqual(HGVS_TOO_LONG_MESSAGE, vc_long_explicit.hgvs_skip_reason(max_length))

        vc_long_del = VariantCoordinate(chrom='1', position=1000000, ref='T', alt=VCFSymbolicAllele.DEL,
                                        svlen=-100 * max_length)
        self.assertIsNone(vc_long_del.hgvs_skip_reason(max_length))

        vc_snv = VariantCoordinate(chrom='1', position=1000000, ref='T', alt='A')
        self.assertIsNone(vc_snv.hgvs_skip_reason(max_length))

    def test_cnv_canonical_form_stays_symbolic(self):
        """ Even a small <CNV> (below VARIANT_SYMBOLIC_ALT_SIZE) has no explicit form, so the
            canonical form must stay symbolic rather than raising """
        vc_cnv = VariantCoordinate(chrom='1', position=1000000, ref='T', alt=VCFSymbolicAllele.CNV, svlen=10)
        vc_canonical = vc_cnv.as_internal_canonical_form(self.grch37)
        self.assertEqual(vc_canonical.alt, VCFSymbolicAllele.CNV)

    def test_is_deletion(self):
        """ Issue #1449 BUG 1 - len(self.locus.ref) was missing .seq, causing TypeError """
        self.assertTrue(self.deletion_variant.is_deletion)
        self.assertFalse(self.insertion_variant.is_deletion)
        self.assertFalse(self.variant.is_deletion)

    def test_is_insertion(self):
        self.assertTrue(self.insertion_variant.is_insertion)
        self.assertFalse(self.deletion_variant.is_insertion)
        self.assertFalse(self.variant.is_insertion)

    def test_clingen_allele_size(self):
        """ Issue #1449 BUG 2 - len(self.locus.ref) + len(self.alt) were missing .seq, causing TypeError """
        self.assertEqual(self.deletion_variant._clingen_allele_size, len('GAG') + len('G'))
        self.assertEqual(self.insertion_variant._clingen_allele_size, len('G') + len('GAG'))
        self.assertEqual(self.variant._clingen_allele_size, len('A') + len('T'))

    def test_can_have_c_hgvs(self):
        """ Issue #1449 BUG 3 - operator precedence caused TypeError for reference variants (svlen=None, can_have_annotation=False) """
        self.assertTrue(self.variant.can_have_c_hgvs)
        self.assertFalse(self.ref_variant.can_have_c_hgvs)

    def test_symbolic_from_string(self):
        variant_string_lower = "1:10000-50000 <del>"  # Written with lower case
        vc_lower = VariantCoordinate.from_string(variant_string_lower, self.grch37)
        vc_upper = VariantCoordinate.from_string(variant_string_lower.upper(), self.grch37)
        self.assertEqual(vc_lower, vc_upper, msg="symbolic from string case insensitive")

    # Variant.validate() — position boundary checks

    def test_validate_last_base_of_contig_is_valid(self):
        # Regression: validate() used `position < contig.length` (strict), rejecting the last base.
        last_base = self.contig_1.length
        errors = Variant.validate(self.grch37, "1", last_base)
        self.assertEqual(errors, [],
            f"Position {last_base} is valid but validate() returned: {errors}")

    def test_validate_position_beyond_contig_is_invalid(self):
        errors = Variant.validate(self.grch37, "1", self.contig_1.length + 1)
        self.assertGreater(len(errors), 0)

    # Variant Q-object classifiers vs instance properties

    def _in_qs(self, q, variant):
        return Variant.objects.filter(q, pk=variant.pk).exists()

    def test_snp_q_matches_snp(self):
        self.assertTrue(self._in_qs(Variant.get_snp_q(), self.variant))

    def test_snp_q_does_not_match_reference(self):
        self.assertFalse(self._in_qs(Variant.get_snp_q(), self.ref_variant))

    def test_is_deletion_property_agrees_with_q(self):
        for v in (self.deletion_variant, self.variant, self.insertion_variant, self.ref_variant):
            self.assertEqual(v.is_deletion, self._in_qs(Variant.get_deletion_q(), v),
                f"{v}: is_deletion disagrees with get_deletion_q()")

    def test_is_insertion_property_agrees_with_q(self):
        for v in (self.insertion_variant, self.variant, self.deletion_variant, self.ref_variant):
            self.assertEqual(v.is_insertion, self._in_qs(Variant.get_insertion_q(), v),
                f"{v}: is_insertion disagrees with get_insertion_q()")

    def test_is_reference_property_agrees_with_q(self):
        for v in (self.ref_variant, self.variant, self.deletion_variant, self.insertion_variant):
            self.assertEqual(v.is_reference, self._in_qs(Variant.get_reference_q(), v),
                f"{v}: is_reference disagrees with get_reference_q()")

    def test_indel_q_matches_deletion_and_insertion_not_snp(self):
        self.assertTrue(self._in_qs(Variant.get_indel_q(), self.deletion_variant))
        self.assertTrue(self._in_qs(Variant.get_indel_q(), self.insertion_variant))
        self.assertFalse(self._in_qs(Variant.get_indel_q(), self.variant))


class VariantAcrossGenomeBuildsTestCase(TestCase):
    """ The same mutation is a separate Variant in each build - all_build_variants/all_genome_builds
        pull them together via the allele """

    @classmethod
    def setUpTestData(cls):
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        cls.grch38 = GenomeBuild.get_name_or_alias("GRCh38")

    def _linked_variants(self, chrom, position) -> tuple[Variant, Variant]:
        variant_37 = slowly_create_test_variant(chrom, position, 'A', 'T', self.grch37)
        variant_38 = slowly_create_test_variant(chrom, position, 'A', 'T', self.grch38)
        allele = create_mock_allele(variant_37, self.grch37)
        VariantAllele.objects.create(variant=variant_38, genome_build=self.grch38, allele=allele,
                                     origin=AlleleOrigin.IMPORTED_TO_DATABASE)
        return variant_37, variant_38

    def test_without_allele_is_just_this_variant(self):
        variant = slowly_create_test_variant("3", 5000, 'A', 'T', self.grch37)
        self.assertEqual([variant], variant.all_build_variants)
        self.assertEqual({self.grch37}, variant.all_genome_builds)

    def test_lifted_over_variant(self):
        variant_37, variant_38 = self._linked_variants("3", 5100)

        self.assertEqual(variant_37, variant_37.all_build_variants[0], "This variant is first")
        self.assertEqual({variant_37, variant_38}, set(variant_37.all_build_variants))
        self.assertEqual({variant_37, variant_38}, set(variant_38.all_build_variants))
        self.assertEqual({self.grch37, self.grch38}, variant_37.all_genome_builds)

    def test_shared_contig_is_one_variant_in_both_builds(self):
        """ MT is the same contig in both builds, so there's nothing to lift over """
        variant = slowly_create_test_variant("MT", 5000, 'A', 'T', self.grch37)
        self.assertEqual({self.grch37, self.grch38}, variant.genome_builds)

        self.assertEqual([variant], variant.all_build_variants, "Both builds share the one variant")
        self.assertEqual({self.grch37, self.grch38}, variant.all_genome_builds)

    def test_shared_contig_genome_build_choice(self):
        """ genome_builds is a set, so picking from it directly gives a different build in each process """
        variant = slowly_create_test_variant("MT", 5050, 'A', 'T', self.grch38)
        self.assertEqual([self.grch37, self.grch38], variant.ordered_genome_builds)
        self.assertEqual(self.grch37, variant.any_genome_build)
        self.assertEqual(self.grch38, variant.preferred_genome_build(self.grch38))
        self.assertEqual(self.grch37, variant.preferred_genome_build(None))

        variant_3 = slowly_create_test_variant("3", 5050, 'A', 'T', self.grch37)
        self.assertEqual(self.grch37, variant_3.preferred_genome_build(self.grch38), "Not in GRCh38")

    def test_allele_all_genome_builds(self):
        variant_37, _ = self._linked_variants("3", 5200)
        self.assertEqual({self.grch37, self.grch38}, variant_37.allele.all_genome_builds)


class GeneLevelDisabledTest(SimpleTestCase):
    GENE_LEVEL_STRING = "GENE_LEVEL:3236-3236 <SPLICE:HGNC:3236:V_III>"

    def test_gene_level_coordinate_refused_when_disabled(self):
        with override_settings(VARIANT_GENE_LEVEL_ENABLED=False):
            with self.assertRaises(ValueError):
                VariantCoordinate.from_string(self.GENE_LEVEL_STRING, None)

        variant_coordinate = VariantCoordinate.from_string(self.GENE_LEVEL_STRING, None)
        self.assertEqual("GENE_LEVEL", variant_coordinate.chrom)

    @override_settings(VARIANT_GENE_LEVEL_ENABLED=False)
    def test_stored_gene_level_variant_still_formats_when_disabled(self):
        variant_string = Variant.format_tuple("GENE_LEVEL", 3236, "N", "<SPLICE:HGNC:3236:V_III>", 0)
        self.assertEqual(self.GENE_LEVEL_STRING, variant_string)

    def test_all_variant_types_offer_gene_level_only_when_enabled(self):
        self.assertTrue(set(GENE_LEVEL_VARIANT_TYPES) <= set(get_all_variant_types()))
        with override_settings(VARIANT_GENE_LEVEL_ENABLED=False):
            self.assertFalse(set(GENE_LEVEL_VARIANT_TYPES) & set(get_all_variant_types()))
