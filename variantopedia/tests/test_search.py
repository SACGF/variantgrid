from django.contrib.auth.models import User
from django.test import TestCase, override_settings
from django.urls import reverse
from django.utils import timezone

from annotation.fake_data import get_fake_annotation_version
from genes.fake_data import create_fake_transcript_version
from genes.models import Gene, GeneSymbol, Transcript, TranscriptVersion
from library.genomics.vcf_enums import VCFSymbolicAllele
from ontology.enums.ontology_enums import OntologyService, OntologyTermStatus
from ontology.models.models_ontology import OntologyImport, OntologyTerm
from snpdb.fake_data import create_fake_duo, create_fake_quad, create_fake_trio
from snpdb.models import ClinGenAllele, Duo, GenomeBuild, Quad, Trio, Variant, VariantCoordinate
from snpdb.models.models_variant import abbreviate_variant_coordinate
from snpdb.search import search_data
from snpdb.tests.utils.vcf_testing_utils import (
    slowly_create_test_variant,
    slowly_create_test_variant_from_coordinate,
)
from upload.models import ModifiedImportedVariant

VARIANT_CHROM = "1"
VARIANT_POSITION = 169519049
CLINGEN_ALLELE_ID = 285410130


@override_settings(PREFER_ALLELE_LINKS=False)
class TestSearch(TestCase):

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.get_or_create(username='testuser')[0]

        get_fake_annotation_version(GenomeBuild.grch37())
        get_fake_annotation_version(GenomeBuild.grch38())

        create_fake_transcript_version(GenomeBuild.grch38())
        # Searches only return a Variant that's actually in the DB - without one every
        # coordinate/HGVS search below would pass over an empty result set
        cls.variant = slowly_create_test_variant(VARIANT_CHROM, VARIANT_POSITION, "T", "C",
                                                 GenomeBuild.grch37())

    def _verify_all_of_type(self, search_results, search_type, ignore_errors=False):
        checked = 0
        for sr in search_results.results:
            if ignore_errors:
                if sr.preview.is_error:
                    continue
            self.assertEqual(search_type, sr.search_type, f"Search result {sr} is of type {search_type}")
            checked += 1
        self.assertTrue(checked, f"No {search_type} results to check")

    def _assert_found_of_type(self, search_results, obj, search_type):
        matches = [sr for sr in search_results.results if sr.search_type == search_type]
        self.assertIn(obj, [sr.preview.obj for sr in matches],
                      f"{obj} not found in {search_type} search results")

    def test_search_unsupported_symbolic_alt(self):
        """ <INS> is dropped at VCF import, so search must not offer to create one (#2119) """
        search_results = search_data(self.user, f"{VARIANT_CHROM}:{VARIANT_POSITION}-{VARIANT_POSITION + 100} <INS>", False)
        self.assertFalse(search_results.results)
        self.assertTrue(any("<INS> variants are not supported" in m.message for m in search_results.messages_overall))

    def test_search_whole_chromosome(self):
        """ #2908 - the samples of the one whole-chromosome Variant are everyone with the event """
        vc = VariantCoordinate(chrom="21", position=1, ref="N", alt=VCFSymbolicAllele.DUP_CHROM, svlen=48129894)
        variant = slowly_create_test_variant_from_coordinate(vc, GenomeBuild.grch37())
        for search_string in ["trisomy 21", "chr21 gain", "gain of chromosome 21", "+21", "+21 GAIN"]:
            with self.subTest(search_string):
                self._assert_found_of_type(search_data(self.user, search_string, False), variant,
                                           Variant.preview_category())

    @override_settings(UPLOAD_ENABLED=True, VARIANT_MANUAL_CREATE=True, VARIANT_MANUAL_CREATE_BY_NON_ADMIN=True)
    def test_search_whole_chromosome_offers_create(self):
        """ #2989 - a whole-chromosome search that finds nothing offers to create the Variant, like any coordinate """
        grch37 = GenomeBuild.grch37()
        dup_coordinate = VariantCoordinate(chrom="21", position=1, ref="N", alt=VCFSymbolicAllele.DUP_CHROM,
                                           svlen=48129894)
        slowly_create_test_variant_from_coordinate(dup_coordinate, grch37)
        del_coordinate = VariantCoordinate.whole_chromosome(grch37, "21", VCFSymbolicAllele.DEL_CHROM)
        create_identifiers = [sr.preview.identifier for sr in search_data(self.user, "monosomy 21", False).results
                              if sr.preview.is_operation]
        self.assertIn(abbreviate_variant_coordinate(del_coordinate.format()), create_identifiers)

    def test_search_hgvs(self):
        HGVS_NAMES = [
            "ENST00000300305.7(RUNX1):c.352-1G>A",
            "NC_000007.13:g.117199563G>T",
            "NM_001754.5:557T>A",  # This is a sloppy HGVS (missing c.) that needs to be cleaned
        ]
        for hgvs_name in HGVS_NAMES:
            search_results = search_data(self.user, hgvs_name, False)
            # Need to ignore errors as 37 HGVS uses fake clingen
            self._verify_all_of_type(search_results, Variant.preview_category(), ignore_errors=True)

    def test_search_locus(self):
        """ A locus (no ref/alt) resolves to the variants at that position """
        LOCI = [
            f"chr{VARIANT_CHROM}:{VARIANT_POSITION}",
            f"{VARIANT_CHROM}:{VARIANT_POSITION}",
        ]
        for locus_str in LOCI:
            search_results = search_data(self.user, locus_str, False)
            self._assert_found_of_type(search_results, self.variant, Variant.preview_category())

    def test_search_variant(self):
        VARIANTS = [
            f"{VARIANT_CHROM}:{VARIANT_POSITION} T>C",
            f"chr{VARIANT_CHROM}:{VARIANT_POSITION} T>C",
            f"{VARIANT_CHROM}-{VARIANT_POSITION}-T-C",  # gnomAD style
        ]
        for variant_str in VARIANTS:
            search_results = search_data(self.user, variant_str, False)
            # Returns variant if settings.PREFER_ALLELE_LINKS=False
            self._assert_found_of_type(search_results, self.variant, Variant.preview_category())

    def test_search_variant_normalised_on_import(self):
        """ The VCF form of a variant bcftools trimmed on import finds the stored variant, and says so """
        grch37 = GenomeBuild.grch37()
        padded = VariantCoordinate(chrom=VARIANT_CHROM, position=VARIANT_POSITION, ref="TN", alt="CN")
        next_base = padded.calculated_reference(grch37)[1]
        old_variant = f"{VARIANT_CHROM}:{VARIANT_POSITION}:T{next_base}/C{next_base}"
        ModifiedImportedVariant.objects.create(variant=self.variant, old_variant_formatted=old_variant)

        for search_string, expect_message in [
            (f"{VARIANT_CHROM}:{VARIANT_POSITION} T{next_base}>C{next_base}", True),
            (f"{VARIANT_CHROM}:{VARIANT_POSITION} T>C", False),
        ]:
            search_results = search_data(self.user, search_string, False)
            result = next(sr for sr in search_results.results if sr.preview.obj == self.variant)
            normalised = any("normalised to this variant" in m.message for m in result.messages)
            self.assertEqual(normalised, expect_message, search_string)

    def test_clingen_allele(self):
        """ A ClinGen allele resolves via its genomic HGVS to the variant in this build """
        api_response = {
            "genomicAlleles": [
                {"referenceGenome": "GRCh37", "chromosome": VARIANT_CHROM,
                 "hgvs": [f"NC_000001.10:g.{VARIANT_POSITION}T>C"]},
            ],
        }
        ClinGenAllele.objects.get_or_create(id=CLINGEN_ALLELE_ID, defaults={"api_response": api_response})
        search_results = search_data(self.user, f"CA{CLINGEN_ALLELE_ID}", False)
        self._assert_found_of_type(search_results, self.variant, Variant.preview_category())

    def test_gene_symbol(self):
        GENE_SYMBOL = [
            "runx1",
            "RUNX1",
        ]
        for gene_symbol in GENE_SYMBOL:
            search_results = search_data(self.user, gene_symbol, False)
            self._verify_all_of_type(search_results, GeneSymbol.preview_category())

    def test_gene(self):
        GENE = [
            "ENSG00000159216",
        ]
        for gene in GENE:
            search_results = search_data(self.user, gene, False)
            self._verify_all_of_type(search_results, Gene.preview_category())

    def test_transcript(self):
        TRANSCRIPTS = [
            "ENST00000300305",
        ]
        for transcript_id in TRANSCRIPTS:
            search_results = search_data(self.user, transcript_id, False)
            self._verify_all_of_type(search_results, Transcript.preview_category())

    def test_transcript_version(self):
        TRANSCRIPT_VERSION = [
            "ENST00000300305.7",
        ]
        for transcript_version in TRANSCRIPT_VERSION:
            search_results = search_data(self.user, transcript_version, False)
            self._verify_all_of_type(search_results, TranscriptVersion.preview_category())

    def test_medgen_id_opens_term(self):
        """ #3025 - MedGen isn't stored locally, which the result notes, but the note mustn't stop the jump """
        for search_string in ["MedGen:C1970253", "medgen: C0232989"]:
            with self.subTest(search_string):
                preferred = search_data(self.user, search_string, False).single_preferred_result()
                self.assertIsNotNone(preferred, f"{search_string} did not jump to a result")
                medgen_id = search_string.split(":")[1].strip()
                self.assertEqual(preferred.preview.internal_url,
                                 reverse("ontology_term", kwargs={"term": f"MedGen_{medgen_id}"}))

    def test_contig_shared_by_builds_jumps(self):
        """ #3032 - GRCh37 and GRCh38 share the mitochondrial contig, which is one result, not one per build """
        mt_contig = GenomeBuild.grch38().contigs.get(refseq_accession="NC_012920.1")
        self.assertTrue(GenomeBuild.grch37().contigs.filter(pk=mt_contig.pk).exists())
        preferred = search_data(self.user, "NC_012920.1", False).single_preferred_result()
        self.assertIsNotNone(preferred)
        self.assertEqual(preferred.preview.obj, mt_contig)

    def test_obsolete_ontology_id_does_not_jump(self):
        ontology_import = OntologyImport.objects.get_or_create(import_source="fake", processed_date=timezone.now())[0]
        OntologyTerm.objects.get_or_create(id="MONDO:0999999", name="agent_test obsolete term", index=999999,
                                           ontology_service=OntologyService.MONDO, from_import=ontology_import,
                                           status=OntologyTermStatus.DEPRECATED)
        search_results = search_data(self.user, "MONDO:0999999", False)
        self.assertTrue(search_results.results)
        self.assertIsNone(search_results.single_preferred_result())

    def test_search_trio(self):
        trio = create_fake_trio(self.user, GenomeBuild.grch38())
        search_results = search_data(self.user, trio.name, False)
        self._assert_found_of_type(search_results, trio, Trio.preview_category())

    def test_search_quad(self):
        quad = create_fake_quad(self.user, GenomeBuild.grch38())
        search_results = search_data(self.user, quad.name, False)
        self._assert_found_of_type(search_results, quad, Quad.preview_category())

    def test_search_duo(self):
        duo = create_fake_duo(self.user, GenomeBuild.grch38())
        search_results = search_data(self.user, duo.name, False)
        self._assert_found_of_type(search_results, duo, Duo.preview_category())
