"""
Tests for VG's gene-symbol -> transcript resolution path (the code VG owns):
 - DjangoTranscriptDataProvider._get_tags_by_tx_ac() MANE-table fallback (single query)
 - _get_search_hgvs_gene_symbol_transcripts() candidate selection across MANE/all settings,
   which drives VG's provider + override through cdot end-to-end.
"""
from collections import OrderedDict

from django.db import connection
from django.test import TestCase, override_settings
from django.test.utils import CaptureQueriesContext

from genes.enums import AnnotationConsortium, MANEStatus
from genes.fake_data import create_fake_gene_version, insert_transcript_data
from genes.hgvs import HGVSMatcher, HGVSNomenclatureException
from genes.hgvs.biocommons_hgvs.data_provider import DjangoTranscriptDataProvider
from genes.models import MANE, TranscriptVersion
from snpdb.models import GenomeBuild
from variantopedia.signals.hgvs_search import _get_search_hgvs_gene_symbol_transcripts


def _make_transcript_version(genome_build, accession, gene_symbol, annotation_consortium,
                             contig, length, tag=None) -> TranscriptVersion:
    gene_id = f"GENE_{accession}"
    gene_version = create_fake_gene_version(genome_build, gene_id, gene_symbol, annotation_consortium)
    build_data = {
        "url": "fake",
        # single exon [start, end] - get_tx_ac_tags_for_gene ranks by sum(end-start)
        "exons": [[1000, 1000 + length, 0, 1, length, None]],
        "contig": contig,
        "strand": "+",
        "cds_start": 1000,
        "cds_end": 1000 + length,
    }
    if tag is not None:
        build_data["tag"] = tag
    data = {
        "id": accession,
        "hgnc": "1101",
        "biotype": ["protein_coding"],
        "gene_name": gene_symbol,
        "start_codon": 1,
        "stop_codon": length,
        "genome_builds": {genome_build.name: build_data},
    }
    return insert_transcript_data(genome_build, data, gene_version)


class TestGeneSymbolResolution(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.grch38()
        gb = cls.genome_build
        contig = "17"  # any valid chrom/contig key for this build

        # MANE Select RefSeq transcript - no JSON tag, supplied by the MANE table fallback
        cls.tv_mane_refseq = _make_transcript_version(gb, "NM_000059.4", "BRCA2",
                                                      AnnotationConsortium.REFSEQ, contig, length=3000)
        # Ensembl partner of the MANE Select - also tagged version-insensitively via MANE
        cls.tv_mane_ensembl = _make_transcript_version(gb, "ENST00000380152.8", "BRCA2",
                                                       AnnotationConsortium.ENSEMBL, contig, length=2900)
        # Transcript with a JSON tag (should be preferred over the MANE fallback)
        cls.tv_json_tag = _make_transcript_version(gb, "NM_111111.1", "BRCA2",
                                                   AnnotationConsortium.REFSEQ, contig, length=2000,
                                                   tag="RefSeq_Select,basic")
        # Plain transcript, no tag anywhere
        cls.tv_no_tag = _make_transcript_version(gb, "NM_222222.1", "BRCA2",
                                                 AnnotationConsortium.REFSEQ, contig, length=1000)

        MANE.objects.create(
            symbol=cls.tv_mane_refseq.gene_version.gene_symbol,
            refseq_transcript_version=cls.tv_mane_refseq,
            ensembl_transcript_version=cls.tv_mane_ensembl,
            status=MANEStatus.MANE_SELECT,
        )

    def _bare_data_provider(self) -> DjangoTranscriptDataProvider:
        # Build without __init__ so we don't need a genome FASTA - the tag/ranking
        # paths only touch the DB.
        dp = DjangoTranscriptDataProvider.__new__(DjangoTranscriptDataProvider)
        dp.genome_build = self.genome_build
        dp._transcript_cache = OrderedDict()
        return dp

    def test_get_tags_by_tx_ac_mane_fallback(self):
        dp = self._bare_data_provider()
        # cdot passes the canonical versioned accession; MANE matching is version-insensitive
        tx_acs = ["NM_000059.4", "ENST00000380152.8", "NM_111111.1", "NM_222222.1"]
        tags_by_ac = dp._get_tags_by_tx_ac(tx_acs, self.genome_build.name)

        # MANE table fallback supplies the cdot tag spelling for both consortia partners
        self.assertEqual(tags_by_ac["NM_000059.4"], ["MANE_Select"])
        self.assertEqual(tags_by_ac["ENST00000380152.8"], ["MANE_Select"])
        # JSON tag is preferred (not overwritten by the MANE fallback)
        self.assertEqual(tags_by_ac["NM_111111.1"], ["RefSeq_Select", "basic"])
        # No tag anywhere
        self.assertEqual(tags_by_ac["NM_222222.1"], [])

    def test_get_tags_by_tx_ac_single_mane_query(self):
        dp = self._bare_data_provider()
        tx_acs = ["NM_000059.4", "ENST00000380152.8", "NM_111111.1", "NM_222222.1"]
        mane_table = MANE._meta.db_table
        with CaptureQueriesContext(connection) as ctx:
            dp._get_tags_by_tx_ac(tx_acs, self.genome_build.name)
        mane_queries = [q for q in ctx.captured_queries if mane_table in q["sql"]]
        self.assertEqual(len(mane_queries), 1,
                         f"Expected a single MANE query, got {len(mane_queries)}")

    def test_get_transcripts_batches_in_one_query(self):
        """ Gene-symbol resolution retrieves every transcript of the gene (hundreds, for a gene
            like BRCA1) - cdot's default is a query each, @see #3898. It asks versionless when
            ranking by length, then versioned (cdot's canonical id) for the tags. """
        dp = self._bare_data_provider()
        versionless_acs = dp._get_transcript_ids_for_gene("BRCA2")
        self.assertEqual(4, len(versionless_acs))
        versioned_acs = ["NM_000059.4", "ENST00000380152.8", "NM_111111.1", "NM_222222.1"]

        for tx_acs in [versionless_acs, versioned_acs]:
            with CaptureQueriesContext(connection) as ctx:
                transcripts = dp._get_transcripts(tx_acs)

            self.assertEqual(1, len(ctx), f"Expected a single query for {tx_acs}")
            self.assertEqual(set(tx_acs), set(transcripts))

        # Versionless resolves to the version we have
        self.assertEqual("NM_000059.4", dp._get_transcripts(["NM_000059"])["NM_000059"]["id"])
        # A version we don't have falls back, @see TranscriptVersion.get_transcript_version
        self.assertEqual("NM_000059.4", dp._get_transcripts(["NM_000059.1"])["NM_000059.1"]["id"])

    def _matcher_with_bare_dp(self) -> HGVSMatcher:
        # HGVSMatcher whose gene-symbol data provider is the bare (no-FASTA) provider,
        # so rank_gene_symbol_transcripts works without constructing a real converter.
        m = HGVSMatcher.__new__(HGVSMatcher)
        m.genome_build = self.genome_build
        m.hgvs_converter = type("FakeConverter", (), {"hdp": self._bare_data_provider()})()
        return m

    def test_gene_without_transcript_is_rejected(self):
        """ The transcript cdot would choose is suggested, never used """
        matcher = self._matcher_with_bare_dp()
        for hgvs_string, message in [("BRCA2:c.36del", "NM_000059.4:c.36del"), ("NOTAGENE:c.36del", "NOTAGENE")]:
            with self.subTest(hgvs_string):
                self.assertTrue(matcher.is_gene_without_transcript(hgvs_string))
                with self.assertRaisesRegex(HGVSNomenclatureException, message):
                    matcher.raise_if_gene_without_transcript(hgvs_string)

        for hgvs_string in ["NM_000059.4:c.36del", "NM_000059.4(BRCA2):c.36del", "LRG_293t1:c.36del"]:
            with self.subTest(hgvs_string):
                self.assertFalse(matcher.is_gene_without_transcript(hgvs_string))
                matcher.raise_if_gene_without_transcript(hgvs_string)

    @override_settings(SEARCH_HGVS_GENE_SYMBOL_USE_MANE=True,
                       SEARCH_HGVS_GENE_SYMBOL_USE_ALL_TRANSCRIPTS=False)
    def test_candidate_selection_mane_only(self):
        candidates, has_non_mane = _get_search_hgvs_gene_symbol_transcripts(
            self._matcher_with_bare_dp(), "BRCA2")
        # Only the two MANE Select partners, longest (RefSeq) first
        self.assertEqual(candidates, [
            ("NM_000059.4", MANEStatus.MANE_SELECT.label),
            ("ENST00000380152.8", MANEStatus.MANE_SELECT.label),
        ])
        # NM_111111 (RefSeq_Select) and NM_222222 (untagged) are non-MANE and excluded
        self.assertTrue(has_non_mane)

    @override_settings(SEARCH_HGVS_GENE_SYMBOL_USE_MANE=True,
                       SEARCH_HGVS_GENE_SYMBOL_USE_ALL_TRANSCRIPTS=True)
    def test_candidate_selection_all_transcripts(self):
        candidates, has_non_mane = _get_search_hgvs_gene_symbol_transcripts(
            self._matcher_with_bare_dp(), "BRCA2")
        accessions = [ac for ac, _status in candidates]
        self.assertEqual(set(accessions),
                         {"NM_000059.4", "ENST00000380152.8", "NM_111111.1", "NM_222222.1"})
        self.assertEqual(accessions[0], "NM_000059.4", "Longest MANE Select first")
        status_by_ac = dict(candidates)
        self.assertEqual(status_by_ac["NM_000059.4"], MANEStatus.MANE_SELECT.label)
        self.assertIsNone(status_by_ac["NM_222222.1"])
        # Nothing excluded, so no non-MANE warning
        self.assertFalse(has_non_mane)
