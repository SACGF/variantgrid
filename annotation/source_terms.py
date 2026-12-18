"""
The licence terms of every source annotation columns are filled from, and whether each lets a page for visitors
without a login show its data (#3038). Showing annotation on an anonymous page redistributes it, so the source's
terms decide. `annotation/column_sources.py` works out which sources fill a column and reads their terms from here;
the annotation descriptions page shows them.

Terms are recorded per source: a VEP plugin or custom file, an AnnotSV output field (AnnotSV gathers a different
source into each), or the annotation level of a column VariantGrid fills itself. `VARIANT_COLUMN_TERMS` overrides
that for a column whose level doesn't name one source - a key is a column's whole `variant_column`, or a relation
whose every field it covers.

Entries marked "Not reviewed" are off until someone has read that source's licence; turning one on is a change here.
"""
from dataclasses import dataclass
from typing import Optional

from annotation.enums import VEPCustom, VEPPlugin
from snpdb.enums import ColumnAnnotationLevel


@dataclass(frozen=True)
class SourceTerms:
    source: str
    terms: str
    anonymous: bool  # may be shown to a visitor without a login
    url: Optional[str] = None  # where the terms are stated


def not_reviewed(source: str, url: Optional[str] = None, notes: str = "") -> SourceTerms:
    terms = f"Not reviewed: {notes}" if notes else "Not reviewed"
    return SourceTerms(source, terms, False, url)


# A column nothing here describes - unreviewed_columns() lists them, and the test fails on any
UNRECORDED = SourceTerms("Unrecorded", "No source recorded for this column", False)
INTERNAL = SourceTerms("VariantGrid", "VariantGrid's own data about samples and classifications: "
                                      "variantopedia/public_access.py decides what of it is public", False)

ENSEMBL = SourceTerms("Ensembl", "No restrictions on use", True,
                      "https://www.ensembl.org/info/about/legal/disclaimer.html")
COMPUTED_FROM_ENSEMBL = SourceTerms("Ensembl", "Computed from Ensembl transcripts", True)
COMPUTED_FROM_TRANSCRIPTS = SourceTerms("Ensembl / RefSeq", "Computed from Ensembl or RefSeq transcripts", True)
VARIANT = SourceTerms("Variant", "The variant's own coordinates and identifiers", True)
CLINVAR = SourceTerms("ClinVar", "NCBI: public domain", True)
HGNC = SourceTerms("HGNC", "No restrictions on use", True)
UNIPROT = SourceTerms("UniProt", "CC BY 4.0, attribution", True)
GNOMAD = SourceTerms("gnomAD", "No restrictions on use", True)
UCSC = SourceTerms("UCSC", "Freely available for any use, crediting the contributor; meant for research purposes",
                   True, "https://genome.ucsc.edu/conditions.html")
UCSC_CONSERVATION = SourceTerms("UCSC conservation", UCSC.terms, True, UCSC.url)
DBNSFP = SourceTerms("dbNSFP", "Non-commercial; several components need their own licence", False)
OMIM = SourceTerms("OMIM", "No redistribution without a licence", False)
ALPHAGENOME_URL = "https://deepmind.google.com/science/alphagenome/terms"
REPEAT_MASKER = not_reviewed(
    "RepeatMasker", "https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=rmsk",
    "UCSC terms allow display with credit, but hg38/hg19 were made with the Repbase library (commercially licensed "
    "since 2019) and the T2T file with Dfam")

VEP_PLUGIN_TERMS: dict[VEPPlugin, SourceTerms] = {
    VEPPlugin.AVI: SourceTerms("AlphaGenome Variant Impact", "Non-commercial use only; not for clinical "
                                                             "decision-making", False, ALPHAGENOME_URL),
    VEPPlugin.DBNSFP: DBNSFP,
    VEPPlugin.DBSCSNV: SourceTerms("dbscSNV", "Via dbNSFP: non-commercial", False),
    VEPPlugin.EVE: not_reviewed("EVE / popEVE", "https://evemodel.org/download",
                                "the code is MIT; no licence found for the scores"),
    VEPPlugin.GRANTHAM: SourceTerms("Grantham", "Grantham (1974) matrix, computed locally", True),
    VEPPlugin.LOFTOOL: not_reviewed("LoFtool", "https://academic.oup.com/bioinformatics/article/33/4/471/2525582",
                                    "scores ship in the Apache-2.0 VEP_plugins repo, whose licence is for code"),
    VEPPlugin.MASTERMIND: SourceTerms("Mastermind", "Genomenon: licensed data", False),
    VEPPlugin.MAVEDB: SourceTerms("MaveDB", "Licence varies by score set", False),
    VEPPlugin.MAXENTSCAN: SourceTerms("MaxEntScan", "Academic use", False),
    VEPPlugin.NMD: COMPUTED_FROM_ENSEMBL,
    VEPPlugin.OPEN_TARGETS: SourceTerms("Open Targets", "CC0", True),
    VEPPlugin.PROMOTER_AI: SourceTerms("PromoterAI", "Illumina: non-commercial", False),
    VEPPlugin.PROTVAR: SourceTerms("ProtVar", "EMBL-EBI: CC BY 4.0, attribution", True),
    VEPPlugin.SPLICEAI: SourceTerms("SpliceAI", "Illumina precomputed scores: non-commercial", False),
    VEPPlugin.SPLICEREGION: COMPUTED_FROM_ENSEMBL,
    VEPPlugin.SPLICEVAULT: not_reviewed("SpliceVault", "https://www.nature.com/articles/s41588-022-01293-8",
                                        "only a citation request found; data is on the Ensembl FTP site"),
    VEPPlugin.UTR_ANNOTATOR: COMPUTED_FROM_ENSEMBL,
}

VEP_CUSTOM_TERMS: dict[VEPCustom, SourceTerms] = {
    VEPCustom.ALPHAGENOME_SPLICING: SourceTerms("AlphaGenome", "Non-commercial, not diagnostic", False,
                                                ALPHAGENOME_URL),
    VEPCustom.COSMIC: SourceTerms("COSMIC", "Licensed, no redistribution", False),
    VEPCustom.DENOVO_DB: SourceTerms(
        "denovo-db", "No restrictions with citation, except Simons Simplex Collection / Simons VIP data, limited to "
                     "autism research - the file we load includes those studies", False,
        "https://denovo-db.gs.washington.edu/denovo-db/Usage.jsp"),
    VEPCustom.GNOMAD_2: GNOMAD,
    VEPCustom.GNOMAD_3: GNOMAD,
    VEPCustom.GNOMAD_4: GNOMAD,
    VEPCustom.GNOMAD_SV: GNOMAD,
    VEPCustom.GNOMAD_SV_NAME: GNOMAD,
    VEPCustom.PHASTCONS_100_WAY: UCSC_CONSERVATION,
    VEPCustom.PHASTCONS_30_WAY: UCSC_CONSERVATION,
    VEPCustom.PHASTCONS_46_WAY: UCSC_CONSERVATION,
    VEPCustom.PHYLOP_100_WAY: UCSC_CONSERVATION,
    VEPCustom.PHYLOP_30_WAY: UCSC_CONSERVATION,
    VEPCustom.PHYLOP_46_WAY: UCSC_CONSERVATION,
    VEPCustom.REPEAT_MASKER: REPEAT_MASKER,
    VEPCustom.TOPMED: not_reviewed("TOPMed", "https://bravo.sph.umich.edu/",
                                   "BRAVO's terms for the freeze 5 frequencies not found"),
    VEPCustom.UK10K: SourceTerms("UK10K", "Managed access: the data access agreement forbids redistributing the data "
                                          "or any subset or derivative", False,
                                 "https://www.uk10k.org/data_access.html"),
}

ANNOTSV_BENIGN_SV = not_reviewed(
    "AnnotSV benign SVs", "https://lbgi.fr/AnnotSV/",
    "dbVar, CMRI, HPRC, 1000 Genomes, PacBio CoLoRS, gnomAD-SV, DDD, IMH and ClinGen - CMRI and CoLoRS unchecked")
ANNOTSV_RANKING = not_reviewed("AnnotSV ACMG ranking", "https://lbgi.fr/AnnotSV/",
                               "AnnotSV's own score; OMIM morbid genes are one of its inputs")
ENCODE_BLACKLIST = not_reviewed("ENCODE blacklist", "https://github.com/Boyle-Lab/Blacklist",
                                "the code is GPL-3; no licence stated for the region lists")

# AnnotSV gathers a different source into each field, so its terms are per field (keyed by VariantGridColumn)
ANNOTSV_COLUMN_TERMS: dict[str, SourceTerms] = {
    "annotsv_acmg_class": ANNOTSV_RANKING,
    "annotsv_acmg_score": ANNOTSV_RANKING,
    "annotsv_acmg_criteria": ANNOTSV_RANKING,
    "annotsv_re_gene": not_reviewed("AnnotSV regulatory elements", "https://lbgi.fr/AnnotSV/",
                                    "ABC, EnhancerAtlas, miRTargetLink and MPRA"),
    "annotsv_repeat_type_left": REPEAT_MASKER,
    "annotsv_repeat_type_right": REPEAT_MASKER,
    "annotsv_segdup_left": UCSC,
    "annotsv_segdup_right": UCSC,
    "annotsv_encode_blacklist_left": ENCODE_BLACKLIST,
    "annotsv_encode_blacklist_right": ENCODE_BLACKLIST,
    "annotsv_encode_blacklist_characteristics_left": ENCODE_BLACKLIST,
    "annotsv_encode_blacklist_characteristics_right": ENCODE_BLACKLIST,
    "annotsv_b_gain_af_max": ANNOTSV_BENIGN_SV,
    "annotsv_b_loss_af_max": ANNOTSV_BENIGN_SV,
    "annotsv_b_ins_af_max": ANNOTSV_BENIGN_SV,
    "annotsv_b_inv_af_max": ANNOTSV_BENIGN_SV,
    "annotsv_frameshift": COMPUTED_FROM_TRANSCRIPTS,
    "annotsv_exons_spanned": COMPUTED_FROM_TRANSCRIPTS,
    "annotsv_dist_nearest_ss": COMPUTED_FROM_TRANSCRIPTS,
    "annotsv_nearest_ss_type": COMPUTED_FROM_TRANSCRIPTS,
    "annotsv_omim_inheritance": OMIM,
    "annotsv_omim_morbid": OMIM,
    "annotsv_omim_phenotype": OMIM,
    "annotsv_omim_id": OMIM,
    # dbVar, ClinVar and ClinGen, with OMIM morbid genes' phenotypes among them
    "annotsv_pathogenic_overlaps": SourceTerms("AnnotSV pathogenic SVs", OMIM.terms + " (OMIM morbid entries)",
                                               False),
}

# Columns VariantGrid fills itself, by annotation level. A level not here (gene, variant, transcript) mixes sources,
# so each of its columns needs a VARIANT_COLUMN_TERMS entry or CALCULATED_COLUMN_INPUTS
LEVEL_TERMS: dict[Optional[str], SourceTerms] = {
    None: VARIANT,  # the identity columns the Variant cell draws
    ColumnAnnotationLevel.CLINVAR_LEVEL: CLINVAR,
    ColumnAnnotationLevel.DATABASE_LEVEL: INTERNAL,
    ColumnAnnotationLevel.HGNC_LEVEL: HGNC,
    ColumnAnnotationLevel.SAMPLE_LEVEL: INTERNAL,
    ColumnAnnotationLevel.UNIPROT_LEVEL: UNIPROT,
}

_GENE_VERSION = "variantannotation__transcript_version__gene_version"
_GENE_ANNOTATION = "variantannotation__gene__geneannotation"
GENCC = SourceTerms("GenCC", "CC0 1.0, attribution to GenCC and its contributing sources requested", True,
                    "https://thegencc.org/terms")

VARIANT_COLUMN_TERMS: dict[str, SourceTerms] = {
    "variantallele__allele__clingen_allele": SourceTerms("ClinGen Allele Registry", "Public identifiers", True),
    "variantannotation__gene__identifier": ENSEMBL,
    "variantannotation__gene__summary": SourceTerms("NCBI Gene / RefSeq", "Public domain", True),
    "variantannotation__transcript_version": ENSEMBL,
    _GENE_VERSION: ENSEMBL,
    f"{_GENE_VERSION}__gene_symbol": ENSEMBL,
    f"{_GENE_VERSION}__hgnc__uniprot": UNIPROT,
    f"{_GENE_ANNOTATION}__dbnsfp_gene": DBNSFP,
    f"{_GENE_ANNOTATION}__gene_disease_moderate_or_above": GENCC,
    f"{_GENE_ANNOTATION}__gene_disease_supportive_or_below": GENCC,
    f"{_GENE_ANNOTATION}__gnomad_oe_lof": GNOMAD,
    f"{_GENE_ANNOTATION}__hpo_terms": SourceTerms("HPO", "Free to use with attribution, unmodified", True),
    f"{_GENE_ANNOTATION}__mondo_terms": SourceTerms("MONDO", "CC BY 4.0, attribution", True),
    f"{_GENE_ANNOTATION}__omim_terms": OMIM,
}


def variant_column_terms(variant_column: str) -> Optional[SourceTerms]:
    return VARIANT_COLUMN_TERMS.get(variant_column) or VARIANT_COLUMN_TERMS.get(variant_column.rpartition("__")[0])
