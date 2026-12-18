"""
Which annotation a visitor without a login may be shown (#3038). Showing annotation on an anonymous page redistributes
it, so each source's terms decide: `SOURCE_TERMS`, `VEP_PLUGIN_TERMS` and `VEP_CUSTOM_TERMS` are the table of source ->
terms -> may be shown without a login,
and `anonymous_display_columns()` the VariantGridColumns a public page may draw. A column is shown only if every source
it is filled from allows it (a VEP field through `VEP_COLUMNS`, anything else through `NON_VEP_COLUMN_SOURCES`, a
composite through its members); a column in neither is not shown. VariantGrid's own data about samples (counts, tags,
internal classifications, wikis) is never a column here - `variantopedia/public_access.py` decides what of it is public.

Entries marked "not reviewed" are off until someone has read that source's licence; turning one on is a change here.
"""
from dataclasses import dataclass

from annotation.enums import VEPCustom, VEPPlugin
from annotation.vep_columns import VEP_COLUMNS, VEPColumnDef
from snpdb.models import CompositeColumnMember, VariantGridColumn

ENSEMBL = "ensembl"  # VEP's own output - consequences, HGVS, SIFT/PolyPhen, existing variation


@dataclass(frozen=True)
class SourceTerms:
    terms: str
    anonymous: bool  # may be shown to a visitor without a login


_NOT_REVIEWED = "Not reviewed"

# VEPPlugin and VEPCustom codes overlap (both have 'n'), so each kind of source has its own table
SOURCE_TERMS: dict[str, SourceTerms] = {
    ENSEMBL: SourceTerms("Ensembl: no restrictions on use", True),
    "variant": SourceTerms("The variant's own coordinates and identifiers", True),
    "clingen_allele": SourceTerms("ClinGen Allele Registry: public identifiers", True),
    "clinvar": SourceTerms("NCBI ClinVar: public domain", True),
    "ncbi_gene": SourceTerms("NCBI Gene / RefSeq: public domain", True),
    "hgnc": SourceTerms("HGNC: no restrictions on use", True),
    "uniprot": SourceTerms("UniProt: CC BY 4.0, attribution", True),
    "gnomad": SourceTerms("gnomAD: no restrictions on use", True),
    "hpo": SourceTerms("HPO: free to use with attribution, unmodified", True),
    "mondo": SourceTerms("MONDO: CC BY 4.0, attribution", True),
    "omim": SourceTerms("OMIM: no redistribution without a licence", False),
    "gencc": SourceTerms(_NOT_REVIEWED, False),
    "dbnsfp_gene": SourceTerms("dbNSFP: non-commercial; several components need their own licence", False),
    "annotsv": SourceTerms("AnnotSV: aggregates sources including OMIM", False),
    # Summaries VariantGrid stores outside VEP's own columns
    "spliceai": SourceTerms("Illumina SpliceAI precomputed scores: non-commercial", False),
    "maxentscan": SourceTerms("MaxEntScan: academic use", False),
    "dbnsfp": SourceTerms("dbNSFP: non-commercial; several components need their own licence", False),
}

VEP_PLUGIN_TERMS: dict[VEPPlugin, SourceTerms] = {
    VEPPlugin.AVI: SourceTerms(_NOT_REVIEWED, False),
    VEPPlugin.DBNSFP: SourceTerms("dbNSFP: non-commercial; several components need their own licence", False),
    VEPPlugin.DBSCSNV: SourceTerms("dbscSNV (via dbNSFP): non-commercial", False),
    VEPPlugin.EVE: SourceTerms(_NOT_REVIEWED, False),
    VEPPlugin.GRANTHAM: SourceTerms("Grantham (1974) matrix, computed locally", True),
    VEPPlugin.LOFTOOL: SourceTerms(_NOT_REVIEWED, False),
    VEPPlugin.MASTERMIND: SourceTerms("Genomenon Mastermind: licensed data", False),
    VEPPlugin.MAVEDB: SourceTerms("MaveDB: licence varies by score set", False),
    VEPPlugin.MAXENTSCAN: SourceTerms("MaxEntScan: academic use", False),
    VEPPlugin.NMD: SourceTerms("Computed from Ensembl transcripts", True),
    VEPPlugin.OPEN_TARGETS: SourceTerms("Open Targets: CC0", True),
    VEPPlugin.PROMOTER_AI: SourceTerms("Illumina PromoterAI: non-commercial", False),
    VEPPlugin.PROTVAR: SourceTerms("EMBL-EBI ProtVar: CC BY 4.0, attribution", True),
    VEPPlugin.SPLICEAI: SourceTerms("Illumina SpliceAI precomputed scores: non-commercial", False),
    VEPPlugin.SPLICEREGION: SourceTerms("Computed from Ensembl transcripts", True),
    VEPPlugin.SPLICEVAULT: SourceTerms(_NOT_REVIEWED, False),
    VEPPlugin.UTR_ANNOTATOR: SourceTerms("Computed from Ensembl transcripts", True),
}

VEP_CUSTOM_TERMS: dict[VEPCustom, SourceTerms] = {
    VEPCustom.ALPHAGENOME_SPLICING: SourceTerms("AlphaGenome: non-commercial, not diagnostic", False),
    VEPCustom.COSMIC: SourceTerms("COSMIC: licensed, no redistribution", False),
    VEPCustom.DENOVO_DB: SourceTerms(_NOT_REVIEWED, False),
    VEPCustom.GNOMAD_2: SourceTerms("gnomAD: no restrictions on use", True),
    VEPCustom.GNOMAD_3: SourceTerms("gnomAD: no restrictions on use", True),
    VEPCustom.GNOMAD_4: SourceTerms("gnomAD: no restrictions on use", True),
    VEPCustom.GNOMAD_SV: SourceTerms("gnomAD: no restrictions on use", True),
    VEPCustom.GNOMAD_SV_NAME: SourceTerms("gnomAD: no restrictions on use", True),
    VEPCustom.PHASTCONS_100_WAY: SourceTerms("UCSC conservation tracks: freely available", True),
    VEPCustom.PHASTCONS_30_WAY: SourceTerms("UCSC conservation tracks: freely available", True),
    VEPCustom.PHASTCONS_46_WAY: SourceTerms("UCSC conservation tracks: freely available", True),
    VEPCustom.PHYLOP_100_WAY: SourceTerms("UCSC conservation tracks: freely available", True),
    VEPCustom.PHYLOP_30_WAY: SourceTerms("UCSC conservation tracks: freely available", True),
    VEPCustom.PHYLOP_46_WAY: SourceTerms("UCSC conservation tracks: freely available", True),
    VEPCustom.REPEAT_MASKER: SourceTerms(_NOT_REVIEWED, False),
    VEPCustom.TOPMED: SourceTerms(_NOT_REVIEWED, False),
    VEPCustom.UK10K: SourceTerms(_NOT_REVIEWED, False),
}

_DBNSFP_GENE = "dbnsfp_gene"
_HGNC = "hgnc"
_UNIPROT = "uniprot"

# Columns not filled by VEP, by SOURCE_TERMS key. Composites (cadd, gnomad...) are left out: they follow their members
NON_VEP_COLUMN_SOURCES: dict[str, str] = {
    "variant": "variant",
    "chrom": "variant",
    "position": "variant",
    "ref": "variant",
    "alt": "variant",
    "svlen": "variant",
    "hgvs_g": ENSEMBL,
    "gene_id": ENSEMBL,
    "overlapping_symbols": ENSEMBL,
    "transcript_biotype": ENSEMBL,
    "gene_biotype": ENSEMBL,
    "gene_description": ENSEMBL,
    "gene_symbol": ENSEMBL,
    "clingen_allele": "clingen_allele",
    "refseq_gene_summary": "ncbi_gene",
    "gnomad_hemi_count": "gnomad",
    "gnomad_oe_lof": "gnomad",
    "hpo_terms": "hpo",
    "mondo_terms": "mondo",
    "omim_terms": "omim",
    "gene_disease_moderate_or_above": "gencc",
    "gene_disease_supportive_or_below": "gencc",
    "spliceai_max_ds": "spliceai",
    "maxentscan_percent_diff_ref": "maxentscan",
    "predictions_num_benign": "dbnsfp",
    "predictions_num_pathogenic": "dbnsfp",
    **dict.fromkeys(["clinical_significance", "clinvar_allele_id", "clinvar_clinical_sources",
                     "clinvar_disease_database_name", "clinvar_highest_oncogenicity", "clinvar_highest_pathogenicity",
                     "clinvar_oncogenic_classification", "clinvar_oncogenic_review_status", "clinvar_origin",
                     "clinvar_preferred_disease_name", "clinvar_review_status", "clinvar_somatic_review_status",
                     "clinvar_somatic_tier", "clinvar_variation_id", "conflicting_clinical_significance",
                     "drug_response"], "clinvar"),
    **dict.fromkeys(["synonyms", "hgnc_name", "ccds_ids", "gene_family_tag", "gene_family_description", "hgnc_symbol",
                     "band", "mgi_id", "omim_id", "previous_symbols", "rgd_id", "ucsc_id"], _HGNC),
    **dict.fromkeys(["uniprot_id", "function_from_uniprotkb", "pathway_from_uniprotkb", "uniprot_reactome",
                     "tissue_specificity_from_uniprotkb"], _UNIPROT),
    **dict.fromkeys(["essential_gene_crispr", "essential_gene_crispr2", "essential_gene_gene_trap",
                     "expression_egenetics", "expression_gnf_atlas", "gene_damage_index_phred",
                     "gene_damage_index_score", "gene_indispensability_pred", "gene_indispensability_score", "ghis",
                     "gnomad_pli", "gnomad_pnull", "gnomad_prec", "go_biological_process", "go_cellular_component",
                     "go_molecular_function", "gwas_trait_association", "hipred_prediction", "hipred_score",
                     "interactions_biogrid", "interactions_consensus_pathdb", "loftool", "pathway_biocarta_full",
                     "pathway_consensus_pathdb", "pathway_kegg_full", "pathway_kegg_id", "phi", "prec"],
                    _DBNSFP_GENE),
}

# VariantGrid's own data, whose public part public_access works out from what is shared - never shown as a column
INTERNAL_COLUMNS = frozenset({
    "Sample", "classifications", "db_zygosity", "gene_symbol_wiki", "internally_classified",
    "internally_classified_labs", "internally_classified_somatic", "max_internal_classification",
    "max_internal_somatic_classification", "tags", "tags_global", "total_db_het", "total_db_hom", "total_db_ref",
    "total_db_unk", "variant_wiki",
})


def vep_column_terms(c: VEPColumnDef) -> SourceTerms:
    if c.vep_plugin:
        return VEP_PLUGIN_TERMS[c.vep_plugin]
    if c.vep_custom:
        return VEP_CUSTOM_TERMS[c.vep_custom]
    return SOURCE_TERMS[ENSEMBL]


def _column_terms() -> dict[str, list[SourceTerms]]:
    """ grid_column_name -> the terms of every source that fills it """
    terms: dict[str, list[SourceTerms]] = {}
    for c in VEP_COLUMNS:
        for vgc in c.variant_grid_columns:
            terms.setdefault(vgc, []).append(vep_column_terms(c))
    for vgc, source in NON_VEP_COLUMN_SOURCES.items():
        terms.setdefault(vgc, []).append(SOURCE_TERMS[source])
    return terms


def _annotsv_column(grid_column_name: str) -> bool:
    return grid_column_name.startswith("annotsv_")


def anonymous_display_columns() -> frozenset[str]:
    """ grid_column_names a page for visitors without a login may draw """
    anonymous = set()
    for vgc, terms in _column_terms().items():
        if _annotsv_column(vgc):
            terms = [SOURCE_TERMS["annotsv"]]
        if all(t.anonymous for t in terms):
            anonymous.add(vgc)

    members_by_composite: dict[str, set[str]] = {}
    for composite_id, column_id in CompositeColumnMember.objects.values_list("composite_id", "column_id"):
        members_by_composite.setdefault(composite_id, set()).add(column_id)
    anonymous.update(composite for composite, members in members_by_composite.items() if members <= anonymous)
    return frozenset(anonymous)


def unreviewed_columns() -> list[str]:
    """ VariantGridColumns no source is recorded for - each needs a NON_VEP_COLUMN_SOURCES or INTERNAL_COLUMNS entry """
    known = _column_terms().keys() | INTERNAL_COLUMNS
    composites = set(CompositeColumnMember.objects.values_list("composite_id", flat=True))
    return sorted(vgc for vgc in VariantGridColumn.objects.values_list("pk", flat=True)
                  if vgc not in known and vgc not in composites and not _annotsv_column(vgc))
