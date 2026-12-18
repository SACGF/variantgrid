"""
Which annotation a visitor without a login may be shown (#3038). Showing annotation on an anonymous page redistributes
it, so each source's terms decide, and `anonymous_display_columns()` gives the VariantGridColumns a public page may
draw. A column is shown only if every source it is filled from allows it. Its sources are found from what already
describes the column: a VEP field's plugin or custom file (`VEP_COLUMNS`), the inputs of a column the VEP inserter
calculates (`CALCULATED_COLUMN_INPUTS`), otherwise the model its `variant_column` path reads (`PATH_TERMS`); a
composite follows its members. A column none of these covers is not shown. VariantGrid's own data about samples
(counts, tags, internal classifications, wikis) is never a column here - `variantopedia/public_access.py` decides what
of it is public.

Entries marked "not reviewed" are off until someone has read that source's licence; turning one on is a change here.
"""
from dataclasses import dataclass

from annotation.enums import VEPCustom, VEPPlugin
from annotation.vep_columns import CALCULATED_COLUMN_INPUTS, VEP_COLUMNS, VEPColumnDef
from snpdb.models import CompositeColumnMember, VariantGridColumn


@dataclass(frozen=True)
class SourceTerms:
    terms: str
    anonymous: bool  # may be shown to a visitor without a login


NOT_REVIEWED = SourceTerms("Not reviewed", False)
ENSEMBL = SourceTerms("Ensembl: no restrictions on use", True)  # VEP's own output, gene and transcript models
COMPUTED_FROM_ENSEMBL = SourceTerms("Computed from Ensembl transcripts", True)
VARIANT = SourceTerms("The variant's own coordinates and identifiers", True)
CLINVAR = SourceTerms("NCBI ClinVar: public domain", True)
HGNC = SourceTerms("HGNC: no restrictions on use", True)
GNOMAD = SourceTerms("gnomAD: no restrictions on use", True)
UCSC_CONSERVATION = SourceTerms("UCSC conservation tracks: freely available", True)
DBNSFP = SourceTerms("dbNSFP: non-commercial; several components need their own licence", False)
ANNOTSV = SourceTerms("AnnotSV: aggregates sources including OMIM", False)

VEP_PLUGIN_TERMS: dict[VEPPlugin, SourceTerms] = {
    VEPPlugin.AVI: NOT_REVIEWED,
    VEPPlugin.DBNSFP: DBNSFP,
    VEPPlugin.DBSCSNV: SourceTerms("dbscSNV (via dbNSFP): non-commercial", False),
    VEPPlugin.EVE: NOT_REVIEWED,
    VEPPlugin.GRANTHAM: SourceTerms("Grantham (1974) matrix, computed locally", True),
    VEPPlugin.LOFTOOL: NOT_REVIEWED,
    VEPPlugin.MASTERMIND: SourceTerms("Genomenon Mastermind: licensed data", False),
    VEPPlugin.MAVEDB: SourceTerms("MaveDB: licence varies by score set", False),
    VEPPlugin.MAXENTSCAN: SourceTerms("MaxEntScan: academic use", False),
    VEPPlugin.NMD: COMPUTED_FROM_ENSEMBL,
    VEPPlugin.OPEN_TARGETS: SourceTerms("Open Targets: CC0", True),
    VEPPlugin.PROMOTER_AI: SourceTerms("Illumina PromoterAI: non-commercial", False),
    VEPPlugin.PROTVAR: SourceTerms("EMBL-EBI ProtVar: CC BY 4.0, attribution", True),
    VEPPlugin.SPLICEAI: SourceTerms("Illumina SpliceAI precomputed scores: non-commercial", False),
    VEPPlugin.SPLICEREGION: COMPUTED_FROM_ENSEMBL,
    VEPPlugin.SPLICEVAULT: NOT_REVIEWED,
    VEPPlugin.UTR_ANNOTATOR: COMPUTED_FROM_ENSEMBL,
}

VEP_CUSTOM_TERMS: dict[VEPCustom, SourceTerms] = {
    VEPCustom.ALPHAGENOME_SPLICING: SourceTerms("AlphaGenome: non-commercial, not diagnostic", False),
    VEPCustom.COSMIC: SourceTerms("COSMIC: licensed, no redistribution", False),
    VEPCustom.DENOVO_DB: NOT_REVIEWED,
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
    VEPCustom.REPEAT_MASKER: NOT_REVIEWED,
    VEPCustom.TOPMED: NOT_REVIEWED,
    VEPCustom.UK10K: NOT_REVIEWED,
}

_GENE_VERSION = "variantannotation__transcript_version__gene_version"
_GENE_ANNOTATION = "variantannotation__gene__geneannotation"

# Columns VEP doesn't fill, by their variant_column: a key is a whole path, or a relation whose every field it covers.
# A relation's field reached through a further relation doesn't match it, so a new relation needs its own entry
PATH_TERMS: dict[str, SourceTerms] = {
    "id": VARIANT,
    "svlen": VARIANT,
    "locus": VARIANT,
    "locus__contig": VARIANT,
    "locus__ref": VARIANT,
    "alt": VARIANT,
    "variantallele__allele__clingen_allele": SourceTerms("ClinGen Allele Registry: public identifiers", True),
    "clinvar": CLINVAR,
    "variantannotation__gene__identifier": ENSEMBL,
    "variantannotation__gene__summary": SourceTerms("NCBI Gene / RefSeq: public domain", True),
    "variantannotation__transcript_version": ENSEMBL,
    _GENE_VERSION: ENSEMBL,
    f"{_GENE_VERSION}__gene_symbol": ENSEMBL,
    f"{_GENE_VERSION}__hgnc": HGNC,
    f"{_GENE_VERSION}__hgnc__gene_symbol": HGNC,
    f"{_GENE_VERSION}__hgnc__uniprot": SourceTerms("UniProt: CC BY 4.0, attribution", True),
    f"{_GENE_ANNOTATION}__dbnsfp_gene": DBNSFP,
    f"{_GENE_ANNOTATION}__gene_disease_moderate_or_above": NOT_REVIEWED,  # GenCC
    f"{_GENE_ANNOTATION}__gene_disease_supportive_or_below": NOT_REVIEWED,  # GenCC
    f"{_GENE_ANNOTATION}__gnomad_oe_lof": GNOMAD,
    f"{_GENE_ANNOTATION}__hpo_terms": SourceTerms("HPO: free to use with attribution, unmodified", True),
    f"{_GENE_ANNOTATION}__mondo_terms": SourceTerms("MONDO: CC BY 4.0, attribution", True),
    f"{_GENE_ANNOTATION}__omim_terms": SourceTerms("OMIM: no redistribution without a licence", False),
}

# VariantGrid's own data, whose public part public_access works out from what is shared - never shown as a column
INTERNAL_COLUMNS = frozenset({
    "Sample", "classifications", "db_zygosity", "gene_symbol_wiki", "internally_classified",
    "internally_classified_labs", "internally_classified_somatic", "max_internal_classification",
    "max_internal_somatic_classification", "tags", "tags_global", "total_db_het", "total_db_hom", "total_db_ref",
    "total_db_unk", "variant_wiki",
})


def _vep_column_terms(c: VEPColumnDef) -> SourceTerms:
    if c.vep_plugin:
        return VEP_PLUGIN_TERMS[c.vep_plugin]
    if c.vep_custom:
        return VEP_CUSTOM_TERMS[c.vep_custom]
    return ENSEMBL


def _path_terms(variant_column: str) -> list[SourceTerms]:
    relation = variant_column.rpartition("__")[0]
    if terms := PATH_TERMS.get(variant_column) or PATH_TERMS.get(relation):
        return [terms]
    return []


def _column_terms() -> dict[str, list[SourceTerms]]:
    """ grid_column_name -> the terms of every source that fills it """
    terms: dict[str, list[SourceTerms]] = {}
    for c in VEP_COLUMNS:
        for vgc in c.variant_grid_columns:
            terms.setdefault(vgc, []).append(_vep_column_terms(c))
    for vgc, variant_column in VariantGridColumn.objects.exclude(pk__in=INTERNAL_COLUMNS).values_list("pk",
                                                                                                    "variant_column"):
        if vgc.startswith("annotsv_"):
            terms[vgc] = [ANNOTSV]
        elif vgc not in terms and (path_terms := _path_terms(variant_column)):
            terms[vgc] = path_terms
    for vgc, inputs in CALCULATED_COLUMN_INPUTS.items():
        # An input no source is known for leaves the column hidden
        terms[vgc] = [t for i in inputs for t in terms.get(i, [NOT_REVIEWED])]
    return terms


def anonymous_display_columns() -> frozenset[str]:
    """ grid_column_names a page for visitors without a login may draw """
    anonymous = {vgc for vgc, terms in _column_terms().items() if all(t.anonymous for t in terms)}

    members_by_composite: dict[str, set[str]] = {}
    for composite_id, column_id in CompositeColumnMember.objects.values_list("composite_id", "column_id"):
        members_by_composite.setdefault(composite_id, set()).add(column_id)
    anonymous.update(composite for composite, members in members_by_composite.items() if members <= anonymous)
    return frozenset(anonymous)


def unreviewed_columns() -> list[str]:
    """ VariantGridColumns no source is recorded for - each needs a PATH_TERMS or INTERNAL_COLUMNS entry """
    known = _column_terms().keys() | INTERNAL_COLUMNS
    composites = set(CompositeColumnMember.objects.values_list("composite_id", flat=True))
    return sorted(vgc for vgc in VariantGridColumn.objects.values_list("pk", flat=True)
                  if vgc not in known and vgc not in composites)
