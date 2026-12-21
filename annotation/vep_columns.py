"""
The VEP column registry: `VEP_COLUMNS`, one `VEPColumnDef` per VEP CSQ / plugin / custom output field, saying which
VariantGridColumn(s) it fills, how its value is formatted, and which builds, pipeline types and columns / VEP /
COSMIC / gnomAD versions it applies to. `filter_for` is the one selector the VEP command builder, the inserter and
the annotation descriptions page share; given a `VEPConfig` it also drops defs whose plugin or custom data file the
deployment hasn't configured. `CALCULATED_COLUMN_INPUTS` names the columns the inserter works out from these. To
add a column to builds already annotated, gate it on min_columns_version / min_vep_version at the existing version
rather than bumping columns_version, or `annotation_backfill_columns` can't fill it.
"""
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from typing import Optional, Union

from annotation import vep_field_formatters as fmt
from annotation.enums import (
    ALoFTPrediction,
    ColumnAnnotationCategory,
    FATHMMPrediction,
    MetaRNNPrediction,
    MutationAssessorPrediction,
    MutationTasterPrediction,
    PathogenicityImpact,
    Polyphen2Prediction,
    PrimateAIPrediction,
    VariantAnnotationPipelineType,
    VEPCustom,
    VEPPlugin,
)
from annotation.pathogenicity_predictions import PREDICTION_INPUT_COLUMNS
from annotation.vep_config import VEPConfig
from library.genomics.vcf_enums import VariantClass


@dataclass(frozen=True)
class VEPColumnDef:
    """ Maps a VEP CSQ / plugin / custom output field -> one or more VariantGridColumn destinations.
        Empty `genome_builds` / `pipeline_types` mean "applies to all". """

    source_field: Optional[str]
    variant_grid_columns: tuple[str, ...]
    category: ColumnAnnotationCategory
    vep_plugin: Optional[VEPPlugin] = None
    vep_custom: Optional[VEPCustom] = None
    source_field_has_custom_prefix: bool = False
    genome_builds: frozenset[str] = frozenset()
    pipeline_types: frozenset[VariantAnnotationPipelineType] = frozenset()
    min_columns_version: Optional[int] = None
    max_columns_version: Optional[int] = None
    min_vep_version: Optional[int] = None
    max_vep_version: Optional[int] = None
    min_cosmic_version: Optional[int] = None
    max_cosmic_version: Optional[int] = None
    gnomad4_minor_version: Optional[str] = None
    summary_stats: Optional[str] = None
    source_field_processing_description: Optional[str] = None
    formatter: Optional[Callable] = None   # value -> value cleaning for this column
    # What the stored value joins multiple values with - VEP's own '&', or whatever a plugin uses.
    # The grid cell splits on it so a multi-value cell reads as a list (@see VariantGridFormat.separated)
    separator: Optional[str] = None

    @property
    def vep_info_field(self) -> Optional[str]:
        """ Replicates ColumnVEPField.vep_info_field. """
        vif = self.source_field
        if self.vep_custom and self.source_field_has_custom_prefix:
            prefix = self.vep_custom.label
            vif = f"{prefix}_{vif}" if vif else prefix
        return vif

    @property
    def columns_version_description(self) -> str:
        limits = []
        if self.min_columns_version:
            limits.append(f"column version >= {self.min_columns_version}")
        if self.max_columns_version:
            limits.append(f"column version <= {self.max_columns_version}")
        return " and ".join(limits)

    def applies_to(
        self,
        *,
        genome_build_name: Optional[str] = None,
        pipeline_type: Optional[VariantAnnotationPipelineType] = None,
        columns_version: Optional[int] = None,
        vep_version: Optional[int] = None,
        cosmic_version: Optional[int] = None,
        gnomad4_minor_version: Optional[str] = None,
    ) -> bool:
        if genome_build_name is not None and self.genome_builds and genome_build_name not in self.genome_builds:
            return False
        if pipeline_type is not None and self.pipeline_types and pipeline_type not in self.pipeline_types:
            return False
        if columns_version is not None:
            if self.min_columns_version is not None and columns_version < self.min_columns_version:
                return False
            if self.max_columns_version is not None and columns_version > self.max_columns_version:
                return False
        if vep_version is not None:
            if self.min_vep_version is not None and vep_version < self.min_vep_version:
                return False
            if self.max_vep_version is not None and vep_version > self.max_vep_version:
                return False
        if cosmic_version is not None:
            if self.min_cosmic_version is not None and cosmic_version < self.min_cosmic_version:
                return False
            if self.max_cosmic_version is not None and cosmic_version > self.max_cosmic_version:
                return False
        if gnomad4_minor_version is not None and self.gnomad4_minor_version is not None \
                and gnomad4_minor_version != self.gnomad4_minor_version:
            return False
        return True


# --- Family helpers -----------------------------------------------------------
# Each helper is a thin wrapper around VEPColumnDef(...) that pre-fills the
# defaults shared by a family of rows. Callers can override any default by
# passing it as a keyword argument (the override wins via dict.update).

GRCH37 = frozenset({'GRCh37'})
GRCH38 = frozenset({'GRCh38'})
GRCH37_38 = frozenset({'GRCh37', 'GRCh38'})
GRCH38_T2T = frozenset({'GRCh38', 'T2T-CHM13v2.0'})
GRCH37_38_T2T = frozenset({'GRCh37', 'GRCh38', 'T2T-CHM13v2.0'})
STANDARD = frozenset({VariantAnnotationPipelineType.STANDARD})
STRUCTURAL = frozenset({VariantAnnotationPipelineType.STRUCTURAL_VARIANT})

_ALOFT_DESC = 'Most damaging transcript prediction chosen, and Ensembl transcript stored.'
_GNOMAD2_AF_DESC = '(exome_AC+genome_AC)/(exome_AN+genome_AN)'
_INDEL_MAX_DESC = 'max() for indels'
_PTC_DESC = 'Calculated from HGVSp / Protein_position and transcript exon geometry, not a VEP field.'

# Choice / most-damaging formatters that need a damage enum as argument. The simpler
# shared factory instances (format_pick_highest_float etc.) live in vep_field_formatters.
_format_impact = fmt.get_choice_formatter_func(PathogenicityImpact.CHOICES)
_format_variant_class = fmt.get_choice_formatter_func(VariantClass.choices)
_format_aloft_pred = fmt.get_choice_formatter_func(ALoFTPrediction.choices, empty_values=["."])

# Per-vgc ALoFT formatters, shared by the v2-3 (_aloft) and v4 (_aloft_v4) families.
_ALOFT_FORMATTERS: dict[str, Callable] = {
    'aloft_prob_tolerant': fmt.format_empty_as_none,
    'aloft_prob_recessive': fmt.format_empty_as_none,
    'aloft_prob_dominant': fmt.format_empty_as_none,
    'aloft_pred': _format_aloft_pred,
    'aloft_high_confidence': fmt.format_aloft_high_confidence,
    'aloft_ensembl_transcript': fmt.format_empty_as_none,
}


def _to_vgc_tuple(vgc: Union[str, tuple[str, ...]]) -> tuple[str, ...]:
    return (vgc,) if isinstance(vgc, str) else tuple(vgc)


def _dbnsfp_v2(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ DBNSFP plugin, GRCh37/38, columns_version >= 2, pathogenicity bucket. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        "vep_plugin": VEPPlugin.DBNSFP,
        "genome_builds": GRCH37_38,
        "pipeline_types": STANDARD,
        "min_columns_version": 2,
        **overrides,
    })


def _dbnsfp_v1_most_damaging(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ DBNSFP plugin, columns_version == 1 (max), 'Most damaging' processing. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        "vep_plugin": VEPPlugin.DBNSFP,
        "pipeline_types": STANDARD,
        "max_columns_version": 1,
        "source_field_processing_description": 'Most damaging',
        **overrides,
    })


def _aloft(source_field: str, vgc, **overrides) -> VEPColumnDef:
    overrides.setdefault("formatter", _ALOFT_FORMATTERS[vgc])
    return _dbnsfp_v2(source_field, vgc, source_field_processing_description=_ALOFT_DESC, **overrides)


def _dbnsfp_v4(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ DBNSFP plugin, GRCh37/38/T2T, columns_version >= 4 (dbNSFP 5.3.1a),
        pathogenicity bucket. Defaults to the numeric-collapse formatter shared by the
        *_score family; pred / rankscore rows override with formatter= (None for rankscores). """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        "vep_plugin": VEPPlugin.DBNSFP,
        "genome_builds": GRCH37_38_T2T,
        "pipeline_types": STANDARD,
        "min_columns_version": 4,
        "formatter": fmt.format_pick_highest_float,
        **overrides,
    })


def _aloft_v4(source_field: str, vgc) -> VEPColumnDef:
    return _dbnsfp_v4(source_field, vgc, source_field_processing_description=_ALOFT_DESC,
                      formatter=_ALOFT_FORMATTERS[vgc])


def _gnomad4(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ gnomAD v4, custom prefix, GRCh38 + T2T, columns_version >= 3. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.FREQUENCY_DATA,
        "vep_custom": VEPCustom.GNOMAD_4,
        "source_field_has_custom_prefix": True,
        "genome_builds": GRCH38_T2T,
        "pipeline_types": STANDARD,
        "min_columns_version": 3,
        **overrides,
    })


def _gnomad3(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ gnomAD v3, custom prefix, GRCh38, columns_version <= 2. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.FREQUENCY_DATA,
        "vep_custom": VEPCustom.GNOMAD_3,
        "source_field_has_custom_prefix": True,
        "genome_builds": GRCH38,
        "pipeline_types": STANDARD,
        "max_columns_version": 2,
        **overrides,
    })


def _gnomad2_grch37(source_field: str, vgc, *, desc: Optional[str] = None,
                    **overrides) -> VEPColumnDef:
    """ gnomAD v2, custom prefix, GRCh37 only. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.FREQUENCY_DATA,
        "vep_custom": VEPCustom.GNOMAD_2,
        "source_field_has_custom_prefix": True,
        "genome_builds": GRCH37,
        "pipeline_types": STANDARD,
        "source_field_processing_description": desc,
        **overrides,
    })


def _utr_annotator(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ UTRAnnotator plugin, GRCh37/38 (no T2T uORF data). Added to versions already in use rather than
        with a columns_version bump (see VariantAnnotationVersion.backfilled_utr_avi_splicevault), so it is
        gated at the columns_version they hold. VEP 112 renamed its uORF stop codon consequences. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.SEQUENCE,
        "vep_plugin": VEPPlugin.UTR_ANNOTATOR,
        "genome_builds": GRCH37_38,
        "pipeline_types": STANDARD,
        "min_columns_version": 5,
        "min_vep_version": 112,
        **overrides,
    })


def _splicevault(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ SpliceVault plugin, GRCh37/38, added to versions in use like _utr_annotator. The plugin only
        matches a transcript whose stable_id is in the data file, so RefSeq builds need the file
        converted to MANE RefSeq ids (annotation/splicevault.py). """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        "vep_plugin": VEPPlugin.SPLICEVAULT,
        "genome_builds": GRCH37_38,
        "pipeline_types": STANDARD,
        "min_columns_version": 5,
        "min_vep_version": 112,
        **overrides,
    })


def _avi(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ AVI (AlphaGenome Variant Impact) plugin: GRCh38 SNVs, added to versions in use like
        _utr_annotator. Matched on position and allele, so it works with --refseq. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        "vep_plugin": VEPPlugin.AVI,
        "genome_builds": GRCH38,
        "pipeline_types": STANDARD,
        "min_columns_version": 5,
        "min_vep_version": 116,
        **overrides,
    })


def _gnomad_sv(source_field: str, vgc, **overrides) -> VEPColumnDef:
    """ gnomAD SV, custom prefix, structural-variant pipeline. genome_builds varies. """
    return VEPColumnDef(**{
        "source_field": source_field,
        "variant_grid_columns": _to_vgc_tuple(vgc),
        "category": ColumnAnnotationCategory.FREQUENCY_DATA,
        "vep_custom": VEPCustom.GNOMAD_SV,
        "source_field_has_custom_prefix": True,
        "pipeline_types": STRUCTURAL,
        **overrides,
    })


VEP_COLUMNS: tuple[VEPColumnDef, ...] = (
    # ---------- Aloft (DBNSFP, GRCh37/38, v2-3) ----------------------------
    _aloft('Ensembl_transcriptid', 'aloft_ensembl_transcript', max_columns_version=3),
    _aloft('Aloft_Confidence',     'aloft_high_confidence',    max_columns_version=3),
    _aloft('Aloft_pred',           'aloft_pred',               max_columns_version=3),
    _aloft('Aloft_prob_Dominant',  'aloft_prob_dominant',      max_columns_version=3),
    _aloft('Aloft_prob_Recessive', 'aloft_prob_recessive',     max_columns_version=3),
    _aloft('Aloft_prob_Tolerant',  'aloft_prob_tolerant',      max_columns_version=3),

    # ---------- DBNSFP rankscore family (v2-3, GRCh37/38) ------------------
    _dbnsfp_v2('AlphaMissense_rankscore', 'alphamissense_rankscore', min_columns_version=3, max_columns_version=3),
    _dbnsfp_v2('BayesDel_noAF_rankscore', 'bayesdel_noaf_rankscore', max_columns_version=3),
    _dbnsfp_v2('CADD_raw_rankscore',      'cadd_raw_rankscore',      max_columns_version=3),
    _dbnsfp_v2('ClinPred_rankscore',      'clinpred_rankscore',      max_columns_version=3),
    _dbnsfp_v2('MetaLR_rankscore',        'metalr_rankscore',        max_columns_version=3),
    _dbnsfp_v2('REVEL_rankscore',         'revel_rankscore',         max_columns_version=3),
    _dbnsfp_v2('VEST4_rankscore',         'vest4_rankscore',         max_columns_version=3),

    # ---------- DBNSFP "Most damaging" (columns_version == 1) --------------
    _dbnsfp_v1_most_damaging('FATHMM_pred',           'fathmm_pred_most_damaging',
                             formatter=fmt.get_most_damaging_func(FATHMMPrediction)),
    _dbnsfp_v1_most_damaging('MutationAssessor_pred', 'mutation_assessor_pred_most_damaging',
                             formatter=fmt.get_most_damaging_func(MutationAssessorPrediction)),
    _dbnsfp_v1_most_damaging('MutationTaster_pred',   'mutation_taster_pred_most_damaging',
                             formatter=fmt.get_most_damaging_func(MutationTasterPrediction)),
    _dbnsfp_v1_most_damaging('Polyphen2_HVAR_pred',   'polyphen2_hvar_pred_most_damaging',
                             formatter=fmt.get_most_damaging_func(Polyphen2Prediction)),

    # ---------- DBNSFP misc (no helper fits) -------------------------------
    VEPColumnDef(
        source_field='CADD_phred',
        variant_grid_columns=('cadd_phred',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.DBNSFP,
        pipeline_types=STANDARD,
        max_columns_version=1,
    ),
    VEPColumnDef(
        source_field='REVEL_score',
        variant_grid_columns=('revel_score',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.DBNSFP,
        pipeline_types=STANDARD,
        max_columns_version=1,
    ),
    VEPColumnDef(
        source_field='GERP++_RS',
        variant_grid_columns=('gerp_pp_rs',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_plugin=VEPPlugin.DBNSFP,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        max_columns_version=3,
    ),
    VEPColumnDef(
        source_field='Interpro_domain',
        variant_grid_columns=('interpro_domain',),
        category=ColumnAnnotationCategory.PROTEIN_DOMAINS,
        separator=fmt.VEP_SEPARATOR,
        vep_plugin=VEPPlugin.DBNSFP,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        max_columns_version=3,
        formatter=fmt.remove_empty_multiples,
    ),

    # ---------- DBNSFP v4 (dbNSFP 5.3.1a, GRCh37/38/T2T, columns_version >= 4) ----------
    # ALoFT
    _aloft_v4('Ensembl_transcriptid', 'aloft_ensembl_transcript'),
    _aloft_v4('Aloft_Confidence',     'aloft_high_confidence'),
    _aloft_v4('Aloft_pred',           'aloft_pred'),
    _aloft_v4('Aloft_prob_Dominant',  'aloft_prob_dominant'),
    _aloft_v4('Aloft_prob_Recessive', 'aloft_prob_recessive'),
    _aloft_v4('Aloft_prob_Tolerant',  'aloft_prob_tolerant'),

    # Rankscores carried forward - no formatter (rankscores are stored raw)
    _dbnsfp_v4('AlphaMissense_rankscore', 'alphamissense_rankscore', formatter=None),
    _dbnsfp_v4('BayesDel_noAF_rankscore', 'bayesdel_noaf_rankscore', formatter=None),
    _dbnsfp_v4('CADD_raw_rankscore',      'cadd_raw_rankscore',      formatter=None),
    _dbnsfp_v4('ClinPred_rankscore',      'clinpred_rankscore',      formatter=None),
    _dbnsfp_v4('MetaLR_rankscore',        'metalr_rankscore',        formatter=None),
    _dbnsfp_v4('REVEL_rankscore',         'revel_rankscore',         formatter=None),
    _dbnsfp_v4('VEST4_rankscore',         'vest4_rankscore',         formatter=None),

    # Raw scores + predictions newly extracted at v4 (scores inherit format_pick_highest_float;
    # pred rows override with their choice / most-damaging formatter).
    _dbnsfp_v4('AlphaMissense_pred',         'alphamissense_pred', formatter=fmt.format_alphamissense_pred),
    _dbnsfp_v4('AlphaMissense_score',        'alphamissense_score'),
    _dbnsfp_v4('BayesDel_noAF_score',        'bayesdel_noaf_score'),
    _dbnsfp_v4('CADD_phred',                 'cadd_phred'),
    _dbnsfp_v4('CADD_raw',                   'cadd_raw'),
    _dbnsfp_v4('ClinPred_pred',              'clinpred_pred', formatter=None),
    _dbnsfp_v4('ClinPred_score',             'clinpred_score'),
    _dbnsfp_v4('MPC_score',                  'mpc_score'),
    _dbnsfp_v4('MetaRNN_pred',               'metarnn_pred',
               formatter=fmt.get_most_damaging_func(MetaRNNPrediction)),
    _dbnsfp_v4('MetaRNN_score',              'metarnn_score'),
    _dbnsfp_v4('MutPred2_score',             'mutpred2_score'),
    _dbnsfp_v4('MutPred2_top5_mechanisms',   'mutpred2_top5_mechanisms', formatter=fmt.remove_empty_multiples,
               separator=fmt.VEP_SEPARATOR),
    _dbnsfp_v4('PrimateAI_pred',             'primateai_pred',
               formatter=fmt.get_most_damaging_func(PrimateAIPrediction)),
    _dbnsfp_v4('PrimateAI_score',            'primateai_score'),
    _dbnsfp_v4('REVEL_score',                'revel_score'),
    _dbnsfp_v4('VARITY_ER_score',            'varity_er_score'),
    _dbnsfp_v4('VARITY_R_score',             'varity_r_score'),
    _dbnsfp_v4('VEST4_score',                'vest4_score'),

    # Conservation + protein domains carried forward across all 3 builds
    VEPColumnDef(
        source_field='GERP++_RS',
        variant_grid_columns=('gerp_pp_rs',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_plugin=VEPPlugin.DBNSFP,
        genome_builds=GRCH37_38_T2T,
        pipeline_types=STANDARD,
        min_columns_version=4,
    ),
    VEPColumnDef(
        source_field='Interpro_domain',
        variant_grid_columns=('interpro_domain',),
        category=ColumnAnnotationCategory.PROTEIN_DOMAINS,
        separator=fmt.VEP_SEPARATOR,
        vep_plugin=VEPPlugin.DBNSFP,
        genome_builds=GRCH37_38_T2T,
        pipeline_types=STANDARD,
        min_columns_version=4,
        formatter=fmt.remove_empty_multiples,
    ),

    # ---------- gnomAD v4 (GRCh38 + T2T, columns_version >= 3) -------------
    _gnomad4('AC',                  'gnomad_ac'),
    _gnomad4('AF',                  'gnomad_af'),
    _gnomad4('AN',                  'gnomad_an'),
    _gnomad4('AF_afr',              'gnomad_afr_af'),
    _gnomad4('AF_amr',              'gnomad_amr_af'),
    _gnomad4('AF_asj',              'gnomad_asj_af'),
    _gnomad4('AF_eas',              'gnomad_eas_af'),
    _gnomad4('faf95',               'gnomad_faf95',           genome_builds=GRCH38),
    _gnomad4('faf99',               'gnomad_faf99',           genome_builds=GRCH38),
    _gnomad4('fafmax_faf95_max',    'gnomad_fafmax_faf95_max'),
    _gnomad4('fafmax_faf99_max',    'gnomad_fafmax_faf99_max'),
    # gnomad_filtered=1 auto-converts to bool; the FILTER-sourced def needs text parsing.
    _gnomad4('gnomad_filtered',     'gnomad_filtered',        gnomad4_minor_version='4.0'),
    _gnomad4('FILTER',              'gnomad_filtered',        gnomad4_minor_version='4.1',
             formatter=fmt.gnomad_filtered_func),
    _gnomad4('AF_fin',              'gnomad_fin_af'),
    _gnomad4('nhomalt',             'gnomad_hom_alt'),
    _gnomad4('AF_mid',              'gnomad_mid_af'),
    _gnomad4('AF_nfe',              'gnomad_nfe_af'),
    _gnomad4('non_par',             'gnomad_non_par',
             source_field_processing_description='nonpar from genomes',
             formatter=fmt.format_empty_as_none),
    _gnomad4('AF_remaining',        'gnomad_oth_af'),
    _gnomad4('grpmax',              'gnomad_popmax',          formatter=str.upper),
    _gnomad4('AC_grpmax',           'gnomad_popmax_ac'),
    _gnomad4('AF_grpmax',           'gnomad_popmax_af'),
    _gnomad4('AN_grpmax',           'gnomad_popmax_an'),
    _gnomad4('AF_sas',              'gnomad_sas_af'),
    _gnomad4('AC_XY',               'gnomad_xy_ac'),
    _gnomad4('AF_XY',               'gnomad_xy_af'),
    _gnomad4('AN_XY',               'gnomad_xy_an'),

    # ---------- gnomAD v3 (GRCh38, columns_version <= 2) -------------------
    _gnomad3('AC',                  'gnomad_ac'),
    _gnomad3('AF',                  'gnomad_af'),
    _gnomad3('AN',                  'gnomad_an'),
    _gnomad3('AF-afr',              'gnomad_afr_af'),
    _gnomad3('AF-amr',              'gnomad_amr_af'),
    _gnomad3('AF-asj',              'gnomad_asj_af'),
    _gnomad3('AF-eas',              'gnomad_eas_af'),
    _gnomad3('FILTER',              'gnomad_filtered',        formatter=fmt.gnomad_filtered_func),
    _gnomad3('AF-fin',              'gnomad_fin_af'),
    _gnomad3('nhomalt',             'gnomad_hom_alt'),
    _gnomad3('AF-nfe',              'gnomad_nfe_af'),
    _gnomad3('AF-oth',              'gnomad_oth_af'),
    _gnomad3('popmax',              'gnomad_popmax',          formatter=str.upper),
    _gnomad3('AC_popmax',           'gnomad_popmax_ac'),
    _gnomad3('AF_popmax',           'gnomad_popmax_af'),
    _gnomad3('AN_popmax',           'gnomad_popmax_an'),
    _gnomad3('nhomalt_popmax',      'gnomad_popmax_hom_alt'),
    _gnomad3('AF-sas',              'gnomad_sas_af'),

    # ---------- gnomAD v2 (GRCh37) -----------------------------------------
    _gnomad2_grch37('AC',           'gnomad_ac',     desc='Sum of exome AC + genome AC'),
    _gnomad2_grch37('AF',           'gnomad_af',     desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('AN',           'gnomad_an',     desc='Sum of exome AN + genome AN'),
    _gnomad2_grch37('AF_afr',       'gnomad_afr_af', desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('AF_amr',       'gnomad_amr_af', desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('AF_asj',       'gnomad_asj_af', desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('AF_eas',       'gnomad_eas_af', desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('gnomad_filtered', 'gnomad_filtered',
                    desc='Filtered in either exome or genomes VCF'),
    _gnomad2_grch37('AF_fin',       'gnomad_fin_af', desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('nhomalt',      'gnomad_hom_alt', desc='exome_nhomalt + genome_nhomalt'),
    _gnomad2_grch37('AF_nfe',       'gnomad_nfe_af', desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('nonpar',       'gnomad_non_par', desc='nonpar from genomes',
                    formatter=fmt.format_empty_as_none),
    _gnomad2_grch37('AF_oth',       'gnomad_oth_af'),
    _gnomad2_grch37('popmax',       'gnomad_popmax', formatter=str.upper),
    _gnomad2_grch37('AC_popmax',    'gnomad_popmax_ac',
                    desc='Sum of exome AC_popmax + genome AC_popmax'),
    _gnomad2_grch37('AF_popmax',    'gnomad_popmax_af',
                    desc='Re-calculated from max (exome_AC+genome_AC)/(exome_AN+genome_AN)'),
    _gnomad2_grch37('AN_popmax',    'gnomad_popmax_an',
                    desc='Sum of exome AN_popmax + genome AN_popmax'),
    _gnomad2_grch37('AF_sas',       'gnomad_sas_af', desc=_GNOMAD2_AF_DESC),
    _gnomad2_grch37('AC_male',      'gnomad_xy_ac',  min_columns_version=3),
    _gnomad2_grch37('AF_male',      'gnomad_xy_af',  min_columns_version=3),
    _gnomad2_grch37('AN_male',      'gnomad_xy_an',  min_columns_version=3),

    # ---------- gnomAD v2 liftover (GRCh38) --------------------------------
    VEPColumnDef(
        source_field='AF',
        variant_grid_columns=('gnomad2_liftover_af',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.GNOMAD_2,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        formatter=fmt.format_pick_highest_float,
    ),

    # ---------- gnomAD SV (structural-variant pipeline) --------------------
    _gnomad_sv('AC',        'gnomad_ac'),
    _gnomad_sv('AF',        ('gnomad_sv_overlap_af', 'gnomad_af')),
    _gnomad_sv('AN',        'gnomad_an'),
    _gnomad_sv('N_HOMALT',  'gnomad_hom_alt'),
    _gnomad_sv('POPMAX_AF', 'gnomad_popmax_af'),
    _gnomad_sv('',          ('gnomad_sv_overlap_coords', 'gnomad_sv_overlap_percent')),
    _gnomad_sv('afr_AF',    'gnomad_afr_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('amr_AF',    'gnomad_amr_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('asj_AF',    'gnomad_asj_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('eas_AF',    'gnomad_eas_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('fin_AF',    'gnomad_fin_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('mid_AF',    'gnomad_mid_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('nfe_AF',    'gnomad_nfe_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('oth_AF',    'gnomad_oth_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('sas_AF',    'gnomad_sas_af', genome_builds=GRCH38_T2T),
    _gnomad_sv('AFR_AF',    'gnomad_afr_af', genome_builds=GRCH37),
    _gnomad_sv('AMR_AF',    'gnomad_amr_af', genome_builds=GRCH37),
    _gnomad_sv('EAS_AF',    'gnomad_eas_af', genome_builds=GRCH37),
    _gnomad_sv('EUR_AF',    'gnomad_nfe_af', genome_builds=GRCH37),
    _gnomad_sv('OTH_AF',    'gnomad_oth_af', genome_builds=GRCH37),

    # ---------- gnomAD SV name (different custom track) --------------------
    VEPColumnDef(
        source_field='gnomAD_SV_name',
        variant_grid_columns=('gnomad_sv_overlap_name',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.GNOMAD_SV_NAME,
        pipeline_types=STRUCTURAL,
    ),

    # ---------- SpliceAI ---------------------------------------------------
    VEPColumnDef(
        source_field='SpliceAI_pred_SYMBOL',
        variant_grid_columns=('spliceai_gene_symbol',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DP_AG',
        variant_grid_columns=('spliceai_pred_dp_ag',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DP_AL',
        variant_grid_columns=('spliceai_pred_dp_al',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DP_DG',
        variant_grid_columns=('spliceai_pred_dp_dg',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DP_DL',
        variant_grid_columns=('spliceai_pred_dp_dl',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DS_AG',
        variant_grid_columns=('spliceai_pred_ds_ag',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DS_AL',
        variant_grid_columns=('spliceai_pred_ds_al',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DS_DG',
        variant_grid_columns=('spliceai_pred_ds_dg',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='SpliceAI_pred_DS_DL',
        variant_grid_columns=('spliceai_pred_ds_dl',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEAI,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),

    # ---------- MaxEntScan -------------------------------------------------
    VEPColumnDef(
        source_field='MaxEntScan_alt',
        variant_grid_columns=('maxentscan_alt',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.MAXENTSCAN,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='MaxEntScan_diff',
        variant_grid_columns=('maxentscan_diff',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.MAXENTSCAN,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='MaxEntScan_ref',
        variant_grid_columns=('maxentscan_ref',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.MAXENTSCAN,
        pipeline_types=STANDARD,
    ),

    # ---------- Mastermind -------------------------------------------------
    VEPColumnDef(
        source_field='Mastermind_counts',
        variant_grid_columns=('mastermind_count_1_cdna',),
        category=ColumnAnnotationCategory.LITERATURE,
        vep_plugin=VEPPlugin.MASTERMIND,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        source_field_processing_description='MMCNT1',
        formatter=fmt.format_mastermind_count_1,
    ),
    VEPColumnDef(
        source_field='Mastermind_counts',
        variant_grid_columns=('mastermind_count_2_cdna_prot',),
        category=ColumnAnnotationCategory.LITERATURE,
        vep_plugin=VEPPlugin.MASTERMIND,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        source_field_processing_description='MMCNT2',
        formatter=fmt.format_mastermind_count_2,
    ),
    VEPColumnDef(
        source_field='Mastermind_counts',
        variant_grid_columns=('mastermind_count_3_aa_change',),
        category=ColumnAnnotationCategory.LITERATURE,
        vep_plugin=VEPPlugin.MASTERMIND,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        source_field_processing_description='MMCNT3',
        formatter=fmt.format_mastermind_count_3,
    ),
    VEPColumnDef(
        source_field='Mastermind_MMID3',
        variant_grid_columns=('mastermind_mmid3',),
        category=ColumnAnnotationCategory.LITERATURE,
        vep_plugin=VEPPlugin.MASTERMIND,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        separator=fmt.VEP_SEPARATOR,
    ),

    # ---------- PhastCons / PhyloP (VEP-version split, max() for indels) ---
    VEPColumnDef(
        source_field='phastCons100way_vertebrate',
        variant_grid_columns=('phastcons_100_way_vertebrate',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHASTCONS_100_WAY,
        pipeline_types=STANDARD,
        max_vep_version=111,
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='max',
        variant_grid_columns=('phastcons_100_way_vertebrate',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHASTCONS_100_WAY,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        min_vep_version=112,
        summary_stats='max',
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='phastCons30way_mammalian',
        variant_grid_columns=('phastcons_30_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHASTCONS_30_WAY,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        max_vep_version=111,
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='max',
        variant_grid_columns=('phastcons_30_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHASTCONS_30_WAY,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_vep_version=112,
        summary_stats='max',
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='phastCons46way_mammalian',
        variant_grid_columns=('phastcons_46_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHASTCONS_46_WAY,
        genome_builds=GRCH37,
        pipeline_types=STANDARD,
        max_vep_version=111,
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='max',
        variant_grid_columns=('phastcons_46_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHASTCONS_46_WAY,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH37,
        pipeline_types=STANDARD,
        min_vep_version=112,
        summary_stats='max',
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='phyloP100way_vertebrate',
        variant_grid_columns=('phylop_100_way_vertebrate',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHYLOP_100_WAY,
        pipeline_types=STANDARD,
        max_vep_version=111,
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='max',
        variant_grid_columns=('phylop_100_way_vertebrate',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHYLOP_100_WAY,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        min_vep_version=112,
        summary_stats='max',
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='phyloP30way_mammalian',
        variant_grid_columns=('phylop_30_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHYLOP_30_WAY,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        max_vep_version=111,
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='max',
        variant_grid_columns=('phylop_30_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHYLOP_30_WAY,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_vep_version=112,
        summary_stats='max',
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='phyloP46way_mammalian',
        variant_grid_columns=('phylop_46_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHYLOP_46_WAY,
        genome_builds=GRCH37,
        pipeline_types=STANDARD,
        max_vep_version=111,
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),
    VEPColumnDef(
        source_field='max',
        variant_grid_columns=('phylop_46_way_mammalian',),
        category=ColumnAnnotationCategory.CONSERVATION,
        vep_custom=VEPCustom.PHYLOP_46_WAY,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH37,
        pipeline_types=STANDARD,
        min_vep_version=112,
        summary_stats='max',
        source_field_processing_description=_INDEL_MAX_DESC,
        formatter=fmt.format_pick_highest_float,
    ),

    # ---------- Plain VEP CSQ (no plugin / no custom) ----------------------
    VEPColumnDef(source_field='AF',              variant_grid_columns=('af_1kg',),        category=ColumnAnnotationCategory.FREQUENCY_DATA, formatter=fmt.format_pick_highest_float),
    VEPColumnDef(source_field='Amino_acids',     variant_grid_columns=('amino_acids',),   category=ColumnAnnotationCategory.GENE_ANNOTATIONS),
    VEPColumnDef(source_field='CANONICAL',       variant_grid_columns=('canonical',),     category=ColumnAnnotationCategory.GENE_ANNOTATIONS, formatter=fmt.format_canonical),
    VEPColumnDef(source_field='Codons',          variant_grid_columns=('codons',),        category=ColumnAnnotationCategory.GENE_ANNOTATIONS),
    VEPColumnDef(source_field='Consequence',     variant_grid_columns=('consequence',),   category=ColumnAnnotationCategory.GENE_ANNOTATIONS, separator=fmt.VEP_SEPARATOR),
    VEPColumnDef(
        source_field='Existing_variation',
        variant_grid_columns=('cosmic_id',),
        category=ColumnAnnotationCategory.EXTERNAL_ID,
        source_field_processing_description='Extract COSMIC IDs',
        formatter=fmt.extract_cosmic,
        separator=fmt.VEP_SEPARATOR,
    ),
    VEPColumnDef(
        source_field='Existing_variation',
        variant_grid_columns=('dbsnp_rs_id',),
        category=ColumnAnnotationCategory.EXTERNAL_ID,
        source_field_processing_description='Extract rsIDs',
        formatter=fmt.extract_dbsnp,
        separator=fmt.VEP_SEPARATOR,
    ),
    VEPColumnDef(source_field='DISTANCE',        variant_grid_columns=('distance',),      category=ColumnAnnotationCategory.NEARBY_FEATURES),
    VEPColumnDef(source_field='DOMAINS',         variant_grid_columns=('domains',),       category=ColumnAnnotationCategory.PROTEIN_DOMAINS, separator=fmt.VEP_SEPARATOR),
    VEPColumnDef(source_field='ENSP',            variant_grid_columns=('ensembl_protein',), category=ColumnAnnotationCategory.EXTERNAL_ID),
    VEPColumnDef(source_field='EXON',            variant_grid_columns=('exon',),          category=ColumnAnnotationCategory.GENE_ANNOTATIONS),
    VEPColumnDef(source_field='FLAGS',           variant_grid_columns=('flags',),         category=ColumnAnnotationCategory.GENE_ANNOTATIONS),
    VEPColumnDef(source_field='HGNC_ID',         variant_grid_columns=('hgnc_id',),       category=ColumnAnnotationCategory.EXTERNAL_ID, formatter=fmt.format_hgnc_id),
    VEPColumnDef(source_field='HGVSc',           variant_grid_columns=('hgvs_c',),        category=ColumnAnnotationCategory.HGVS),
    VEPColumnDef(source_field='HGVSp',           variant_grid_columns=('hgvs_p',),        category=ColumnAnnotationCategory.HGVS),
    VEPColumnDef(source_field='IMPACT',          variant_grid_columns=('impact',),        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS, formatter=_format_impact),
    VEPColumnDef(source_field='INTRON',          variant_grid_columns=('intron',),        category=ColumnAnnotationCategory.GENE_ANNOTATIONS),
    VEPColumnDef(source_field='Protein_position', variant_grid_columns=('protein_position',), category=ColumnAnnotationCategory.GENE_ANNOTATIONS),
    VEPColumnDef(source_field='PUBMED',          variant_grid_columns=('pubmed',),        category=ColumnAnnotationCategory.LITERATURE, separator=fmt.VEP_SEPARATOR),
    VEPColumnDef(
        source_field='SIFT',
        variant_grid_columns=('sift',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        genome_builds=GRCH37_38,
        formatter=fmt.format_vep_sift_to_choice,
    ),
    VEPColumnDef(
        source_field='SOMATIC',
        variant_grid_columns=('somatic',),
        category=ColumnAnnotationCategory.EXTERNAL_ID,
        source_field_processing_description='Any values present',
        formatter=fmt.format_vep_somatic,
    ),
    VEPColumnDef(source_field='SYMBOL',          variant_grid_columns=('symbol',),        category=ColumnAnnotationCategory.GENE_ANNOTATIONS),
    VEPColumnDef(source_field='VARIANT_CLASS',   variant_grid_columns=('variant_class',), category=ColumnAnnotationCategory.GENE_ANNOTATIONS, formatter=_format_variant_class),

    # ---------- Other custom tracks ----------------------------------------
    VEPColumnDef(
        source_field='AF',
        variant_grid_columns=('af_uk10k',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.UK10K,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        formatter=fmt.format_pick_highest_float,
    ),
    # COSMIC keeps renaming the INFO field carrying the sample count (#1673), so which one to read is a
    # function of the installed release rather than our columns version: CNT in CosmicCodingMuts (<= v97),
    # SAMPLE_COUNT in Cosmic_GenomeScreensMutant (v99), GENOME_SCREEN_SAMPLE_COUNT from v101. VEP silently
    # emits an empty CSQ column for a --custom field the file doesn't have, so asking for the wrong name
    # writes nulls rather than failing. The release comes off the configured filename
    # (VEPConfig.cosmic_version) and is stored on the version as VariantAnnotationVersion.cosmic.
    VEPColumnDef(
        source_field='CNT',
        variant_grid_columns=('cosmic_count',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.COSMIC,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        max_cosmic_version=98,
        formatter=fmt.format_pick_highest_int,
    ),
    VEPColumnDef(
        source_field='SAMPLE_COUNT',
        variant_grid_columns=('cosmic_count',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.COSMIC,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        min_cosmic_version=99,
        max_cosmic_version=100,
        formatter=fmt.format_pick_highest_int,
    ),
    VEPColumnDef(
        source_field='GENOME_SCREEN_SAMPLE_COUNT',
        variant_grid_columns=('cosmic_count',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.COSMIC,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        min_cosmic_version=101,
        formatter=fmt.format_pick_highest_int,
    ),
    VEPColumnDef(
        source_field='LEGACY_ID',
        variant_grid_columns=('cosmic_legacy_id',),
        category=ColumnAnnotationCategory.EXTERNAL_ID,
        vep_custom=VEPCustom.COSMIC,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        formatter=fmt.remove_empty_multiples,
        separator=fmt.VEP_SEPARATOR,
    ),
    VEPColumnDef(
        source_field='REPEAT_MASKER',
        variant_grid_columns=('repeat_masker',),
        category=ColumnAnnotationCategory.SEQUENCE,
        vep_custom=VEPCustom.REPEAT_MASKER,
        separator=fmt.VEP_SEPARATOR,
    ),
    VEPColumnDef(
        source_field='TOPMED',
        variant_grid_columns=('topmed_af',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.TOPMED,
        source_field_has_custom_prefix=True,
        pipeline_types=STANDARD,
        formatter=fmt.format_pick_highest_float,
    ),

    # ---------- denovo-db (custom VCF, GRCh37/38, columns_version >= 4) ----
    VEPColumnDef(
        source_field='StudyName',
        variant_grid_columns=('denovo_db_studies',),
        separator=fmt.VEP_SEPARATOR,
        category=ColumnAnnotationCategory.LITERATURE,
        vep_custom=VEPCustom.DENOVO_DB,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        min_columns_version=4,
    ),
    VEPColumnDef(
        source_field='PubmedID',
        variant_grid_columns=('denovo_db_pubmed_ids',),
        separator=fmt.VEP_SEPARATOR,
        category=ColumnAnnotationCategory.LITERATURE,
        vep_custom=VEPCustom.DENOVO_DB,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        min_columns_version=4,
    ),
    VEPColumnDef(
        source_field='PrimaryPhenotype',
        variant_grid_columns=('denovo_db_primary_phenotypes',),
        separator=fmt.VEP_SEPARATOR,
        category=ColumnAnnotationCategory.PHENOTYPE,
        vep_custom=VEPCustom.DENOVO_DB,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        min_columns_version=4,
    ),
    VEPColumnDef(
        source_field='CASE_CT',
        variant_grid_columns=('denovo_db_case_count',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.DENOVO_DB,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        min_columns_version=4,
        formatter=fmt.format_sum_int,
    ),
    VEPColumnDef(
        source_field='CONTROL_CT',
        variant_grid_columns=('denovo_db_control_count',),
        category=ColumnAnnotationCategory.FREQUENCY_DATA,
        vep_custom=VEPCustom.DENOVO_DB,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
        min_columns_version=4,
        formatter=fmt.format_sum_int,
    ),

    # ---------- Other plugins ----------------------------------------------
    VEPColumnDef(
        source_field='ada_score',
        variant_grid_columns=('dbscsnv_ada_score',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.DBSCSNV,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='rf_score',
        variant_grid_columns=('dbscsnv_rf_score',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.DBSCSNV,
        genome_builds=GRCH37_38,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='Grantham',
        variant_grid_columns=('grantham',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.GRANTHAM,
        pipeline_types=STANDARD,
    ),
    VEPColumnDef(
        source_field='MaveDB_score',
        variant_grid_columns=('mavedb_score',),
        category=ColumnAnnotationCategory.FUNCTIONAL_EFFECT,
        vep_plugin=VEPPlugin.MAVEDB,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=3,
        formatter=fmt.format_pick_lowest_float,
    ),
    VEPColumnDef(
        source_field='MaveDB_urn',
        variant_grid_columns=('mavedb_urn',),
        category=ColumnAnnotationCategory.FUNCTIONAL_EFFECT,
        separator=fmt.VEP_SEPARATOR,
        vep_plugin=VEPPlugin.MAVEDB,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=3,
    ),
    VEPColumnDef(
        source_field='NMD',
        variant_grid_columns=('nmd_escaping_variant',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.NMD,
        pipeline_types=STANDARD,
        min_columns_version=2,
        formatter=fmt.format_nmd_escaping_variant,
    ),

    # ---------- PTC / PTC-aware NMD (columns_version >= 5, #579) ------------
    # No VEP source - calculated at insert time from hgvs_p + protein_position + transcript
    # geometry. @see BulkVEPVCFAnnotationInserter._add_calculated_ptc. Registered here so
    # visible_columns_for() shows the variant details rows on the versions that populate them.
    VEPColumnDef(
        source_field=None,
        variant_grid_columns=('ptc_distance_codons',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        pipeline_types=STANDARD,
        min_columns_version=5,
        source_field_processing_description=_PTC_DESC,
    ),
    VEPColumnDef(
        source_field=None,
        variant_grid_columns=('ptc_last_junction_distance',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        pipeline_types=STANDARD,
        min_columns_version=5,
        source_field_processing_description=_PTC_DESC,
    ),
    VEPColumnDef(
        source_field=None,
        variant_grid_columns=('nmd_escape_status',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        pipeline_types=STANDARD,
        min_columns_version=5,
        source_field_processing_description=_PTC_DESC,
    ),

    VEPColumnDef(
        source_field='SpliceRegion',
        variant_grid_columns=('splice_region',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_plugin=VEPPlugin.SPLICEREGION,
        pipeline_types=STANDARD,
        separator=fmt.VEP_SEPARATOR,
    ),

    # ---------- ProtVar (all builds, columns_version >= 5) ------------------
    VEPColumnDef(
        source_field='ProtVar_stability',
        variant_grid_columns=('protvar_stability',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.PROTVAR,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='ProtVar_pocket',
        variant_grid_columns=('protvar_pocket',),
        category=ColumnAnnotationCategory.PROTEIN_DOMAINS,
        vep_plugin=VEPPlugin.PROTVAR,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='ProtVar_int',
        variant_grid_columns=('protvar_int',),
        category=ColumnAnnotationCategory.PROTEIN_DOMAINS,
        vep_plugin=VEPPlugin.PROTVAR,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),

    # ---------- Open Targets (GRCh38, columns_version >= 5) -----------------
    VEPColumnDef(
        source_field='OpenTargets_gwasLocusToGeneScore',
        variant_grid_columns=('open_targets_gwas_l2g_score',),
        category=ColumnAnnotationCategory.GENE_ANNOTATIONS,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
        formatter=fmt.format_pick_highest_float_na,
    ),
    VEPColumnDef(
        # Same source field as above, stored raw so the details page can zip the per-record arrays
        source_field='OpenTargets_gwasLocusToGeneScore',
        variant_grid_columns=('open_targets_gwas_l2g_scores',),
        category=ColumnAnnotationCategory.GENE_ANNOTATIONS,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_gwasGeneId',
        variant_grid_columns=('open_targets_gwas_gene_id',),
        category=ColumnAnnotationCategory.GENE_ANNOTATIONS,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_gwasDiseases',
        variant_grid_columns=('open_targets_gwas_diseases',),
        category=ColumnAnnotationCategory.PHENOTYPE,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_studyType',
        variant_grid_columns=('open_targets_study_type',),
        category=ColumnAnnotationCategory.GENE_ANNOTATIONS,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_studyId',
        variant_grid_columns=('open_targets_study_id',),
        category=ColumnAnnotationCategory.EXTERNAL_ID,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_isLead',
        variant_grid_columns=('open_targets_is_lead',),
        category=ColumnAnnotationCategory.GENE_ANNOTATIONS,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_variantId',
        variant_grid_columns=('open_targets_variant_id',),
        category=ColumnAnnotationCategory.EXTERNAL_ID,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_qtlGeneId',
        variant_grid_columns=('open_targets_qtl_gene_id',),
        category=ColumnAnnotationCategory.GENE_ANNOTATIONS,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),
    VEPColumnDef(
        source_field='OpenTargets_qtlBiosampleName',
        variant_grid_columns=('open_targets_qtl_biosample',),
        category=ColumnAnnotationCategory.GENE_ANNOTATIONS,
        vep_plugin=VEPPlugin.OPEN_TARGETS,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
    ),

    # ---------- EVE / popEVE (GRCh38, VEP >= 116, columns_version >= 5) -----
    VEPColumnDef(
        source_field='EVE_SCORE',
        variant_grid_columns=('eve_score',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.EVE,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
        min_vep_version=116,
    ),
    VEPColumnDef(
        source_field='EVE_CLASS',
        variant_grid_columns=('eve_class',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.EVE,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
        min_vep_version=116,
    ),
    VEPColumnDef(
        source_field='popEVE_SCORE',
        variant_grid_columns=('popeve_score',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.EVE,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
        min_vep_version=116,
    ),

    # ---------- PromoterAI (GRCh38, VEP >= 116, columns_version >= 5) -------
    VEPColumnDef(
        source_field='PromoterAI_score',
        variant_grid_columns=('promoter_ai_score',),
        category=ColumnAnnotationCategory.PATHOGENICITY_PREDICTIONS,
        vep_plugin=VEPPlugin.PROMOTER_AI,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
        min_vep_version=116,
    ),
    VEPColumnDef(
        source_field='PromoterAI_tss_pos',
        variant_grid_columns=('promoter_ai_tss_pos',),
        category=ColumnAnnotationCategory.NEARBY_FEATURES,
        vep_plugin=VEPPlugin.PROMOTER_AI,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
        min_vep_version=116,
    ),

    # ---------- UTRAnnotator (GRCh37/38, VEP >= 112, columns_version >= 5) - #2426 ----
    _utr_annotator('5UTR_consequence', 'utr_annotator_consequence', formatter=fmt.format_dash_as_none,
                   separator=fmt.VEP_SEPARATOR),
    _utr_annotator('5UTR_annotation', 'utr_annotator_annotation', formatter=fmt.format_dash_as_none,
                   separator=fmt.VEP_SEPARATOR),
    _utr_annotator('Existing_uORFs', 'utr_annotator_existing_uorfs'),
    _utr_annotator('Existing_OutOfFrame_oORFs', 'utr_annotator_existing_out_of_frame_oorfs'),
    _utr_annotator('Existing_InFrame_oORFs', 'utr_annotator_existing_inframe_oorfs'),

    # ---------- SpliceVault (GRCh37/38, VEP >= 112, columns_version >= 5) - #2426 ----
    _splicevault('SpliceVault_top_events', 'splicevault_top_events', separator=fmt.VEP_SEPARATOR),
    _splicevault('SpliceVault_site_sample_count', 'splicevault_site_sample_count'),
    _splicevault('SpliceVault_site_max_depth', 'splicevault_site_max_depth'),
    _splicevault('SpliceVault_out_of_frame_events', 'splicevault_out_of_frame_events'),
    _splicevault('SpliceVault_site_pos', 'splicevault_site_pos'),
    _splicevault('SpliceVault_site_type', 'splicevault_site_type'),
    _splicevault('SpliceVault_SpliceAI_delta', 'splicevault_spliceai_delta'),

    # ---------- AVI (GRCh38, VEP >= 116, columns_version >= 5) - #2426 ----
    _avi('AVI_PHRED', 'avi_phred'),
    _avi('AVI_RAW', 'avi_raw'),

    # ---------- AlphaGenome merged splicing (custom VCF, GRCh38, columns_version >= 5) - #2433 ----
    # Licence-restricted data, dropped by VEPConfig on diagnostic/commercial deployments. Added to versions
    # in use like the #2426 plugins, so it shares their pin stamping and backfill
    VEPColumnDef(
        source_field='score',
        variant_grid_columns=('alphagenome_splicing',),
        category=ColumnAnnotationCategory.SPLICING_PREDICTIONS,
        vep_custom=VEPCustom.ALPHAGENOME_SPLICING,
        source_field_has_custom_prefix=True,
        genome_builds=GRCH38,
        pipeline_types=STANDARD,
        min_columns_version=5,
        min_vep_version=116,
        formatter=fmt.format_pick_highest_float,
    ),
)

SPLICEAI_DS_COLUMNS = ("spliceai_pred_ds_ag", "spliceai_pred_ds_al", "spliceai_pred_ds_dg", "spliceai_pred_ds_dl")

# Columns the VEP inserter calculates rather than reads from VEP's output, by the columns each is calculated from
CALCULATED_COLUMN_INPUTS: dict[str, tuple[str, ...]] = {
    "gnomad_hemi_count": ("gnomad_non_par", "gnomad_xy_ac"),
    "hgvs_g": ("variant",),
    "maxentscan_percent_diff_ref": ("maxentscan_diff", "maxentscan_ref"),
    "overlapping_symbols": ("symbol",),
    "predictions_num_benign": PREDICTION_INPUT_COLUMNS,
    "predictions_num_pathogenic": PREDICTION_INPUT_COLUMNS,
    "spliceai_max_ds": SPLICEAI_DS_COLUMNS,
}

# vep_config setting keys (under settings.ANNOTATION[<build>]["vep_config"]) that must be
# present (non-None) for a VEPColumnDef to actually be populated. Empty tuple means the
# def needs no data file (plain VEP CSQ, or a plugin with no data — Grantham/SpliceRegion/
# NMD/LoFtool). VEPCustom keys are derived from `vep_custom.label.lower()`.
_VEP_PLUGIN_SETTING_KEYS: dict[VEPPlugin, tuple[str, ...]] = {
    VEPPlugin.DBNSFP: ("dbnsfp",),
    VEPPlugin.DBSCSNV: ("dbscsnv",),
    VEPPlugin.MASTERMIND: ("mastermind",),
    VEPPlugin.MAVEDB: ("mave",),
    VEPPlugin.MAXENTSCAN: ("maxentscan",),
    VEPPlugin.SPLICEAI: ("spliceai_snv", "spliceai_indel"),
    VEPPlugin.PROTVAR: ("protvar",),
    VEPPlugin.OPEN_TARGETS: ("open_targets",),
    VEPPlugin.EVE: ("eve", "popeve"),
    VEPPlugin.PROMOTER_AI: ("promoter_ai",),
    VEPPlugin.UTR_ANNOTATOR: ("utr_annotator",),
    VEPPlugin.SPLICEVAULT: ("splicevault",),
    VEPPlugin.AVI: ("avi",),
    VEPPlugin.GRANTHAM: (),
    VEPPlugin.LOFTOOL: (),
    VEPPlugin.NMD: (),
    VEPPlugin.SPLICEREGION: (),
}


def required_data_keys(c: VEPColumnDef) -> tuple[str, ...]:
    """ vep_config setting keys this def needs in order to actually be populated.
        Empty tuple = no data file required. """
    if c.vep_custom:
        return (c.vep_custom.label.lower(),)
    if c.vep_plugin:
        return _VEP_PLUGIN_SETTING_KEYS.get(c.vep_plugin, ())
    return ()


def _data_keys_set(data_keys: Iterable[str], vep_config: VEPConfig) -> bool:
    """ VEPConfig.__getitem__ raises KeyError when the value is missing or None. """
    for key in data_keys:
        try:
            _ = vep_config[key]
        except KeyError:
            return False
    return True


def has_data_files(c: VEPColumnDef, vep_config: VEPConfig) -> bool:
    """ True iff every required vep_config key is set (non-None) for this def's build. """
    return _data_keys_set(required_data_keys(c), vep_config)


def plugin_has_data_files(vep_plugin: VEPPlugin, vep_config: VEPConfig) -> bool:
    """ True iff every vep_config key the plugin reads is set for this build - a deployment leaves one unset
        (None) when it has no data for it, e.g. dbNSFP on T2T. """
    return _data_keys_set(_VEP_PLUGIN_SETTING_KEYS.get(vep_plugin, ()), vep_config)


def plugin_applies_to_build(vep_plugin: VEPPlugin, genome_build_name: str) -> bool:
    """ True iff this plugin has any VEPColumnDef configured for the given build. Plugins whose
        columns declare `genome_builds` (e.g. GRCh38-only MaveDB/OpenTargets/EVE/PromoterAI) are
        skipped on builds they don't list, so we never probe for their data. Plugins with no
        column def at all default to True. """
    plugin_defs = [c for c in VEP_COLUMNS if c.vep_plugin == vep_plugin]
    if not plugin_defs:
        return True
    return any(c.applies_to(genome_build_name=genome_build_name) for c in plugin_defs)


def filter_for(
    *,
    vep_config: Optional[VEPConfig] = None,
    genome_build_name: Optional[str] = None,
    pipeline_type: Optional[VariantAnnotationPipelineType] = None,
    columns_version: Optional[int] = None,
    vep_version: Optional[int] = None,
    cosmic_version: Optional[int] = None,
    gnomad4_minor_version: Optional[str] = None,
    vep_plugin: Optional[VEPPlugin] = None,
    vep_custom: Optional[VEPCustom] = None,
) -> tuple[VEPColumnDef, ...]:
    """ When `vep_config` is provided, fills in build/columns/vep/gnomad versions from it
        and drops any def whose data file isn't configured for the build. """
    if vep_config is not None:
        if genome_build_name is None:
            genome_build_name = vep_config.genome_build.name
        if columns_version is None:
            columns_version = vep_config.columns_version
        if vep_version is None:
            vep_version = vep_config.vep_version
        if cosmic_version is None:
            cosmic_version = vep_config.cosmic_version
        if gnomad4_minor_version is None:
            gnomad4_minor_version = vep_config.gnomad4_minor_version

    return tuple(
        c for c in VEP_COLUMNS
        if c.applies_to(
            genome_build_name=genome_build_name,
            pipeline_type=pipeline_type,
            columns_version=columns_version,
            vep_version=vep_version,
            cosmic_version=cosmic_version,
            gnomad4_minor_version=gnomad4_minor_version,
        )
        and (vep_plugin is None or c.vep_plugin == vep_plugin)
        and (vep_custom is None or c.vep_custom == vep_custom)
        and (vep_config is None or has_data_files(c, vep_config))
    )


def source_fields_for(**kwargs) -> list[str]:
    """ Distinct source_fields for the given filter, sorted case-insensitively
        (matches postgres `ORDER BY source_field` under default en_US collation). """
    return sorted({c.source_field for c in filter_for(**kwargs) if c.source_field}, key=str.lower)


def for_variant_grid_column(vgc_id: str, *, vep_config: Optional[VEPConfig] = None) -> tuple[VEPColumnDef, ...]:
    """ When `vep_config` is provided, drops defs whose data file isn't configured. """
    return tuple(
        c for c in VEP_COLUMNS
        if vgc_id in c.variant_grid_columns
        and (vep_config is None or has_data_files(c, vep_config))
    )


def all_variant_grid_column_ids() -> frozenset[str]:
    return frozenset(vgc for c in VEP_COLUMNS for vgc in c.variant_grid_columns)


def variant_grid_column_ids_for_data_keys(data_keys: Iterable[str]) -> frozenset[str]:
    """ Columns filled from any of these vep_config data keys """
    data_keys = set(data_keys)
    return frozenset(
        vgc
        for c in VEP_COLUMNS
        if set(required_data_keys(c)) & data_keys
        for vgc in c.variant_grid_columns
    )


def separators_by_variant_grid_column() -> dict[str, str]:
    """ VariantGrid column name -> what its stored value joins multiple values with.
        Same column across builds/versions carries the same separator, so the first one wins. """
    separators = {}
    for c in VEP_COLUMNS:
        if c.separator:
            for vgc in c.variant_grid_columns:
                separators.setdefault(vgc, c.separator)
    return separators


def visible_columns_for(**kwargs) -> frozenset[str]:
    """ All VariantGrid column names populated for the given build / pipeline / version / data files
        (see `filter_for` for the kwargs - pass `vep_config` so missing data files drop their columns).
        The variant detail page drives per-row show/hide off this (via `labelled visible_fields=`) so the
        display can't drift from what annotation actually wrote (#1148). """
    return frozenset(
        vgc
        for c in filter_for(**kwargs)
        for vgc in c.variant_grid_columns
    )
