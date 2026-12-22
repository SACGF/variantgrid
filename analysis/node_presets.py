"""
ACMG criterion presets for the Effect, Population and ClinVar node editors (#2605).

A preset is a named criterion (PVS1, PP3, PM2 ...) whose values fill the editor's form client side for the user to
adjust and save. Only its name is stored: saving the form with a preset picked names the node after it
(`BaseNodeForm._post_clean`), as the criterion is what the node is for; its chips and method summary still describe
what it really filters on. The Effect and ClinVar cutoffs are published calibrations, the ones the Pathogenicity
Thresholds page lists (`annotation/pathogenicity_predictions.py`), so they are set in one place. The Population (PM2) lines are lab
policy that varies with mode of inheritance, penetrance and severity, so they are `PopulationNodePreset` rows, seeded
by migration and edited in Django admin. Presets look for pathogenic evidence only (keep candidates, drop benign
evidence), which is what an analysis wants almost every time; the criteria on one node pull in different directions
(PM2 vs BA1, PVS1 vs PP3), so each preset is one criterion.

Entry points: `NODE_PRESETS` maps each node class with presets to its function (`damage_node_presets`,
`population_node_presets`, `clinvar_node_presets`), which takes a node and returns the NodePresets its editor lists;
`has_presets` and `get_node_presets` read it. That node is unsaved, on an unsaved Analysis carrying only the annotation
version: what a preset offers may depend on that and on the data imported, never on a node's own settings. `analysis/forms/forms_nodes.py:BaseNodeForm.get_preset_data` turns each into a complete form state, and
`analysis/views/views_node.py:node_presets` serves that per node type and annotation version to `node_presets.js`, apart
from the week-cached editor, so an admin edit to a Population preset shows the next time an editor opens.
"""
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

from analysis.enums import GroupOperation
from analysis.models.nodes.analysis_node import AnalysisNode
from analysis.models.nodes.filters.clinvar_node import ClinVarNode
from analysis.models.nodes.filters.damage_node import DamageNode
from analysis.models.nodes.filters.population_node import PopulationNode, PopulationNodePreset
from annotation.enums import Pathogenicity, PathogenicityImpact
from annotation.pathogenicity_predictions import (
    GENE_LOEUF_CUTOFF,
    GENE_MIS_Z_CUTOFF,
    PathogenicityTool,
    RawScoreDirection,
)
from snpdb.enums import AlleleOriginFilterDefault


@dataclass(frozen=True)
class NodePreset:
    key: str
    name: str  # the node's name once the preset is saved - short, as the node card fits about 9 characters a row
    label: str  # the dropdown option, leading with the criterion
    description: str  # what the preset sets and why, shown once it has been applied
    values: dict[str, Any]  # form field -> value; every other field goes back to the node's default


def _pp3_tools(node: DamageNode) -> list[PathogenicityTool]:
    """ Tools this annotation version scores whose cutoff is ClinGen's PP3-supporting line. A tool that runs the
        other way (popEVE) or is signed (PromoterAI) has no such cutoff, so a higher=worse check is enough """
    return [t for t in node.get_raw_score_tools()
            if t.clingen_calibrated and t.raw_pathogenic_threshold is not None
            and t.raw_direction == RawScoreDirection.HIGHER]


def damage_node_presets(node: DamageNode) -> list[NodePreset]:
    presets = []

    pvs1 = {"impact_min": PathogenicityImpact.HIGH}
    pvs1_description = "Impact HIGH (stop gained, frameshift, canonical splice site, start lost)"
    if node.has_annotsv:
        # A partial exonic deletion AnnotSV ranks class 5 can get a MODIFIER term from VEP. With nothing else in the
        # OR pool this is "HIGH or AnnotSV LP/P", which for small variants (no AnnotSV class) is just HIGH
        pvs1 |= {"annotsv_acmg_class_min": Pathogenicity.LIKELY_PATHOGENIC}
        pvs1_description += " or a structural variant AnnotSV ranks Likely pathogenic or Pathogenic. "
    else:
        pvs1 |= {"impact_required": True}
        pvs1_description += ", required. "
    if node.has_gene_constraint:
        pvs1 |= {"gene_loeuf_max": GENE_LOEUF_CUTOFF, "gene_loeuf_required": True, "gene_loeuf_allow_null": True}
        pvs1_description += (f"gnomAD LOEUF ≤ {GENE_LOEUF_CUTOFF:g}, required - loss of function is a known "
                             f"mechanism for the gene - keeping genes with no constraint score. ")
    pvs1_description += ("The PTC NMD filter is left off: it only applies to frameshifts and stop gains whose new "
                         "stop was located, so set it to narrow to those.")
    presets.append(NodePreset("pvs1", "PVS1 - LoF", "PVS1 - null variant candidates", pvs1_description, pvs1))

    if pp3_tools := _pp3_tools(node):
        pp3 = {"impact_min": PathogenicityImpact.MODERATE, "impact_required": True}
        for tool in pp3_tools:
            pp3[tool.node_threshold_field] = tool.raw_pathogenic_threshold
            pp3[f"{tool.raw_field}_allow_null"] = True
        cutoffs = ", ".join(f"{t.name} ≥ {t.raw_pathogenic_threshold:g}" for t in pp3_tools)
        presets.append(NodePreset(
            "pp3", "PP3 - in silico", "PP3 - missense with computational support",
            f"Impact MODERATE or above, required, then any ClinGen-calibrated predictor at its PP3-supporting "
            f"cutoff: {cutoffs}. A variant a tool has no score for is kept when another tool supports it.",
            pp3))

    if node.has_gene_constraint:
        presets.append(NodePreset(
            "pp2", "PP2 - missense", "PP2 - missense in a constrained gene",
            f"Impact MODERATE or above, required (missense and in-frame indels), with gnomAD missense Z ≥ "
            f"{GENE_MIS_Z_CUTOFF:g}, required - the gene has fewer missense variants than expected, so missense "
            f"is a common mechanism of disease. Genes with no constraint score are dropped.",
            {"impact_min": PathogenicityImpact.MODERATE, "impact_required": True,
             "gene_mis_z_min": GENE_MIS_Z_CUTOFF, "gene_mis_z_required": True, "gene_mis_z_allow_null": False}))
    return presets


def _population_preset_summary(values: dict[str, Any]) -> str:
    databases = [label for field, label in PopulationNode.POPULATION_DATABASE_SHORT_LABELS.items() if values.get(field)]
    parts = []
    if databases and values["percent"] != PopulationNode.EVERYTHING:
        parts.append(f"{' and '.join(databases)} ≤ {values['percent']:g}%")
    for field, label in PopulationNode.GNOMAD_COUNT_LABELS.items():
        if (max_count := values.get(field)) is not None:
            parts.append(f"{label} ≤ {max_count}")
    summary = "; ".join(parts) or "no population filter"
    if values["keep_internally_classified_pathogenic"]:
        summary += ", keeping variants this database has classified (likely) pathogenic"
    if values["keep_clinvar_pathogenic"]:
        summary += ", keeping variants ClinVar has as (likely) pathogenic"
    return f"Sets {summary}."


POPULATION_COUNT_SHORT_LABELS = {"gnomad_ac_max": "AC", "gnomad_hom_alt_max": "hom", "gnomad_hemi_count_max": "hemi"}


def _population_preset_cutoffs(values: dict[str, Any]) -> str:
    """ The cutoffs for the dropdown option, e.g. "≤ 1%, hom ≤ 2" - generated, so renaming a row can't leave stale
        numbers in its name """
    parts = []
    applies_percent = any(values.get(field) for field in PopulationNode.POPULATION_DATABASE_SHORT_LABELS)
    if applies_percent and values["percent"] != PopulationNode.EVERYTHING:
        parts.append(f"≤ {values['percent']:g}%")
    for field, label in POPULATION_COUNT_SHORT_LABELS.items():
        if (max_count := values.get(field)) is not None:
            parts.append(f"{label} ≤ {max_count}")
    return ", ".join(parts)


def population_node_presets(node: PopulationNode) -> list[NodePreset]:
    presets = []
    for preset in PopulationNodePreset.objects.filter(enabled=True):
        values = {field: getattr(preset, field) for field in PopulationNodePreset.NODE_FIELDS}
        values["group_operation"] = GroupOperation.ANY
        if not node.has_filtering_allele_frequency:  # the editor doesn't draw them, so they must not filter
            values["gnomad_fafmax_faf95_max"] = values["gnomad_fafmax_faf99_max"] = False
        description = " ".join(filter(None, [preset.description, _population_preset_summary(values)]))
        label = preset.name
        if cutoffs := _population_preset_cutoffs(values):
            label += f" ({cutoffs})"
        presets.append(NodePreset(f"population_{preset.pk}", preset.name, label, description, values))
    return presets


def clinvar_node_presets(_node: ClinVarNode) -> list[NodePreset]:
    return [NodePreset(
        "pp5", "PP5 - P/LP ≥ 2★", "PP5 - reputable source reports pathogenic",
        "Germline Pathogenic or Likely pathogenic with at least 2 review stars (multiple submitters with no "
        "conflicts, an expert panel or a practice guideline). Records with conflicting interpretations are not "
        "matched.",
        {"allele_origin": AlleleOriginFilterDefault.GERMLINE,
         "germline_pathogenic": True, "germline_likely_pathogenic": True, "germline_uncertain": False,
         "germline_likely_benign": False, "germline_benign": False, "germline_other": False,
         "stars_min": 2, "conflicting": False})]


NODE_PRESETS: dict[type[AnalysisNode], Callable[[Any], list[NodePreset]]] = {
    DamageNode: damage_node_presets,
    PopulationNode: population_node_presets,
    ClinVarNode: clinvar_node_presets,
}


def has_presets(node_class: type[AnalysisNode]) -> bool:
    return node_class in NODE_PRESETS


def get_node_presets(node: AnalysisNode) -> list[NodePreset]:
    return NODE_PRESETS[type(node)](node)
