"""
Where each VariantGridColumn's value comes from on a genome build - a VEP field (core, plugin or custom file), an
AnnotSV field, something VariantGrid calculates from other columns, or a column it fills itself - and the licence
terms (`annotation/source_terms.py`) that puts it under. The annotation descriptions page draws these rows, and a page
for visitors without a login draws only the columns whose every source allows it, and a composite cell with only
those of its members (#3038).

Entry points: `ColumnSources(genome_build).rows(vgc)`, `anonymous_display_columns(genome_build)`, and
`unreviewed_columns()` for the test that every column has a recorded source.
"""
from typing import Optional

from annotation import annotsv_columns, vep_columns
from annotation.enums import ColumnAnnotationCategory, VariantAnnotationPipelineType
from annotation.source_terms import (
    ANNOTSV_COLUMN_TERMS,
    ENSEMBL,
    LEVEL_TERMS,
    UNRECORDED,
    VEP_CUSTOM_TERMS,
    VEP_PLUGIN_TERMS,
    SourceTerms,
    variant_column_terms,
)
from annotation.vep_columns import CALCULATED_COLUMN_INPUTS, VEPColumnDef
from annotation.vep_config import VEPConfig
from snpdb.enums import ColumnAnnotationLevel
from snpdb.models import GenomeBuild, VariantGridColumn


def _is_sv_only(vep: VEPColumnDef) -> bool:
    return bool(vep.pipeline_types) and VariantAnnotationPipelineType.STANDARD not in vep.pipeline_types


def _vep_terms(vep: VEPColumnDef) -> SourceTerms:
    if vep.vep_plugin:
        return VEP_PLUGIN_TERMS.get(vep.vep_plugin, UNRECORDED)
    if vep.vep_custom:
        return VEP_CUSTOM_TERMS.get(vep.vep_custom, UNRECORDED)
    return ENSEMBL


def _distinct(terms) -> tuple[SourceTerms, ...]:
    return tuple(dict.fromkeys(terms))


class ColumnSources:
    """ Without a genome build, every VEP definition counts, whichever build or data files it needs """

    def __init__(self, genome_build: Optional[GenomeBuild] = None):
        self.genome_build = genome_build
        self.vep_config = VEPConfig(genome_build) if genome_build else None
        self._vep_referenced = vep_columns.all_variant_grid_column_ids()
        self._columns_by_name: Optional[dict[str, VariantGridColumn]] = None

    def vep_defs(self, vgc_id: str) -> list[VEPColumnDef]:
        """ Every def that writes this column under the installed VEP and this build's data files, one per
            columns version range, newest first. The page lists them all and the reader picks the version.
            The structural variant run writes the gnomAD columns too, from gnomAD SV - that def only stands
            in for a column nothing else writes """
        defs = vep_columns.for_variant_grid_column(vgc_id, vep_config=self.vep_config)
        if self.genome_build:
            # cosmic_version so cosmic_count describes the INFO field the installed COSMIC release
            # actually carries the count in (#1673)
            defs = [c for c in defs
                    if c.applies_to(genome_build_name=self.genome_build.name, vep_version=self.vep_config.vep_version,
                                    cosmic_version=self.vep_config.cosmic_version)]
        if any(not _is_sv_only(c) for c in defs):
            defs = [c for c in defs if not _is_sv_only(c)]
        return sorted(defs, key=lambda c: (c.min_columns_version or 0, c.max_columns_version or 0), reverse=True)

    @staticmethod
    def _row(source: str, terms, *, source_detail: str = "", category=None, source_field=None,
             source_field_processing_description=None, vep=None) -> dict:
        terms = _distinct(terms)
        return {
            "source": source,
            "source_detail": source_detail,
            "category": category,
            "source_field": source_field,
            "source_field_processing_description": source_field_processing_description,
            "vep": vep,
            "min_columns_version": vep.min_columns_version if vep else None,
            "max_columns_version": vep.max_columns_version if vep else None,
            "terms": terms,
            "anonymous": all(t.anonymous for t in terms),
        }

    def _vep_row(self, vep: VEPColumnDef, terms: SourceTerms) -> dict:
        details = []
        if vep.vep_plugin:
            details.append(f"Plugin: {vep.vep_plugin.label}")
        if vep.vep_custom:
            details.append("custom")
        if _is_sv_only(vep):
            details.append("structural variants")
        return self._row("VEP", [terms], source_detail=", ".join(details), category=vep.category,
                         source_field=vep.source_field,
                         source_field_processing_description=vep.source_field_processing_description, vep=vep)

    def _column(self, name: str) -> Optional[VariantGridColumn]:
        if self._columns_by_name is None:
            self._columns_by_name = VariantGridColumn.objects.in_bulk()
        return self._columns_by_name.get(name)

    def _calculated_terms(self, vgc_id: str) -> list[SourceTerms]:
        """ A calculated column is under the terms of everything it is calculated from. An input this build
            doesn't annotate contributes nothing, as there's nothing of it to calculate from """
        terms = []
        for input_name in CALCULATED_COLUMN_INPUTS[vgc_id]:
            if input_column := self._column(input_name):
                terms.extend(t for row in self.rows(input_column) for t in row["terms"])
            else:
                terms.append(UNRECORDED)
        return terms

    def _local_row(self, vgc: VariantGridColumn, composite: Optional[VariantGridColumn],
                   override: Optional[SourceTerms]) -> dict:
        """ A column VariantGrid fills without an annotation tool - the variant's own coordinates, ClinVar,
            or something calculated during annotation import """
        if composite is not None and composite.pk == "variant":
            source = "Variant"
        elif vgc.annotation_level == ColumnAnnotationLevel.CLINVAR_LEVEL:
            source = "ClinVar"
        else:
            source = "VariantGrid"
        category = None
        if composite is not None and composite.pk == "classifications":
            category = ColumnAnnotationCategory.CLASSIFICATIONS

        source_detail = ""
        if vgc.pk in CALCULATED_COLUMN_INPUTS:
            source_detail = "calculated"
            terms = self._calculated_terms(vgc.pk)
        elif override:
            terms = [override]
        else:
            terms = [LEVEL_TERMS.get(vgc.annotation_level, UNRECORDED)]
        return self._row(source, terms, source_detail=source_detail, category=category)

    def rows(self, vgc: VariantGridColumn, composite: Optional[VariantGridColumn] = None) -> list[dict]:
        """ Where a column's value comes from - a row per columns version range for a VEP column, and
            nothing at all for a VEP column this build doesn't populate. A VARIANT_COLUMN_TERMS entry
            overrides the terms of the column's source """
        override = variant_column_terms(vgc.variant_column)
        if defs := self.vep_defs(vgc.pk):
            return [self._vep_row(vep, override or _vep_terms(vep)) for vep in defs]
        if vgc.pk in self._vep_referenced:
            return []
        if annotsv := annotsv_columns.for_variant_grid_column(vgc.pk):
            terms = override or ANNOTSV_COLUMN_TERMS.get(vgc.pk, UNRECORDED)
            return [self._row("AnnotSV", [terms], category=annotsv.category, source_field=annotsv.source_field,
                              source_field_processing_description=annotsv.source_field_processing_description)]
        return [self._local_row(vgc, composite, override)]

    def terms(self, vgc: VariantGridColumn) -> tuple[SourceTerms, ...]:
        return _distinct(t for row in self.rows(vgc) for t in row["terms"])


def composite_is_anonymous(drawn_members_anonymous: list[bool]) -> bool:
    """ A composite cell may be drawn for a visitor without a login when any member it draws may be: it then draws
        only those members, as the grid leaves out the members a build doesn't annotate. So the ClinVar members of
        Classifications are shown and its internal classification members are not """
    return any(drawn_members_anonymous)


def anonymous_display_columns(genome_build: Optional[GenomeBuild] = None) -> frozenset[str]:
    """ grid_column_names a page for visitors without a login may draw. Without a genome build, a column must be
        allowed under every source it is filled from on any build """
    sources = ColumnSources(genome_build)
    columns = list(VariantGridColumn.objects.prefetch_related("composite_members__column"))
    anonymous = set()
    composites = []
    for vgc in columns:
        if vgc.is_composite:
            composites.append(vgc)
        elif (rows := sources.rows(vgc)) and all(row["anonymous"] for row in rows):
            anonymous.add(vgc.pk)
    for composite in composites:
        drawn = [m.column.pk in anonymous for m in composite.composite_members.all() if sources.rows(m.column)]
        if composite_is_anonymous(drawn):
            anonymous.add(composite.pk)
    return frozenset(anonymous)


def unreviewed_columns() -> list[str]:
    """ VariantGridColumns with a source no terms are recorded for - each needs an entry in annotation/source_terms.py """
    sources = ColumnSources()
    return sorted(vgc.pk for vgc in VariantGridColumn.objects.filter(composite_members__isnull=True).distinct()
                  if UNRECORDED in sources.terms(vgc))
