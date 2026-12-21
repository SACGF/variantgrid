import json
from collections import defaultdict

from django.conf import settings
from django.shortcuts import render

from annotation.column_sources import ColumnSources, composite_is_anonymous
from annotation.models import VariantAnnotationVersion
from annotation.source_terms import INTERNAL, credited_sources
from library.django_utils.view_utils import public_page
from library.unit_percent import get_allele_frequency_formatter
from snpdb.enums import ColumnAnnotationLevel
from snpdb.grid_columns.composite_examples import (
    COMPOSITE_EXAMPLE_ROWS,
    SAMPLE_EXAMPLE_COPY_NUMBER,
    SAMPLE_EXAMPLE_PREFIX,
    SAMPLE_EXAMPLE_ROW,
    SAMPLE_EXAMPLE_SAMPLE_NAME,
)
from snpdb.grid_columns.custom_columns import composite_rich_column
from snpdb.grid_columns.grid_sample_columns import COPY_NUMBER_COLUMN, SAMPLE_SORT_KEY_LABELS
from snpdb.grids import (
    AF_UNIT_COLUMNS,
    AbstractVariantGrid,
    get_standard_overrides,
    variant_grid_client_extra,
)
from snpdb.models import UserSettings, VariantGridColumn
from snpdb.views.datatable_view import CellData, RichColumn, rich_column_json

# Composite sections lead the page in the order the level cards below them run
_COMPOSITE_LEVEL_ORDER = [
    None,  # the Variant cell - the identity columns have no annotation level of their own
    ColumnAnnotationLevel.SAMPLE_LEVEL,
    ColumnAnnotationLevel.DATABASE_LEVEL,
    ColumnAnnotationLevel.TRANSCRIPT_LEVEL,
    ColumnAnnotationLevel.VARIANT_LEVEL,
    ColumnAnnotationLevel.HGNC_LEVEL,
    ColumnAnnotationLevel.UNIPROT_LEVEL,
    ColumnAnnotationLevel.CLINVAR_LEVEL,
    ColumnAnnotationLevel.GENE_LEVEL,
]

# The sample call cell is built per sample by the analysis grid rather than catalogued, so its member
# table is written out here - (format column, label, description), zygosity first as the headline
# @see VariantGrid._get_grid_genotype_columns
_SAMPLE_CELL_DESCRIPTION = (
    "Everything the VCF says about this sample's call, in the one cell - the zygosity glyph, the "
    "allele frequency and depths, quality marks for GQ/PL, the caller's copy number and a warning "
    "where the call failed a filter"
)
_SAMPLE_MEMBER_COLUMNS = [
    ("samples_zygosity", "Sample Zygosity", "GT",
     "Zygosity call (HET/HOM_ALT/REF or Unknown)"),
    ("samples_allele_depth", "AD (Allele Depth)", "AD",
     "Unfiltered allele depth, the number of reads that support each of the reported alleles. All reads "
     "at the position (including reads that did not pass the variant caller's filters) are included "
     "in this number, except reads that were considered uninformative. Reads are considered uninformative "
     "when they do not provide enough statistical evidence to support one allele over another."),
    ("samples_allele_frequency", "AF (Allele Frequency)", "AF",
     'Unit value (0-1) of Allele Frequency. From "AF" FORMAT field if present in VCF otherwise calculated '
     'for each allele as <code>AD / (sum of all AD for that locus)</code>. See "VCF Info" tab on VCF page '
     'to see which was used for a particular file.'),
    ("samples_read_depth", "DP (Depth)", "DP",
     "Filtered depth, at the sample level. This gives you the number of filtered reads that support each "
     "of the reported alleles. You can check the variant caller's documentation to see which filters "
     "are applied by default. Only reads that passed the variant caller's filters are included in this "
     "number. However, unlike the AD calculation, uninformative reads are included in DP."),
    ("samples_genotype_quality", "GQ (Genotype Quality)", "GQ",
     "Genotype Quality, the Phred-scaled marginal (or unconditional) probability of the called genotype."),
    ("samples_phred_likelihood", "PL (Phred Likelihood)", "PL",
     "Normalised, Phred-scaled likelihoods for genotypes as defined in the VCF specification"),
    ("samples_filters", "FT (Sample Filters)", "FT",
     "Which of the VCF's filters this sample's call failed, where the caller reports them per "
     "sample rather than per record. The cell only marks a call that failed one"),
    (COPY_NUMBER_COLUMN, "Copy Number", "CN / SM / FC",
     "The caller's copy number over the segment - an integer copy number (CN), a linear copy ratio "
     "(SM) or a fold change (FC), whichever the VCF header declared. The chip is labelled with the "
     "key it came from, since what the number means differs between them"),
]


def _sample_composite_section(format_afs) -> dict:
    """ The sample call cell. The analysis grid builds one of these per sample rather than reading it
        from the catalogue, so its column, member table and example row are all written out here """
    column = VariantGridColumn(grid_column_name="sample_call", variant_column="sample_call",
                               annotation_level=ColumnAnnotationLevel.SAMPLE_LEVEL,
                               label="Sample call", description=_SAMPLE_CELL_DESCRIPTION,
                               model_field=False, queryset_field=False)
    rich_column = RichColumn(
        key=None, name=f"{SAMPLE_EXAMPLE_PREFIX}samples_zygosity", width=140,
        label=f"{SAMPLE_EXAMPLE_SAMPLE_NAME} Zygosity", header_title=_SAMPLE_CELL_DESCRIPTION,
        client_renderer="VariantGridFormat.sampleZygosity",
        client_renderer_kwargs={"samplePrefix": SAMPLE_EXAMPLE_PREFIX,
                                "copyNumber": SAMPLE_EXAMPLE_COPY_NUMBER},
        sort_menu=[{"label": label, "column": f"{SAMPLE_EXAMPLE_PREFIX}{c}"}
                   for c, label in SAMPLE_SORT_KEY_LABELS.items()],
    )
    rows = []
    for i, (format_column, label, source_field, description) in enumerate(_SAMPLE_MEMBER_COLUMNS):
        member_column = VariantGridColumn(grid_column_name=format_column, variant_column=format_column,
                                          annotation_level=ColumnAnnotationLevel.SAMPLE_LEVEL,
                                          label=label, description=description)
        rows.append({
            "column": member_column,
            "source": "VCF",
            "source_detail": "",
            "category": None,
            "source_field": source_field,
            "source_field_processing_description": None,
            "vep": None,
            "min_columns_version": None,
            "max_columns_version": None,
            "terms": (INTERNAL,),
            "anonymous": False,
            "level": ColumnAnnotationLevel.SAMPLE_LEVEL.label,
            "role": "headline" if i == 0 else "sort",
        })
    row = format_afs(dict(SAMPLE_EXAMPLE_ROW), [f"{SAMPLE_EXAMPLE_PREFIX}samples_allele_frequency"])
    return {
        "column": column,
        "level": ColumnAnnotationLevel.SAMPLE_LEVEL.label,
        "level_css": ColumnAnnotationLevel.SAMPLE_LEVEL.label.lower(),
        "rows": rows,
        "sort_by": rows[0]["column"].label,
        "column_json": json.dumps(rich_column_json(rich_column, AbstractVariantGrid.default_column_width)),
        "row_json": json.dumps(row),
        "anonymous": False,
    }


def _member_role(member) -> str:
    """ What a member contributes to its cell - what it reads as, an alternative sort key, or hover detail """
    if member.sort_order == 0:
        return "headline"
    return "sort" if member.in_sort_menu else "hover"


@public_page("annotation")
def view_annotation_descriptions(request, genome_build_name=None):
    genome_build = UserSettings.get_genome_build_or_default(request.user, genome_build_name)
    variantgrid_columns_by_annotation_level = defaultdict(list)
    annotation_run_levels = [ColumnAnnotationLevel.TRANSCRIPT_LEVEL, ColumnAnnotationLevel.VARIANT_LEVEL]
    columns_by_annotation_level = {al.label: [] for al in annotation_run_levels}

    # Columns whose data file isn't configured for this build are left out - the same source of truth as
    # get_vep_command/BulkVEPVCFAnnotationInserter
    column_sources = ColumnSources(genome_build)

    def _column_rows(vgc, composite=None) -> list[dict]:
        rows = column_sources.rows(vgc, composite=composite)
        for row in rows:
            row["column"] = vgc
            row["level"] = vgc.get_annotation_level_display()
        return rows

    # The grid formats unit AFs server side so its CSV matches what it draws - the example rows hold
    # unit values and go through the same formatter, so they follow the deployment's percent setting
    render_unit_af = get_allele_frequency_formatter(
        source_in_percent=False, dest_in_percent=settings.VARIANT_ALLELE_FREQUENCY_CLIENT_SIDE_PERCENT)

    def _format_afs(row: dict, af_columns) -> dict:
        for path in af_columns:
            if path in row:
                row[path] = render_unit_af(CellData(all_data=row, key=path))
        return row

    column_overrides = get_standard_overrides(settings.VARIANT_ALLELE_FREQUENCY_CLIENT_SIDE_PERCENT)
    variant_grid_columns = list(VariantGridColumn.objects.prefetch_related("composite_members__column"))
    VariantGridColumn.annotate_composite_membership(variant_grid_columns)

    def _example_row(vgc, members) -> dict:
        """ The client row the example cell draws. A member this build doesn't annotate is left out, so
            the example goes as sparse as the cell does in the grid """
        paths = {m.column.variant_column for m in members} | {vgc.variant_column}
        row = {path: value for path, value in COMPOSITE_EXAMPLE_ROWS[vgc.pk].items() if path in paths}
        return _format_afs(row, AF_UNIT_COLUMNS)

    def _composite_section(vgc, member_rows, row) -> dict:
        members = [member for member, _ in member_rows]
        rich_column = composite_rich_column(vgc, members, column_overrides)
        drawn_members_anonymous = [all(r["anonymous"] for r in rows) for _, rows in member_rows]
        return {
            "column": vgc,
            "level": vgc.get_annotation_level_display() or "",
            "level_css": (vgc.get_annotation_level_display() or "").lower(),
            "rows": [row for _, rows in member_rows for row in rows],
            "sort_by": members[0].column.label,
            "column_json": json.dumps(rich_column_json(rich_column, AbstractVariantGrid.default_column_width)),
            "row_json": json.dumps(row),
            "anonymous": composite_is_anonymous(drawn_members_anonymous),
            "every_member_anonymous": all(drawn_members_anonymous),
        }

    # (composite, [(member, its rows)]) for the cells this build has anything to draw in - a composite
    # whose members are all unannotated here isn't in the grid either, so the page doesn't list it
    drawn_composites = []
    for vgc in variant_grid_columns:
        if not vgc.is_composite:
            continue
        member_rows = []
        for m in vgc.composite_members.all():
            if rows := _column_rows(m.column, composite=vgc):
                member_rows.append((m, [dict(row, role=_member_role(m)) for row in rows]))
        if member_rows:
            drawn_composites.append((vgc, member_rows))

    # gnomADVariant() and the representative variant cell read the locus columns straight off the row,
    # so every example is drawn on the one fictional variant
    variant_row = next(_example_row(vgc, [m for m, _ in member_rows])
                       for vgc, member_rows in drawn_composites if vgc.pk == "variant")
    composite_sections = [
        _composite_section(vgc, member_rows,
                           {**variant_row, **_example_row(vgc, [m for m, _ in member_rows])})
        for vgc, member_rows in drawn_composites
    ]
    composite_sections.append(_sample_composite_section(_format_afs))
    composite_sections.sort(key=lambda s: (_COMPOSITE_LEVEL_ORDER.index(s["column"].annotation_level),
                                           s["column"].label.lower()))

    for vgc in sorted(variant_grid_columns, key=lambda c: c.pk):
        if vgc.is_composite or vgc.composite_of:
            continue  # members are documented in their composite's section
        if vgc.annotation_level in annotation_run_levels:
            columns_by_annotation_level[vgc.get_annotation_level_display()].extend(_column_rows(vgc))
        else:
            vgc.source_terms = column_sources.terms(vgc)
            vgc.anonymous = all(t.anonymous for t in vgc.source_terms)
            variantgrid_columns_by_annotation_level[vgc.annotation_level].append(vgc)

    # The versions a reader can pick between - every columns version an annotation run has written for
    # this build, and the one the next run will write
    latest_columns_version = column_sources.vep_config.columns_version
    run_columns_versions = VariantAnnotationVersion.objects.filter(genome_build=genome_build) \
        .values_list("columns_version", flat=True)
    columns_versions = sorted(set(run_columns_versions) | {latest_columns_version})

    context = {
        "genome_build": genome_build,
        "composite_sections": composite_sections,
        "example_extra": variant_grid_client_extra(genome_build),
        "variantgrid_columns_by_annotation_level": variantgrid_columns_by_annotation_level,
        "columns_by_annotation_level": columns_by_annotation_level,
        "columns_versions": columns_versions,
        "latest_columns_version": latest_columns_version,
        "anonymous_only": not request.user.is_authenticated,
        "credited_sources": credited_sources(),
    }
    return render(request, "annotation/view_annotation_descriptions.html", context)
