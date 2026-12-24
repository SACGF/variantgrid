import operator
import os
from enum import IntEnum
from functools import cached_property, reduce
from typing import Any, Optional

from django.core.exceptions import PermissionDenied
from django.db.models import (
    Case,
    Count,
    F,
    IntegerField,
    OuterRef,
    QuerySet,
    StringAgg,
    Subquery,
    TextField,
    Value,
    When,
)
from django.db.models.functions import Round
from django.http import HttpRequest
from django.shortcuts import get_object_or_404
from django.urls import reverse

from analysis.models import VariantTag
from annotation.enums.annotation_enums import ClinVarReviewStatus, Pathogenicity
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.models.models_gene_annotation import GeneAnnotationVersion
from annotation.models.models_version import InvalidAnnotationVersionError, VariantAnnotationVersion
from genes.enums import AnnotationConsortium, GeneSymbolAliasSource
from genes.models import (
    CanonicalTranscript,
    CanonicalTranscriptCollection,
    GeneAnnotationRelease,
    GeneCoverageCanonicalTranscript,
    GeneCoverageCollection,
    GeneList,
    GeneListGeneSymbol,
    GeneSymbol,
    GeneSymbolWiki,
    ReleaseGeneVersion,
    SampleGeneList,
    TranscriptVersion,
)
from genes.sample_gene_lists import get_sample_gene_coverage
from library.utils import JsonDataType, pretty_label
from snpdb.enums import ImportStatus
from snpdb.grids import AbstractVariantGrid, get_standard_overrides
from snpdb.models import Q, VariantGridColumn
from snpdb.models.models_genome import Contig, GenomeBuild
from snpdb.models.models_variant import Variant
from snpdb.utils import get_genome_build_or_404
from snpdb.variant_queries import (
    get_variant_queryset_for_gene_symbol,
    variant_qs_filter_has_internal_data,
)
from snpdb.views.datatable_view import (
    CellData,
    DatatableConfig,
    RichColumn,
    SortOrder,
    VisitorDatatableMixin,
)
from uicore.templatetags.js_tags import format_unit_as_percent
from variantopedia.public_access import public_gene_variants


class GeneListColumns(DatatableConfig[GeneList]):
    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.rich_columns = [
            RichColumn('id',
                       renderer=self.view_primary_key,
                       client_renderer='TableFormat.linkUrl'),
            RichColumn('name'),
            RichColumn('user__username', name='user', orderable=True),
            RichColumn('import_status', orderable=True, renderer=self.render_import_status),
            RichColumn('created', client_renderer='TableFormat.timestamp', orderable=True),
            RichColumn('modified', client_renderer='TableFormat.timestamp', orderable=True,
                       default_sort=SortOrder.DESC),
            RichColumn('num_genes'),
        ]

    @staticmethod
    def render_import_status(row: dict[str, Any]):
        return ImportStatus(row["import_status"]).label

    def get_initial_queryset(self) -> QuerySet[GeneList]:
        qs = GeneList.filter_for_user(self.user, success_only=False)
        qs = qs.filter(category__isnull=True)  # only show non-special ones
        qs = qs.select_related("user")  # 'user__username' column - avoid a query per row
        # Count genes via a subquery rather than Count() + GROUP BY: the GROUP BY makes DataTables'
        # unfiltered .count() aggregate every gene list's symbols just to count the lists themselves.
        num_genes_qs = GeneListGeneSymbol.objects.filter(gene_list=OuterRef("pk")) \
            .order_by().values("gene_list").annotate(c=Count("pk")).values("c")
        return qs.annotate(num_genes=Subquery(num_genes_qs, output_field=IntegerField()))

    def filter_queryset(self, qs: QuerySet[GeneList]) -> QuerySet[GeneList]:
        if gene_symbol_id := self.get_query_param('gene_symbol'):  # This is on gene page
            gene_symbol = get_object_or_404(GeneSymbol, pk=gene_symbol_id)
            qs = GeneList.visible_gene_lists_containing_gene_symbol(qs, gene_symbol)
        return qs


class GeneListGenesColumns(DatatableConfig[GeneListGeneSymbol]):
    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.rich_columns = [
            RichColumn('original_name', orderable=True),
            RichColumn('gene_symbol', orderable=True, client_renderer="renderGeneSymbol"),
            RichColumn('gene_symbol_alias__source', orderable=True, name='Alias',
                       renderer=self.render_alias_source),
        ]

        self.annotation_releases = {}
        for release in self._get_gene_annotation_releases():
            field_name = f"release_{release.pk}"
            self.annotation_releases[field_name] = release
            # Release names have dots in them (eg "v110.20230601") which DataTables reads as nested data
            self.rich_columns.append(RichColumn(field_name, label=str(release), orderable=True))

    def _get_gene_annotation_releases(self) -> list['GeneAnnotationRelease']:
        return VariantAnnotationVersion.latest_gene_annotation_releases()

    def _get_gene_list(self):
        """ Default is to get list, doing security check against request.user """
        gene_list_id = self.get_query_param("gene_list_id")
        return GeneList.get_for_user(self.user, gene_list_id, success_only=False)

    def get_initial_queryset(self) -> QuerySet[GeneList]:
        gene_list = self._get_gene_list()
        queryset = GeneListGeneSymbol.objects.filter(gene_list=gene_list)

        annotation_kwargs = {}
        for field_name, release in self.annotation_releases.items():
            annotation_kwargs[field_name] = GeneListGeneSymbol.get_joined_genes_qs_annotation_for_release(release)

        return queryset.annotate(**annotation_kwargs)

    @staticmethod
    def render_alias_source(row: dict[str, Any]):
        if alias_source := row["gene_symbol_alias__source"]:
            return GeneSymbolAliasSource(alias_source).label
        return ""


class GeneAttention(IntEnum):
    """ Why a gene on a sample's Genes Of Interest tab needs a look - worst last, so the grid sorts those first """
    OK = 0
    BELOW_MIN_DEPTH = 1
    NO_COVERAGE = 2
    UNMATCHED_SYMBOL = 3

    @property
    def label(self) -> str:
        return {
            GeneAttention.OK: "",
            GeneAttention.BELOW_MIN_DEPTH: "Below minimum depth",
            GeneAttention.NO_COVERAGE: "No coverage data",
            GeneAttention.UNMATCHED_SYMBOL: "Unmatched symbol",
        }[self]


class SampleGeneListGenesColumns(DatatableConfig[GeneListGeneSymbol]):
    """ A sample gene list's genes with the sample's coverage of each (its best canonical transcript), the
        ones needing a look highlighted and sorted first; send attention_only=true for just those (#2844) """

    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.sample_gene_list = get_object_or_404(SampleGeneList.filter_for_user(self.user).select_related("sample"),
                                                  pk=self.get_query_param("sample_gene_list_id"))
        sample = self.sample_gene_list.sample
        self.gene_coverage_collection = get_sample_gene_coverage(sample)
        self.min_depth = sample.get_minimum_coverage_required()

        self.rich_columns = [
            RichColumn('original_name', label="Gene List Name", orderable=True),
            RichColumn('gene_symbol', orderable=True, client_renderer="renderGeneSymbol"),
        ]
        if self.gene_coverage_collection:
            self.rich_columns += [
                RichColumn('coverage_transcript', label="Transcript", orderable=True),
                RichColumn('coverage_min', label="Min", orderable=True, css_class="num"),
                RichColumn('coverage_mean', label="Mean", orderable=True, css_class="num", client_renderer="TableFormat.number"),
                RichColumn('coverage_percent_20x', label="% 20x", orderable=True, css_class="num", client_renderer="TableFormat.number"),
            ]
        self.rich_columns.append(RichColumn('attention', label="Needs attention", orderable=True,
                                            default_sort=SortOrder.DESC, renderer=self.render_attention))

    @staticmethod
    def render_attention(row: CellData) -> str:
        return GeneAttention(row["attention"]).label

    def row_css(self, row: CellData) -> Optional[str]:
        if row["attention"] != GeneAttention.OK:
            return "table-warning"
        return None

    def get_initial_queryset(self) -> QuerySet[GeneListGeneSymbol]:
        qs = GeneListGeneSymbol.objects.filter(gene_list=self.sample_gene_list.gene_list_id)
        attention_whens = [When(gene_symbol__isnull=True, then=Value(GeneAttention.UNMATCHED_SYMBOL))]
        if self.gene_coverage_collection:
            # A gene can have coverage on several canonical transcripts: it is covered if any one reaches min depth
            best_coverage = self.gene_coverage_collection.get_canonical_transcript_coverage().filter(
                gene_symbol=OuterRef("gene_symbol")).order_by("-min")
            qs = qs.annotate(coverage_transcript=Subquery(best_coverage.values("transcript__identifier")[:1]),
                             coverage_min=Subquery(best_coverage.values("min")[:1]),
                             coverage_mean=Round(Subquery(best_coverage.values("mean")[:1]), 1),
                             coverage_percent_20x=Round(Subquery(best_coverage.values("percent_20x")[:1]), 1))
            attention_whens += [
                When(coverage_min__isnull=True, then=Value(GeneAttention.NO_COVERAGE)),
                When(coverage_min__lt=self.min_depth, then=Value(GeneAttention.BELOW_MIN_DEPTH)),
            ]
        return qs.annotate(attention=Case(*attention_whens, default=Value(GeneAttention.OK),
                                          output_field=IntegerField()))

    def filter_queryset(self, qs: QuerySet[GeneListGeneSymbol]) -> QuerySet[GeneListGeneSymbol]:
        if self.get_query_param("attention_only") == "true":
            qs = qs.exclude(attention=GeneAttention.OK)
        return qs


class GeneSymbolVariantsGrid(AbstractVariantGrid):
    """ Uses custom columns subtracting away the gene annotations (as they're displayed above) """
    grid_name = 'Gene Variants'

    def __init__(self, request: HttpRequest, gene_symbol=None, genome_build_name=None,
                 extra_filters: Optional[dict] = None, **kwargs):
        url_kwargs = request.resolver_match.kwargs if request.resolver_match else {}
        self.gene_symbol = get_object_or_404(GeneSymbol, pk=gene_symbol or url_kwargs["gene_symbol"])
        self.genome_build = GenomeBuild.get_name_or_alias(genome_build_name
                                                          or url_kwargs["genome_build_name"])
        self.annotation_version = AnnotationVersion.latest(self.genome_build)
        self._extra_filters = extra_filters
        super().__init__(request, **kwargs)

    @cached_property
    def extra_filters(self) -> Optional[dict]:
        """ The page sends its hotspot/tag selection as extra_filters """
        if self._extra_filters is not None:
            return self._extra_filters
        return self.get_query_json("extra_filters")

    @cached_property
    def show_clinvar(self) -> bool:
        """ By default only variants with internal data (in samples, classified or tagged) - the page's
            'Include ClinVar' toggle adds the ClinVar records """
        return self.get_query_param("show_clinvar") == "true"

    def _get_rich_columns(self) -> list[RichColumn]:
        """ Drop the gene columns - they'd be the same on every row, and the page shows them above """
        rich_columns = []
        for rc in super()._get_rich_columns():
            if any(gene_field in rc.name for gene_field in ["__transcript_version__", "__gene__"]):
                continue
            if rc.name == "locus__position":
                rc.default_sort = SortOrder.ASC
            rich_columns.append(rc)
        return rich_columns

    def _get_base_queryset(self) -> QuerySet:
        genes_qs = get_variant_queryset_for_gene_symbol(self.gene_symbol, self.annotation_version)
        return variant_qs_filter_has_internal_data(genes_qs, self.annotation_version, show_clinvar=self.show_clinvar)

    def _get_q(self) -> Optional[Q]:
        q_list = []
        if extra_filters := self.extra_filters:
            # Hotspot filters
            if protein_position := extra_filters.get("protein_position"):
                transcript_version = TranscriptVersion.objects.get(pk=extra_filters["protein_position_transcript_version_id"])
                q_list.append(Q(varianttranscriptannotation__transcript_version=transcript_version,
                                varianttranscriptannotation__protein_position__icontains=protein_position))
            if tag_ids := extra_filters.get("tags"):
                # Any of the tags - @see the tag counts summary above the grid
                tags_qs = VariantTag.objects.filter(tag__in=tag_ids)
                alleles_qs = tags_qs.values_list("variant__variantallele__allele")
                q_list.append(Q(variantallele__allele__in=alleles_qs))

        q = None
        if q_list:
            q = reduce(operator.and_, q_list)
        return q


class PublicGeneSymbolVariantsColumns(VisitorDatatableMixin, DatatableConfig[Variant]):
    """ The variants of a gene a visitor without a login sees (#1360): those in ClinVar or publicly classified. Its
        columns are fixed and every source's terms allow showing them (annotation/source_terms.py). It has no filter
        builder, tags or sample counts, which could be used to find out about variants it doesn't list """
    page_pks_first = True
    cache_stable_params = True

    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.gene_symbol = get_object_or_404(GeneSymbol, pk=self.get_query_param("gene_symbol"))
        self.genome_build = get_genome_build_or_404(self.get_query_param("genome_build_name"))
        self.annotation_version = AnnotationVersion.latest(self.genome_build)
        self.rich_columns = [
            RichColumn(key="id", label="Variant", renderer=self.render_variant, client_renderer="TableFormat.linkUrl",
                       orderable=True, sort_keys=["unindexed_position"], default_sort=SortOrder.ASC,
                       extra_columns=["locus__contig__name", "locus__position", "locus__ref__seq", "alt__seq",
                                      "svlen"]),
            RichColumn(key="variantannotation__hgvs_c", label="c.HGVS", orderable=True),
            RichColumn(key="variantannotation__hgvs_p", label="p.HGVS", orderable=True),
            RichColumn(key="variantannotation__consequence", label="Consequence", orderable=True,
                       renderer=self.render_words),
            RichColumn(key="variantannotation__gnomad_af", label="gnomAD AF", orderable=True,
                       renderer=self.render_frequency),
            RichColumn(key="clinvar__clinical_significance", label="ClinVar", orderable=True,
                       sort_keys=["clinvar__highest_pathogenicity"],
                       extra_columns=["clinvar__highest_pathogenicity"], renderer=self.render_clinvar,
                       client_renderer="TableFormat.classificationPill"),
            RichColumn(key="clinvar__review_status", label="ClinVar stars", renderer=self.render_stars),
        ]

    def render_variant(self, row: CellData) -> JsonDataType:
        text = Variant.format_tuple(row["locus__contig__name"], row["locus__position"], row["locus__ref__seq"],
                                    row["alt__seq"], row["svlen"], abbreviate=True)
        return {"text": text, "url": reverse("view_variant_genome_build",
                                             kwargs={"variant_id": row["id"],
                                                     "genome_build_name": self.genome_build.name})}

    @staticmethod
    def render_words(row: CellData) -> JsonDataType:
        return (row.value or "").replace("_", " ").replace("&", ", ")

    @staticmethod
    def render_clinvar(row: CellData) -> JsonDataType:
        """ In ClinVar's own words, as a visitor may not know our abbreviations """
        if not row.value:
            return None
        # A conflicting variant's highest_pathogenicity is its highest submission, not ClinVar's verdict
        level = None if row.value.startswith("Conflicting_") else row["clinvar__highest_pathogenicity"]
        return {"text": PublicGeneSymbolVariantsColumns.render_words(row),
                "level": Pathogenicity(level).short_label if level else None}

    @staticmethod
    def render_frequency(row: CellData) -> JsonDataType:
        return "" if row.value is None else format_unit_as_percent(row.value)

    @staticmethod
    def render_stars(row: CellData) -> JsonDataType:
        return ClinVarReviewStatus(row.value).stars() if row.value else None

    def get_initial_queryset(self) -> QuerySet[Variant]:
        genes_qs = get_variant_queryset_for_gene_symbol(self.gene_symbol, self.annotation_version)
        # An expression, so Postgres sorts the gene's variants rather than walking the position index from the start of
        # the genome until it reaches the gene, which it otherwise picks for a gene with many variants (#3099)
        genes_qs = genes_qs.annotate(unindexed_position=F("locus__position") + 0)
        return public_gene_variants(genes_qs, self.annotation_version)


def _gene_field_path(variant_column: str) -> str:
    """ A VariantGridColumn path rooted at Variant -> the same column rooted at ReleaseGeneVersion """
    gene_column = variant_column.replace("variantannotation__", "").replace("transcript_version__", "")
    if gene_column.startswith("gene__"):
        gene_column = "gene_version__" + gene_column
    return gene_column


def _gene_catalogue_columns() -> list[tuple[str, Optional[VariantGridColumn]]]:
    """ (ReleaseGeneVersion field path, the VariantGridColumn it is the gene level of) for every gene
        column in the variant grid catalogue - symbol, identifier and version first, the rest in
        catalogue order. The version has no catalogue column """
    q_gene = Q(variant_column__contains='__gene__') | Q(variant_column__contains='__gene_version__')
    catalogue = {_gene_field_path(c.variant_column): c for c in VariantGridColumn.objects.filter(q_gene).order_by("pk")}
    first_fields = ["gene_version__gene_symbol__symbol", "gene_version__gene__identifier", "gene_version__version"]
    fields = first_fields + [f for f in catalogue if f not in first_fields]
    return [(f, catalogue.get(f)) for f in fields]


class GenesColumns(DatatableConfig[ReleaseGeneVersion]):
    """ Shows genes / symbols in a gene annotation release. Its columns are the gene level ones of the
        variant grid catalogue, drawn the way the variant grids draw them: catalogue label, tooltip,
        width and cell renderer, laid out table-layout: fixed with every cell clipped to one line, so
        a gene with thousands of interactors takes the same row as any other (#2251) """
    grid_name = "Gene Release"
    server_csv_download = True
    search_box_enabled = True
    scroll_x = True
    table_class = AbstractVariantGrid.table_class
    default_column_width = AbstractVariantGrid.default_column_width
    # The unfiltered count is every gene in the release joined to its annotation, and only feeds the
    # "(filtered from N total)" text
    count_unfiltered = False

    GENE_SYMBOL_FIELD = "gene_version__gene_symbol__symbol"
    CLIENT_OVERRIDE_KEYS = ("client_renderer", "client_renderer_kwargs")

    def __init__(self, request: HttpRequest):
        super().__init__(request)
        column_overrides = get_standard_overrides(af_show_in_percent=False)
        self.rich_columns = []
        for field, column in _gene_catalogue_columns():
            kwargs = {"label": pretty_label(field.split("__")[-1])}
            if column:
                override = column_overrides.get(column.variant_column, {})
                kwargs.update(label=column.label, header_title=column.description, width=column.width,
                              **{k: override[k] for k in self.CLIENT_OVERRIDE_KEYS if k in override})
            if field == self.GENE_SYMBOL_FIELD:
                kwargs.update(search=True, default_sort=SortOrder.ASC, client_renderer='renderGeneSymbol')
            self.rich_columns.append(RichColumn(key=field, orderable=True, **kwargs))

    def _get_gene_annotation_release_id(self) -> int:
        if release_id := self.get_query_param("gene_annotation_release_id"):
            return int(release_id)
        genome_build = GenomeBuild.get_name_or_alias(self.get_query_param("genome_build_name"))
        av = AnnotationVersion.latest(genome_build)
        return av.gene_annotation_version.gene_annotation_release_id

    def get_initial_queryset(self) -> QuerySet[ReleaseGeneVersion]:
        gene_annotation_release_id = self._get_gene_annotation_release_id()
        gene_annotation_version = GeneAnnotationVersion.objects.filter(
            gene_annotation_release_id=gene_annotation_release_id).order_by("annotation_date").last()
        if gene_annotation_version is None:
            raise InvalidAnnotationVersionError(
                f"No gene annotation version for gene_annotation_release: {gene_annotation_release_id}")

        return ReleaseGeneVersion.objects.filter(
            release_id=gene_annotation_release_id,
            gene_version__gene__geneannotation__version=gene_annotation_version)

    def get_csv_name(self) -> str:
        """ Server CSV downloads carry the page's filter params, so a contig page's export is named after it """
        name_parts = ["genes", self.get_query_param("genome_build_name")]
        if contig_id := self.get_query_param("contig_id"):
            name_parts.append(get_object_or_404(Contig, pk=contig_id).name)
        return "_".join(name_parts)

    def filter_queryset(self, qs: QuerySet[ReleaseGeneVersion]) -> QuerySet[ReleaseGeneVersion]:
        if contig_id := self.get_query_param("contig_id"):
            # Not 'start' - that's the DataTables page offset
            start = self.get_query_param("region_start")
            end = self.get_query_param("region_end")
            if start and end:
                contig = get_object_or_404(Contig, pk=contig_id)
                genome_build = GenomeBuild.get_name_or_alias(self.get_query_param("genome_build_name"))
                # Evaluated once here, rather than the overlap query running again for the count and the page
                gene_versions = list(TranscriptVersion.get_gene_version_ids_in_region(genome_build, contig,
                                                                                      int(start), int(end)))
            else:
                gene_versions = TranscriptVersion.objects.filter(contig_id=contig_id).values_list("gene_version_id",
                                                                                                  flat=True)
            qs = qs.filter(gene_version__in=gene_versions)

        if column := self.get_query_param("column"):
            if column not in {rc.key for rc in self.enabled_columns}:
                raise PermissionDenied(f"Bad column '{column}'")
            is_null = self.get_query_param("is_null") == "true"
            qs = qs.filter(**{f"{column}__isnull": is_null})
        return qs


class CanonicalTranscriptCollectionColumns(DatatableConfig[CanonicalTranscriptCollection]):
    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.rich_columns = [
            RichColumn('id',
                       renderer=self.view_primary_key,
                       client_renderer='TableFormat.linkUrl'),
            RichColumn('filename', renderer=self.render_filename),
            RichColumn('description'),
            RichColumn('annotation_consortium', orderable=True, renderer=self.render_annotation_consortium),
            RichColumn('created', client_renderer='TableFormat.timestamp', orderable=True),
            RichColumn('modified', client_renderer='TableFormat.timestamp', orderable=True,
                       default_sort=SortOrder.DESC),
            RichColumn('enrichment_kits'),
            RichColumn('num_transcripts'),
        ]

    @staticmethod
    def render_filename(row: dict[str, Any]):
        filename = row["filename"]
        return os.path.basename(filename)

    @staticmethod
    def render_annotation_consortium(row: dict[str, Any]):
        return AnnotationConsortium(row["annotation_consortium"]).label

    def get_initial_queryset(self) -> QuerySet[GeneList]:
        qs = CanonicalTranscriptCollection.filter_for_user(self.user)
        return qs.annotate(enrichment_kits=StringAgg("enrichmentkit__name", Value(','), output_field=TextField()),
                           num_transcripts=Count("canonicaltranscript"))

    def filter_queryset(self, qs: QuerySet[GeneList]) -> QuerySet[GeneList]:
        if gene_symbol_id := self.get_query_param('gene_symbol'):  # This is on gene page
            gene_symbol = get_object_or_404(GeneSymbol, pk=gene_symbol_id)
            qs = GeneList.visible_gene_lists_containing_gene_symbol(qs, gene_symbol)
        return qs


class CanonicalTranscriptColumns(DatatableConfig[CanonicalTranscript]):
    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.rich_columns = [
            RichColumn('gene_symbol__symbol', label="Matched Gene Symbol"),
            RichColumn('transcript__identifier', label="Matched Transcript"),
            RichColumn('original_gene_symbol'),
            RichColumn('original_transcript'),
        ]

    @staticmethod
    def render_annotation_consortium(row: dict[str, Any]):
        return AnnotationConsortium(row["annotation_consortium"]).label

    def get_initial_queryset(self) -> QuerySet[GeneList]:
        return CanonicalTranscript.objects.filter(collection__in=CanonicalTranscriptCollection.filter_for_user(self.user))

    def filter_queryset(self, qs: QuerySet[GeneList]) -> QuerySet[GeneList]:
        if collection_id := self.get_query_param('collection_id'):
            qs = qs.filter(collection_id=collection_id)
        return qs


class QCGeneCoverageColumns(DatatableConfig[GeneCoverageCanonicalTranscript]):
    """ Coverage for the genes in a GeneCoverageCollection, optionally restricted to gene lists """
    grid_name = "QC"
    server_csv_download = True

    def __init__(self, request: HttpRequest):
        super().__init__(request)
        # With a minimum depth, genes below it are highlighted and (sorting on min) come first
        min_depth = self.get_query_param("min_depth")
        self.min_depth = int(min_depth) if min_depth is not None else None
        min_sort = SortOrder.ASC if self.min_depth is not None else None
        self.rich_columns = [
            RichColumn(key="gene_symbol__symbol", label="Gene Symbol", orderable=True,
                       client_renderer='renderGeneSymbol'),
            RichColumn(key="transcript__identifier", label="Transcript", orderable=True),
            RichColumn(key="original_gene_symbol", label="Original Symbol", orderable=True),
            RichColumn(key="original_transcript", label="Original Transcript", orderable=True),
            RichColumn(key="min", label="Min", orderable=True, css_class="num", default_sort=min_sort),
            RichColumn(key="mean", label="Mean", orderable=True, css_class="num"),
            RichColumn(key="std_dev", label="Std Dev", orderable=True, css_class="num"),
            RichColumn(key="percent_1x", label="% 1x", orderable=True, css_class="num"),
            RichColumn(key="percent_10x", label="% 10x", orderable=True, css_class="num"),
            RichColumn(key="percent_20x", label="% 20x", orderable=True, css_class="num"),
        ]

    def row_css(self, row: CellData) -> Optional[str]:
        if self.min_depth is not None and row["min"] < self.min_depth:
            return "table-warning"
        return None

    def get_coverage_q(self, gene_symbols) -> Q:
        if gene_symbols:
            return Q(gene_symbol__in=gene_symbols)
        return Q()

    def get_initial_queryset(self) -> QuerySet[GeneCoverageCanonicalTranscript]:
        gene_coverage_collection = get_object_or_404(GeneCoverageCollection,
                                                     pk=self.get_query_param("gene_coverage_collection_id"))
        gene_symbols = set()
        if gene_list_id_list := self.get_query_param("gene_list_id_list"):
            for gene_list_id in gene_list_id_list.split("/"):
                gene_list = GeneList.get_for_user(self.user, gene_list_id, success_only=False)
                gene_symbols.update(gene_list.get_gene_names())

        if gene_coverage_collection.data_archived:
            return GeneCoverageCanonicalTranscript.objects.none()
        q = self.get_coverage_q(gene_symbols)
        return gene_coverage_collection.get_canonical_transcript_coverage().filter(q)


class UncoveredGenesColumns(QCGeneCoverageColumns):
    def row_css(self, row: CellData) -> Optional[str]:
        return None  # Every row is below the minimum depth

    def get_coverage_q(self, gene_symbols) -> Q:
        q = super().get_coverage_q(gene_symbols)
        return q & Q(min__lt=self.min_depth)


class GeneSymbolWikiColumns(DatatableConfig[GeneSymbolWiki]):
    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.server_csv_download = True

        self.rich_columns = [
            RichColumn('gene_symbol', orderable=True, client_renderer="renderGeneSymbol"),
            RichColumn('markdown'),
            RichColumn('last_edited_by__username', name='user', orderable=True),
            RichColumn('created', client_renderer='TableFormat.timestamp', orderable=True),
            RichColumn('modified', client_renderer='TableFormat.timestamp', orderable=True,
                       default_sort=SortOrder.DESC),
        ]

    def get_initial_queryset(self) -> QuerySet[GeneSymbolWiki]:
        return GeneSymbolWiki.objects.all()
