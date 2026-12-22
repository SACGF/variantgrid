import operator
from collections import defaultdict
from functools import cached_property, reduce
from typing import Optional, Tuple

from django.conf import settings
from django.contrib.auth.models import AnonymousUser
from django.db.models import Count, F, Q, QuerySet
from django.http import HttpRequest
from django.utils.safestring import mark_safe
from more_itertools import first
from rest_framework.request import Request
from rest_framework.response import Response
from rest_framework.views import APIView

from classification.enums import (
    ClassificationGroupingSearchTermType,
    ClassificationResultValue,
    EvidenceCategory,
    LabExternalFilter,
    ShareLevel,
    TestingContextBucket,
    TriageDecision,
    TriageStatus,
)
from classification.models import (
    IN_REVIEW_VALUE,
    Classification,
    ClassificationGrouping,
    ClassificationGroupingEntry,
    ClassificationGroupingSearchTerm,
    ClassificationModification,
    DiscordanceReport,
    EvidenceKeyMap,
    ImportedAlleleInfo,
    OverlapContribution,
)
from genes.hgvs import HGVSDisplay
from genes.models import GeneSymbol, TranscriptVersion
from genes.models.models_gene import AmbiguousGeneSymbolAlias
from library.utils import JsonDataType
from ontology.models import OntologySnake, OntologyTerm, OntologyTermRelation
from snpdb.enums import AlleleOriginBucket
from snpdb.genome_build_manager import GenomeBuildManager
from snpdb.models import GenomeBuild, Variant
from snpdb.views.datatable_view import (
    DC,
    CellData,
    DatatableConfig,
    RichColumn,
    SortOrder,
    VisitorDatatableMixin,
)


class ClassificationGroupingColumns(DatatableConfig[ClassificationGrouping]):
    """
    File to display the ClassificationGrouping as data tables.
    This is taking over from ClassificationGroup (in memory merging of rows that then have to be all rendered client side)
    ClassificationColumns - the one classification per row

    Filters are done between a combination of get_initial_query (when on the gene symbol page and if we want the maximum
    number of results to be how many groupings for that gene symbol, rather than presenting the user with
    showing 6 out of 30,000 records)
    and then on filter_query_set when it's a filter that the user can do above and beyond what the page initially loads
    e.g. allele origin filter
    """

    def render_row_header(self, row: CellData) -> JsonDataType:

        matches: Optional[dict[str, str]] = None
        search: Optional[str] = None

        if settings.CLASSIFICATION_ID_FILTER:
            if id_filter := self.get_query_param("id_filter"):
                search = id_filter
                id_filter = id_filter.lower()
                matches = {}

                for cm in self._page_grouping_modifications.get(row.get("id"), []):
                    for id_key in self.id_columns:
                        if (value := cm.get(id_key)) and id_filter in value.lower():
                            matches[id_key] = value

        testing_context = row.get('allele_origin_grouping__testing_context_bucket')
        testing_context_bucket_label: str
        if testing_context == TestingContextBucket.OTHER.value:
            testing_context_bucket_label = "Other Testing Context"
        elif testing_context == TestingContextBucket.SOMATIC_UNKNOWN.value:
            testing_context_bucket_label = "Unknown Testing Context"
        elif testing_context == TestingContextBucket.UNKNOWN.value:
            testing_context_bucket_label = "Unknown Allele Origin"
        else:
            testing_context_bucket_label = TestingContextBucket(testing_context).label

        return {
            "dirty": row.get("dirty"),
            "id": row.get("id"),
            "classification_count": row.get('classification_count'),
            "org_name": row.get('lab__organization__short_name') or row.get('lab__organization__name'),
            "lab_name": row.get('lab__name'),
            "research": settings.CLASSIFICATION_DISTINGUISH_RESEARCH and bool(row.get('lab__classification_settings__research')),
            "research_icon": settings.RESEARCH_ICON,
            "share_level": row.get('share_level'),
            "allele_origin_bucket": row.get('allele_origin_grouping__allele_origin_bucket'),
            "testing_context_bucket": testing_context,
            "testing_context_bucket_label": testing_context_bucket_label,
            "matches": matches,
            "search": search,
            "sample_record_count": self._page_sample_record_counts.get(row.get("id"))
        }

    # def render_latest_curation_date(self, row: CellData) -> JsonDataType:
    #     return {
    #         "curation_date": row["latest_curation_date"],
    #         "classification_id": row["latest_classification_modification__classification_id"]
    #     }

    def render_somatic(self, row: CellData) -> JsonDataType:
        diff_value = row["somatic_difference"]
        if row["allele_origin_grouping__allele_origin_bucket"] != "G":
            if somatic_dict := row["latest_classification_modification__classification__summary__somatic"]:
                somatic_dict["diff"] = diff_value
                if triage_status := self.overlap_pending.get((ClassificationResultValue.SOMATIC_CLINICAL_SIGNIFICANCE, row["pk"])):
                    somatic_dict["pending"] = triage_status.amend_value or IN_REVIEW_VALUE

                return somatic_dict
        return None

    def render_pathogenic(self, row: CellData) -> JsonDataType:
        diff_value = row["pathogenic_difference"]
        result_dict = row["latest_classification_modification__classification__summary__pathogenicity"] or {}
        result_dict["diff"] = diff_value

        if self.grouping_value_type_overlaps.get(row["pk"], {}).get(ClassificationResultValue.ONC_PATH):
            result_dict["overlaps"] = True
            # TODO only show triage link if an overlap requires it (or a triage already exists maybe?)

        result_dict["classification_grouping_id"] = row.get("pk")
        result_dict["triage"] = True

        if triage_status := self.overlap_pending.get((ClassificationResultValue.ONC_PATH, row["pk"])):
            result_dict["pending"] = triage_status.amend_value or IN_REVIEW_VALUE

        return result_dict

    def _render_date(self, row: CellData) -> JsonDataType:
        return {
            "classification_id": row["latest_classification_modification__classification_id"],
            "curation_date": row.get_nested_json("latest_classification_modification__classification__summary__date",
                                                 "date"),
            "date_type": row.get_nested_json("latest_classification_modification__classification__summary__date",
                                             "type")
        }

    @cached_property
    def genome_build_prefs(self) -> list[GenomeBuild]:
        builds = GenomeBuild.builds_with_annotation_priority(GenomeBuildManager.get_current_genome_build())
        return [gb for gb in builds if gb in ImportedAlleleInfo.supported_genome_builds()]

    def render_hgvs(self, row: CellData) -> JsonDataType:
        def get_preferred_hgvs_json() -> dict:
            nonlocal row
            for index, genome_build in enumerate(self.genome_build_prefs):
                if c_hgvs_string := row.get(ImportedAlleleInfo.column_name_for_build(genome_build, "latest_allele_info")):
                    p_hgvs = row.get(ImportedAlleleInfo.column_name_for_build(genome_build, "latest_allele_info", "p_hgvs"))
                    hgvs = HGVSDisplay.parse(dna_hgvs=c_hgvs_string, genome_build=genome_build,
                                             is_desired_build=index == 0, p_hgvs=p_hgvs)
                    return hgvs.to_json()

            imported_hgvs = row["latest_allele_info__imported_c_hgvs"] or row["latest_allele_info__imported_g_hgvs"]
            imported_genome_build = None
            if raw_genome_build := row["latest_allele_info__imported_genome_build_patch_version__genome_build"]:
                imported_genome_build = GenomeBuild.get_name_or_alias(raw_genome_build)

            # A variant HGVS can't write (a gene-level event, a symbolic CNV) matches without getting a c.HGVS.
            # The imported value is shown, so it is labelled with the build it was imported against
            for genome_build in self.genome_build_prefs:
                if row.get(ImportedAlleleInfo.column_name_for_build(genome_build, "latest_allele_info", "variant_id")):
                    display_genome_build = imported_genome_build or genome_build
                    hgvs = HGVSDisplay.parse(dna_hgvs=imported_hgvs, genome_build=display_genome_build,
                                             is_normalised=True,
                                             is_desired_build=display_genome_build == first(self.genome_build_prefs),
                                             is_resolved_without_hgvs=True)
                    return hgvs.to_json()

            # could be dirty and not have a latest_allele_info
            if imported_genome_build:
                hgvs = HGVSDisplay.parse(dna_hgvs=imported_hgvs, genome_build=imported_genome_build, is_normalised=False)
                return hgvs.to_json()
            else:
                return {}

        response = get_preferred_hgvs_json()
        response['allele_id'] = row.get('latest_allele_info__allele_id')
        response['allele_info_id'] = row.get('latest_allele_info__allele_info__id')
        if warning_icon := ImportedAlleleInfo.icon_for(
                status=row.get('latest_allele_info__status'),
                include=row.get('latest_allele_info__latest_validation__include')
        ):
            response.update(warning_icon.as_json())

        return response

    def pre_render(self, qs: QuerySet[DC], rows):
        super().pre_render(qs, rows)

        self._page_grouping_modifications = defaultdict(list)
        if settings.CLASSIFICATION_ID_FILTER and self.get_query_param("id_filter"):
            grouping_ids = [row["id"] for row in rows]
            page_cms = ClassificationModification.objects.filter(
                is_last_published=True,
                classification__classificationgroupingentry__grouping__in=grouping_ids,
            ).select_related("classification").annotate(page_grouping_id=F("classification__classificationgroupingentry__grouping"))
            for cm in sorted(page_cms, key=lambda mod: mod.curated_date_check):
                self._page_grouping_modifications[cm.page_grouping_id].append(cm)

        self._page_sample_record_counts = {}
        if sample_id := self.sample_filter_id:
            self._page_sample_record_counts = dict(
                ClassificationGroupingEntry.objects.filter(grouping_id__in=[row["id"] for row in rows],
                                                           classification__sample_id=sample_id)
                .values("grouping_id").annotate(sample_record_count=Count("pk"))
                .values_list("grouping_id", "sample_record_count")
            )

        overlap_pending: dict[Tuple[ClassificationResultValue, int], TriageDecision] = {}
        for overlap_cont in OverlapContribution.objects.filter(
                classification_grouping__in=qs,
                triage_state__status=TriageStatus.REVIEWED_WILL_FIX).only('triage_state', 'value_type', 'classification_grouping_id'):
            overlap_pending[(overlap_cont.value_type, overlap_cont.classification_grouping_id)] = overlap_cont.triage_state_obj

        self.overlap_pending = overlap_pending

    def get_initial_queryset(self) -> QuerySet[DC]:
        qs = ClassificationGrouping.filter_for_user(self.user, ClassificationGrouping.objects.all())
        qs = qs.exclude(classification_count=0)

        page = self.get_query_param('page_id')

        filters: list[Q] = []

        # run the filters that are perma-applied on certain pages
        if lab_id := self.get_query_param('lab') or self.get_query_param('labs'):
            lab_list = lab_id.split(",")
            filters.append(Q(lab_id__in=lab_list))

        if self.get_query_param('pending') == "true":
            filters.append(Q(overlapcontribution__triage_state__status=TriageStatus.REVIEWED_WILL_FIX))

        if allele_id := self.get_query_param('allele_id'):
            filters.append(Q(allele_origin_grouping__allele_id=int(allele_id)))

        if condition := self.get_query_param('ontology_term_id'):
            if c_filter := self.condition_filter(condition):
                filters.append(c_filter)

        if page == "gene_symbol":
            if gene_symbol_str := self.get_query_param("gene_symbol"):
                if gs_filter := self.gene_symbol_filter(gene_symbol_str):
                    filters.append(gs_filter)

        if dr := self.discordance_report:
            classification_ids = [cm.classification_id for cm in dr.all_classification_modifications]
            group_ids = ClassificationGroupingEntry.objects.filter(
                classification_id__in=classification_ids).values_list('grouping', flat=True)
            filters.append(Q(pk__in=group_ids))

        if filters:
            return qs.filter(*filters)
        else:
            return qs

    def filter_queryset(self, qs: QuerySet[ClassificationGrouping],
                        filter_clinical_significance: bool = True) -> QuerySet[ClassificationGrouping]:
        """
        :param filter_clinical_significance: False for the summary counts, which keep showing every clinical
        significance while the grid is filtered down to one of them
        """
        page = self.get_query_param('page_id')

        # run the filters that are optionally applied

        filters: list[Q] = []
        if lab_id := self.get_query_param('lab'):
            lab_list = lab_id.split(",")
            filters.append(Q(lab_id__in=lab_list))

        if allele_origin := self.get_query_param("allele_origin"):
            if allele_origin != "A":
                if bool(self.get_query_param('allele_id')):
                    # on allele page, don't show "UNKNOWN" when filtering on Germline vs Somatic
                    filters.append(Q(allele_origin_grouping__allele_origin_bucket=allele_origin))
                else:
                    filters.append(Q(allele_origin_grouping__allele_origin_bucket__in=[allele_origin, AlleleOriginBucket.UNKNOWN]))

        if testing_context := self.get_query_param("testing_context"):
            filters.append(Q(allele_origin_grouping__testing_context_bucket=testing_context))

        if filter_clinical_significance:
            if clinical_significance := self.get_query_param("clinical_significance"):
                filters.append(ClassificationGrouping.clinical_significance_q(clinical_significance))

        if settings.CLASSIFICATION_GRID_EXTERNAL_LAB_FILTER:
            if lab_external := self.get_query_param("lab_external"):
                if q := LabExternalFilter(lab_external).filter_q():
                    filters.append(q)

        # for view gene symbol
        if protein_position := self.get_query_param("protein_position"):
            protein_position_transcript_version_id = self.get_query_param("protein_position_transcript_version_id")
            transcript_version = TranscriptVersion.objects.get(pk=protein_position_transcript_version_id)
            variant_qs = Variant.objects.filter(varianttranscriptannotation__transcript_version=transcript_version,
                                                varianttranscriptannotation__protein_position__icontains=protein_position)
            # Join through allele so it works across genome builds
            filters.append(Q(allele_origin_grouping__allele_grouping__allele__variantallele__variant__in=variant_qs))

        if page != "gene_symbol":
            if gene_symbol_str := self.get_query_param("gene_symbol"):
                if gs_filter := self.gene_symbol_filter(gene_symbol_str):
                    filters.append(gs_filter)

        if settings.CLASSIFICATION_ID_FILTER:
            if filter_text := self.get_query_param("id_filter"):
                filters.append(self.id_filter(filter_text))

        if settings.CLASSIFICATION_GRID_SHOW_USERNAME:
            if user_id := self.get_query_param('user'):
                filters.append(self.classification_filter_to_grouping(Q(user__pk=user_id)))

        if sample_id := self.sample_filter_id:
            filters.append(self.classification_filter_to_grouping(Q(sample__pk=sample_id)))

        return qs.filter(*filters)

    @cached_property
    def sample_filter_id(self) -> Optional[str]:
        if settings.CLASSIFICATION_GRID_SHOW_SAMPLE:
            return self.get_query_param('sample')
        return None

    @cached_property
    def discordance_report(self) -> Optional[DiscordanceReport]:
        if discordance_report_id := self.get_query_param('discordance_report'):
            dr = DiscordanceReport.objects.get(pk=discordance_report_id)
            dr.check_can_view(self.user)
            return dr
        return None

    @cached_property
    def id_columns(self) -> list[str]:
        keys = EvidenceKeyMap.instance()
        return [e_key.key for e_key in keys.all_keys if '_id' in e_key.key and
                e_key.evidence_category in (
                    EvidenceCategory.HEADER_PATIENT, EvidenceCategory.HEADER_TEST, EvidenceCategory.SIGN_OFF)]

    def classification_filter_to_grouping(self, cm_q: Q) -> Q:
        return Q(
            pk__in=ClassificationGroupingEntry.objects.filter(
                    classification__in=Classification.objects.filter(cm_q).values_list('pk', flat=True)
                ).values_list('grouping_id', flat=True)
        )

    def id_filter(self, text: str):
        ids_contain_q_list: list[Q] = []
        for id_key in self.id_columns:
            ids_contain_q_list.append(Q(**{f'published_evidence__{id_key}__value__icontains': text}))
        id_filter_q = reduce(operator.or_, ids_contain_q_list)
        return Q(
            pk__in=ClassificationGroupingEntry.objects.filter(
                    classification__in=ClassificationModification.objects.filter(is_last_published=True).filter(
                        id_filter_q).values_list('classification_id', flat=True)
                ).values_list('grouping_id', flat=True)
        )

    def gene_symbol_filter(self, gene_symbol: str) -> Optional[Q]:
        """ An old name or alias filters on the gene it names, an alias of several genes on each of them """
        try:
            gene_symbol_id, _hgnc = GeneSymbol.resolve_name(gene_symbol)
            gene_symbol_ids = [gene_symbol_id] if gene_symbol_id else []
        except AmbiguousGeneSymbolAlias as ambiguous:
            gene_symbol_ids = ambiguous.gene_symbol_ids

        all_strs = []
        for gene_symbol_obj in GeneSymbol.objects.filter(pk__in=gene_symbol_ids):
            all_strs += [gene_symbol_obj.symbol, *gene_symbol_obj.alias_meta.alias_symbol_strs]
        if all_strs:
            return ClassificationGroupingSearchTerm.filter_q(ClassificationGroupingSearchTermType.GENE_SYMBOL,
                                                             [gs.upper() for gs in all_strs])
        return None

    @staticmethod
    def get_ontology_q(ontology_terms: str) -> Q | None:
        condition_filters = []
        for condition in ontology_terms.split(","):
            if c_filter := ClassificationGroupingColumns.condition_filter(condition):
                condition_filters.append(c_filter)
        q = None
        if condition_filters:
            q = reduce(operator.or_, condition_filters)
        return q

    @staticmethod
    def condition_filter(text, must_exist: bool = False) -> Optional[Q]:
        try:
            term = OntologyTerm.get_or_stub(text)
            if must_exist and term.is_stub:
                return None

            all_terms = {term}
            if mondo_term := OntologyTermRelation.as_mondo(term):
                # if we have (or can translate) into a mondo term.
                # get all the direct parent terms and all the direct children terms
                # and then the OMIM equiv of them
                mondo_terms = {mondo_term}
                mondo_terms |= OntologySnake.get_children(mondo_term)
                mondo_terms |= OntologySnake.get_parents(mondo_term)
                all_terms |= mondo_terms
                for term in mondo_terms:
                    if omim_term := OntologyTermRelation.as_omim(term):
                        all_terms.add(omim_term)

            all_strs = [term.id.upper() for term in all_terms]
            return ClassificationGroupingSearchTerm.filter_q(ClassificationGroupingSearchTermType.CONDITION_ID,
                                                             all_strs)
        except ValueError:
            pass
        return None

    def row_columns(self) -> list[str]:
        return ["share_level"]

    def row_css(self, row: CellData) -> Optional[str]:
        if settings.CLASSIFICATION_GRID_FADE_NON_SHARED:
            share_level = ShareLevel(row["share_level"])
            if not share_level.is_discordant_level:
                return "unshared"
        return None

    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.csv_name = "classifications"
        self.overlap_pending: dict[int, TriageDecision] = {}
        self._page_sample_record_counts: dict[int, int] = {}

        genome_build_preferred = first(self.genome_build_prefs)

        self.grouping_value_type_overlaps = {}
        self.set_expand_ajax('classificationGroupingDetailUrl', expected_height=108)
        self.rich_columns = [
            RichColumn(
                key='lab',
                # share_level_sort annotated column
                sort_keys=[
                    'allele_origin_grouping__allele_origin_bucket',
                    'allele_origin_grouping__testing_context_bucket',
                    'allele_origin_grouping__tumor_type_category',
                    'lab__organization__name',
                    'lab__name',
                    'share_level'
                ],
                name='id',
                label='Lab',
                order_sequence=[SortOrder.ASC, SortOrder.DESC],
                renderer=self.render_row_header,
                client_renderer='VCTable.groupIdentifier',
                extra_columns=[
                    'id',
                    'allele_origin_grouping__testing_context_bucket',
                    'allele_origin_grouping__tumor_type_category',
                    'classification_count',
                    'lab__organization__short_name',
                    'lab__organization__name',
                    'lab__name',
                    'lab__classification_settings__research',
					'allele_origin_grouping__allele_origin_bucket',
                    'share_level',
                    'dirty'
                ]
            ),
            RichColumn(
                key=ImportedAlleleInfo.column_name_for_build(genome_build_preferred, "latest_allele_info"),
                # sort_keys=['variant_sort', 'c_hgvs'], # annotated column
                sort_keys=[ImportedAlleleInfo.column_name_for_build(genome_build_preferred, "latest_allele_info",
                                                                    "genomic_sort")],
                name='c_hgvs',
                label=mark_safe(f'HGVS <span class="text-secondary">{genome_build_preferred.name}</span>'),
                renderer=self.render_hgvs,
                client_renderer='VCTable.hgvs',
                order_sequence=[SortOrder.ASC, SortOrder.DESC],
                extra_columns=[
                    "pk",
                    "latest_allele_info__pk",
                    "latest_allele_info__grch37__resolved_hgvs",
                    "latest_allele_info__grch38__resolved_hgvs",
                    "latest_allele_info__grch37__p_hgvs",
                    "latest_allele_info__grch38__p_hgvs",
                    "latest_allele_info__grch37__variant_id",
                    "latest_allele_info__grch38__variant_id",
                    'latest_allele_info__id',
                    'latest_allele_info__allele_id',
                    'latest_allele_info__latest_validation__include',
                    'latest_allele_info__status',
                    'latest_allele_info__imported_c_hgvs',
                    'latest_allele_info__imported_g_hgvs',
                    'latest_allele_info__imported_genome_build_patch_version__genome_build',
                ]
            ),
            RichColumn(
                name="Classification",
                sort_keys=["latest_pathogenicity_sort", "latest_somatic_sort"],
                client_renderer='VCTable.classification',
                renderer=self.render_pathogenic,
                order_sequence=[SortOrder.DESC, SortOrder.ASC],
                extra_columns=[
                    "pk",
                    "latest_classification_modification__classification_id",
                    "latest_classification_modification__classification__summary__pathogenicity",
                    "pathogenic_difference",
                    'share_level'
                ]
            ),
            RichColumn(
                name='somatic_clinical_significances',
                label=mark_safe('Somatic Clinical<br/>Significance'),
                client_renderer="VCTable.somatic_clinical_significance",
                sort_keys=["latest_somatic_sort", "latest_pathogenicity_sort"],
                order_sequence=[SortOrder.DESC, SortOrder.ASC],
                renderer=self.render_somatic,
                extra_columns=[
                    "pk",
                    "lab_id",
                    "latest_classification_modification__classification__summary__somatic",
                    "allele_origin_grouping__allele_origin_bucket",
                    "somatic_difference",
                    'share_level'
                ]
            ),
            RichColumn(
                key="latest_classification_modification__classification__summary__criteria_labels",
                name="latest_criteria",
                label=mark_safe('<span class="text-secondary">Latest</span><br/>Criteria'),
                client_renderer='TableFormat.list_codes'
            ),
            RichColumn(
                key='conditions',
                name='conditions',
                label='Conditions',
                sort_keys=['conditions__sort_text'],
                client_renderer='VCTable.condition',
                order_sequence=[SortOrder.ASC, SortOrder.DESC],
            ),
            RichColumn(
                key="latest_classification_modification__classification__summary__date",
                name="latest_curation_date",
                label=mark_safe('<span class="text-secondary">Latest</span><br/>Curated'),
                sort_keys=["latest_curated_date"],
                client_renderer="VCTable.latest_curation_and_link",
                renderer=self._render_date,
                extra_columns=[
                    "latest_classification_modification__classification_id"
                ],
                order_sequence=[SortOrder.DESC, SortOrder.ASC],
                default_sort=SortOrder.DESC
            )
        ]


class PublicClassificationGroupingColumns(VisitorDatatableMixin, ClassificationGroupingColumns):
    """
    The groupings a visitor without a login sees on a public gene or variant page (#1360): those shared publicly, for
    one gene symbol or allele. Takes no other filter - the ones above can match on sample, user, patient and lab
    record IDs, triage or discordance, so what they leave out would tell a visitor about records that aren't shown.
    """
    SHOWN_COLUMNS = ("id", "c_hgvs", "Classification", "somatic_clinical_significances", "conditions",
                     "latest_curation_date")

    def __init__(self, request: HttpRequest):
        super().__init__(request)
        self.expand_client_renderer = None
        self.expand_client_renderer_kwargs = None
        self.rich_columns = [rc for rc in self.rich_columns if rc.name in self.SHOWN_COLUMNS]
        self._page_grouping_modifications = {}

    def get_initial_queryset(self) -> QuerySet[DC]:
        qs = ClassificationGrouping.filter_for_user(AnonymousUser(), ClassificationGrouping.objects.all())
        qs = qs.exclude(classification_count=0)
        if allele_id := self.get_query_param("allele_id"):
            return qs.filter(allele_origin_grouping__allele_id=allele_id) if allele_id.isdecimal() else qs.none()
        if gene_symbol_str := self.get_query_param("gene_symbol"):
            if gs_filter := self.gene_symbol_filter(gene_symbol_str):
                return qs.filter(gs_filter)
        return qs.none()

    def pre_render(self, qs: QuerySet[DC], rows):
        DatatableConfig.pre_render(self, qs, rows)

    def render_row_header(self, row: CellData) -> JsonDataType:
        return {**super().render_row_header(row), "matches": None, "search": None}

    def render_pathogenic(self, row: CellData) -> JsonDataType:
        return row["latest_classification_modification__classification__summary__pathogenicity"] or {}

    def _render_date(self, row: CellData) -> JsonDataType:
        return {**super()._render_date(row), "classification_id": None}


class ClassificationGroupingCountsView(APIView):
    """
    Clinical significance counts for exactly the rows the grouping datatable would return, so the summary above
    a grid stays in step with the filters applied to it.
    """

    def get(self, request: Request, *args, **kwargs) -> Response:
        columns = ClassificationGroupingColumns(request)
        qs = columns.filter_queryset(columns.get_initial_queryset(), filter_clinical_significance=False)
        counts = ClassificationGrouping.clinical_significance_counts(qs)
        return Response({"counts": [count.to_json() for count in counts]})
