import json
from collections.abc import Iterator
from dataclasses import dataclass
from functools import cached_property
from django.conf import settings
from classification.enums import ShareLevel, SpecialEKeys
from classification.models import ClassificationJsonParams, ClassificationGrouping, EvidenceKeyMap, EvidenceVisibility
from classification.models.evidence_mixin import EvidenceMixin
from classification.views.exports_grouping.classification_grouping_export_filter import (
    ClassificationGroupingExportFilter,
    ClassificationGroupingExportFormat,
    ClassificationGroupingExportFormatProperties,
)
from library.django_utils import get_url_from_view_path
from library.django_utils.database_utils import iter_ordered, iter_ordered_batches
from library.utils import batch_iterator

CITATION_PREFETCH_BATCH_SIZE = 100


@dataclass(frozen=True)
class JSONFormatDetails:
    full_detail = False


class ClassificationGroupingExportFormatterJSON(ClassificationGroupingExportFormat):

    @classmethod
    def format_properties(cls) -> ClassificationGroupingExportFormatProperties:
        return ClassificationGroupingExportFormatProperties(
            http_content_type="text/json",
            extension="json",
            delimiter_for_row=",\n"
        )

    def __init__(self,
                 classification_grouping_filter: ClassificationGroupingExportFilter,
                 json_format_details: JSONFormatDetails = JSONFormatDetails()):
        self.json_format_details = json_format_details
        self.evidence_visibility = EvidenceVisibility(classification_grouping_filter.user)
        super().__init__(classification_grouping_filter)

    def header(self) -> list[str]:
        return ['{"records":[']

    @cached_property
    def json_params(self):
        include_data: tuple[bool, set[str]]
        populate_literature_with_citations = False
        if self.json_format_details.full_detail:
            include_data = True
        else:
            include_data = [e_key.key for e_key in self.e_keys.all_keys if e_key.is_vital_key]
            populate_literature_with_citations = settings.CLASSIFICATION_DOWNLOADABLE_JSON_LITERATURE_CITATIONS

        return ClassificationJsonParams(
            current_user=self.classification_grouping_filter.user,
            api_version=2,
            include_data=include_data,
            populate_literature_with_citations=populate_literature_with_citations
        )

    def single_row_generator(self) -> Iterator[str]:
        # classification export looks at a lot of relationships dangling of the latest_classification_modification
        # so select related for records branching off that
        queryset = self.queryset().select_related(
            "allele_origin_grouping",
            "allele_origin_grouping__allele",
            "allele_origin_grouping__allele__clingen_allele",
            "latest_allele_info__grch37",
            "latest_allele_info__grch38",
            "latest_classification_modification__classification__lab__organization",
            "latest_classification_modification__classification__allele",
            "latest_classification_modification__classification__allele_info",
            "latest_classification_modification__classification__clinical_context"
        ).prefetch_related("overlapcontribution_set")

        for batch in iter_ordered_batches(queryset, CITATION_PREFETCH_BATCH_SIZE):
            if self.json_params.populate_literature_with_citations:
                EvidenceMixin.prefetch_citations(cg.latest_classification_modification.classification for cg in batch)
            for cg in batch:
                yield json.dumps(self._to_json(cg))

    def footer(self) -> list[str]:
        return [']}']

    def _to_json(self, cg: ClassificationGrouping):
        evidence_data = {}
        latest_mod = cg.latest_classification_modification
        classification = latest_mod.classification

        evidence_data[SpecialEKeys.C_HGVS] = latest_mod.get(SpecialEKeys.C_HGVS)
        evidence_data[SpecialEKeys.GENOME_BUILD] = latest_mod.get(SpecialEKeys.GENOME_BUILD)

        visible_evidence = self.evidence_visibility.visible_evidence(
            cg.latest_classification_modification.classification,
            latest_mod.evidence
        )
        limited_fields = settings.CLASSIFICATION_DOWNLOADABLE_FIELDS != "*"
        for e_key in EvidenceKeyMap.cached().vital():
            value = visible_evidence.get(e_key.key, {}).get('value')
            if value is not None or limited_fields:
                evidence_data[e_key.key] = visible_evidence.get(e_key.key, {}).get('value')

        # replace literature with citations found anywhere in the record
        if settings.CLASSIFICATION_DOWNLOADABLE_JSON_LITERATURE_CITATIONS:
            # override literature with literature references
            if citations := classification.stored_citations():
                evidence_data[
                    SpecialEKeys.LITERATURE] = f"Citations scanned from this classification by {settings.SITE_NAME}\n" + "\n".join(
                    f"{citation}" for citation in citations)
            else:
                evidence_data[SpecialEKeys.LITERATURE] = None

        # replace condition with resolved condition
        evidence_data[SpecialEKeys.CONDITION] = cg.conditions_obj.full_summary

        # link to allele page as classification grouping page is a bit dull
        evidence_data[SpecialEKeys.SOURCE_URL] = \
            get_url_from_view_path(cg.allele.get_absolute_url()) + \
            f"?refer=csv&seen={self.classification_grouping_filter.date_str}"

        return {
            "lab_record_id": f"CG_{cg.pk}",
            "lab_id": cg.lab.group_name,
            "publish": cg.share_level_obj.value,
            "upsert": evidence_data
        }
