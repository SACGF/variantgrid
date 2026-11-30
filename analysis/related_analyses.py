from collections import defaultdict

from analysis.models.models_analysis import Analysis
from analysis.models.nodes.sources import CohortNode, PedigreeNode, SampleNode, TrioNode
from analysis.models.nodes.sources.duo_node import DuoNode
from analysis.models.nodes.sources.quad_node import QuadNode
from patients.enums import SampleSourceLevel
from patients.sample_grouping import get_source_ids_for_samples


def _related_analyses_ids(user):
    """ A template's source node keeps whatever sample it was built from as an example - that doesn't
        make the template related to the sample """
    return Analysis.filter_for_user(user).filter(template_type__isnull=True).values_list("pk", flat=True)


def sort_analyses_by_date_and_merge_details(all_analysis_details) -> list[tuple[Analysis, str]]:
    sorted_analyses = sorted(all_analysis_details.keys(), key=lambda x: x.created)

    analysis_details = []
    for analysis in sorted_analyses:
        details = ','.join(sorted(all_analysis_details[analysis]))
        analysis_details.append((analysis, details))

    return analysis_details


def get_related_analysis_details_for_samples(user, samples) -> list[tuple[Analysis, str]]:
    """ details are labelled by level, eg "Sample: proband, Patient: Smith, J" """
    names_by_analysis_and_level = defaultdict(lambda: defaultdict(set))
    analyses_ids = _related_analyses_ids(user)

    source_ids = get_source_ids_for_samples([s.pk for s in samples])
    sample_node_qs = SampleNode.objects.filter(SampleNode.get_reading_sources_q(source_ids), analysis__in=analyses_ids)
    for sn in sample_node_qs.select_related("analysis", "sample", "extraction__specimen", "specimen", "patient"):
        source = sn.get_source_object()
        name = source.name if sn.source_level == SampleSourceLevel.SAMPLE else str(source)
        names_by_analysis_and_level[sn.analysis][sn.source_level].add(name)

    analysis_details = []
    for analysis in sorted(names_by_analysis_and_level, key=lambda x: x.created):
        names_by_level = names_by_analysis_and_level[analysis]
        details = ", ".join(f"{SampleSourceLevel(level).label}: {','.join(sorted(names_by_level[level]))}"
                            for level in SampleNode.SOURCE_LEVEL_FIELDS if level in names_by_level)
        analysis_details.append((analysis, details))
    return analysis_details


def get_related_analysis_details_for_cohort(user, cohorts) -> list[tuple[Analysis, str]]:
    all_analysis_details = defaultdict(set)
    analyses_ids = _related_analyses_ids(user)

    for cohort_node in CohortNode.objects.filter(analysis__in=analyses_ids,
                                                 cohort__in=cohorts).select_related("analysis", "cohort"):
        all_analysis_details[cohort_node.analysis].add(str(cohort_node.cohort))
    return sort_analyses_by_date_and_merge_details(all_analysis_details)


def get_related_analysis_details_for_trio(user, trios) -> list[tuple[Analysis, str]]:
    all_analysis_details = defaultdict(set)
    analyses_ids = _related_analyses_ids(user)
    for trio_node in TrioNode.objects.filter(analysis__in=analyses_ids,
                                             trio__in=trios).select_related("analysis", "trio"):
        all_analysis_details[trio_node.analysis].add(str(trio_node.trio))

    return sort_analyses_by_date_and_merge_details(all_analysis_details)


def get_related_analysis_details_for_quad(user, quads) -> list[tuple[Analysis, str]]:
    all_analysis_details = defaultdict(set)
    analyses_ids = _related_analyses_ids(user)
    for quad_node in QuadNode.objects.filter(analysis__in=analyses_ids,
                                             quad__in=quads).select_related("analysis", "quad"):
        all_analysis_details[quad_node.analysis].add(str(quad_node.quad))
    return sort_analyses_by_date_and_merge_details(all_analysis_details)


def get_related_analysis_details_for_duo(user, duos) -> list[tuple[Analysis, str]]:
    all_analysis_details = defaultdict(set)
    analyses_ids = _related_analyses_ids(user)
    for duo_node in DuoNode.objects.filter(analysis__in=analyses_ids,
                                           duo__in=duos).select_related("analysis", "duo"):
        all_analysis_details[duo_node.analysis].add(str(duo_node.duo))
    return sort_analyses_by_date_and_merge_details(all_analysis_details)


def get_related_analysis_details_for_pedigree(user, pedigrees) -> list[tuple[Analysis, str]]:
    all_analysis_details = defaultdict(set)
    analyses_ids = _related_analyses_ids(user)
    for pedigree_node in PedigreeNode.objects.filter(analysis__in=analyses_ids,
                                                     pedigree__in=pedigrees).select_related("analysis", "pedigree"):
        all_analysis_details[pedigree_node.analysis].add(str(pedigree_node.pedigree))

    return sort_analyses_by_date_and_merge_details(all_analysis_details)
