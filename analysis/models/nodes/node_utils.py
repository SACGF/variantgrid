"""
Node graph operations that span the whole analysis: get_toposorted_nodes (parents before children),
get_nodes_by_id, reload_analysis_nodes (bump versions and requeue, optionally only error nodes),
get_hidden_error_node_statuses (hidden template branches that would only error, so are never loaded),
update_analysis_tag_node_counts and update_node_warnings (a tag or a re-sent VCF does not bump versions, so
these rewrite a version's counts and warnings in place), get_nodes_reading_sample_q (the nodes a sample reaches),
cancel_node_tasks (stop running loads) and get_rendering_dict for the DAG canvas. The per-node
lifecycle is analysis_node.py; scheduling is analysis/tasks/.
"""
import json
import logging
import random
import time
from collections import defaultdict
from dataclasses import asdict

from auditlog.context import disable_auditlog
from celery.canvas import Signature
from celery.contrib.abortable import AbortableAsyncResult
from django.conf import settings
from django.db import connection, transaction
from django.db.models import F, QuerySet
from django.db.models.query_utils import Q
from django.utils import timezone

from analysis.enums import NodeErrorSource, NodeStatus
from analysis.exceptions import NonFatalNodeError
from analysis.models import Analysis
from analysis.models.nodes.analysis_node import AnalysisEdge, AnalysisNode
from analysis.models.nodes.node_counts import (
    get_tag_node_counts_dict,
    get_tagged_variant_ids_by_label,
)
from analysis.models.nodes.node_query_mixin import node_query_planner_settings
from analysis.models.nodes.node_version import NodeTask, NodeVersion
from library.django_utils.database_utils import signal_backends, wait_for_backends_to_stop
from library.utils.collection_utils import toposort_groups
from patients.enums import SampleSourceLevel
from patients.sample_grouping import get_patient_for_source
from snpdb.enums import TagFilter
from variantgrid.celery import app

CREATE_AND_LAUNCH_TASK = "analysis.tasks.analysis_update_tasks.create_and_launch_analysis_tasks"
DELETE_OLD_NODE_VERSIONS_TASK = "analysis.tasks.node_update_tasks.delete_analysis_old_node_versions"


def get_nodes_by_id(nodes_qs):
    nodes_by_id = {}

    for node in nodes_qs:
        nodes_by_id[node.id] = node
    return nodes_by_id


def get_child_position(parent):
    """ Children go along the flow from their parent - to the right in horizontal mode, below in vertical """
    if parent.analysis.analysis_horizontal_mode:
        child_x_offset, child_y_offset = 100, 50
    else:
        child_x_offset, child_y_offset = 50, 100
    x = parent.x + child_x_offset + random.randrange(-10, 10)
    y = parent.y + child_y_offset + random.randrange(-10, 10)
    return x, y


def get_parent_value_dag_dictionary(nodes):
    """ Create dict that's used for toposort:

        Dependencies are expressed as a dictionary whose keys are items
        and whose values are a set of dependent items aka 'parent value DAG' """

    graph = defaultdict(set)

    for node_id in nodes:
        graph[node_id] = set()

    query = Q(parent__in=nodes) | Q(child__in=nodes)
    qs = AnalysisEdge.objects.filter(query).values_list('parent_id', 'child_id')  # @UndefinedVariable
    for parent_id, child_id in qs:
        graph[child_id].add(parent_id)
    return graph


def get_toposorted_nodes(nodes_qs):
    nodes = get_nodes_by_id(nodes_qs)
    parent_value_data = get_parent_value_dag_dictionary(nodes)
    return get_toposorted_nodes_from_parent_value_data(nodes, parent_value_data)


def get_toposorted_nodes_from_parent_value_data(nodes, parent_value_data):
    topo_sorted_nodes = []
    for grp in toposort_groups(parent_value_data):
        nodes_group = []
        for node_id in grp:
            node = nodes.get(node_id)
            if node:
                nodes_group.append(node)
        if nodes_group:
            topo_sorted_nodes.append(nodes_group)

    return topo_sorted_nodes


def update_analysis(analysis_id):
    """ Launches async job to update analysis """

    # Both by name - node_update_tasks imports cancel_node_tasks from here
    Signature(DELETE_OLD_NODE_VERSIONS_TASK, args=(analysis_id,)).apply_async()
    Signature(CREATE_AND_LAUNCH_TASK, args=(analysis_id,)).apply_async()


def cancel_node_tasks(node_task_qs: QuerySet[NodeTask]) -> int:
    """ Stops the celery task and the database query behind each running NodeTask; returns how many were cancelled """

    db_pids = []
    cancelled_pks = []
    for node_task in node_task_qs.filter(celery_task__isnull=False):
        logging.info("Cancelling node task %s", node_task)
        app.control.revoke(node_task.celery_task, terminate=True)
        AbortableAsyncResult(node_task.celery_task).abort()
        if node_task.db_pid:
            db_pids.append(node_task.db_pid)
        cancelled_pks.append(node_task.pk)

    if cancelled_pks:
        # Null the handles so a second call is a no-op, and nothing cancels a pid the worker has moved on from
        NodeTask.objects.filter(pk__in=cancelled_pks).update(celery_task=None, db_pid=None)
        # A caller about to drop partitions needs the cancelled queries' locks released first
        signal_backends(db_pids)
        wait_for_backends_to_stop(db_pids, settings.ANALYSIS_NODE_CANCEL_WAIT_SECONDS)
    return len(cancelled_pks)


def update_analysis_tag_node_counts(analysis: Analysis, tag_labels=None):
    """ Adding/removing a tag doesn't bump node versions, so the usual reload doesn't recount.
        Recount the tag node counts in place against the versions the nodes are already on. Building
        each node's queryset costs ~15 queries, so this runs in a task off the back of tagging
        @see analysis.tasks.variant_tag_tasks.
        tag_labels - restrict to these (default: every tag node count the analysis has configured) """
    configured_tag_labels = {label for label, _ in analysis.get_node_count_types() if TagFilter.get_tag_id(label)}
    if tag_labels is not None:
        configured_tag_labels &= set(tag_labels)
    if not configured_tag_labels:
        return

    # The tagged variants are the same for every node, so look them up once for the whole analysis
    tagged_variant_ids_by_label = get_tagged_variant_ids_by_label(analysis, configured_tag_labels)

    counts_by_node_version_id = {}
    with node_query_planner_settings():
        for node in analysis.analysisnode_set.filter(status=NodeStatus.READY).select_subclasses():
            node_version = NodeVersion.objects.filter(node=node, version=node.version).first()
            if node_version is None:
                continue  # Node reloaded from under us - it'll count these itself
            try:
                counts_by_node_version_id[node_version.pk] = get_tag_node_counts_dict(node, tagged_variant_ids_by_label)
            except NonFatalNodeError:
                # Node is ready but an ancestor isn't (eg the analysis is mid-reload) so we can't build its
                # query - it counts these itself when it loads
                continue

    # Merge into the labels the load wrote rather than replacing them - this runs concurrently with
    # loads, and only computes the tag labels. A node that bumped its version while we were counting
    # has had this row deleted, so its UPDATE matches nothing and it counts these itself when it reloads.
    # "modified" is the client's signal that this recount landed @see nodes_status
    sql = """UPDATE analysis_nodeversion
             SET load_data = jsonb_set(load_data, '{counts}',
                                       COALESCE(load_data->'counts', '{}'::jsonb) || %s::jsonb),
                 modified = %s
             WHERE id = %s"""
    now = timezone.now()
    with connection.cursor() as cursor:
        for node_version_id, tag_node_counts in counts_by_node_version_id.items():
            cursor.execute(sql, [json.dumps(tag_node_counts), now, node_version_id])


def get_nodes_reading_sample_q(sample) -> Q:
    """ AnalysisNodes that read a sample: a source SampleNode and the AncestorSampleMixin filter nodes
        (Zygosity/GeneList/AlleleFrequency/MOI) through their `sample` FK, and through the object it
        belongs to the group level SampleNodes and the filter nodes applying to its patient (#1855) """
    q = (
        Q(samplenode__sample=sample)
        | Q(zygositynode__sample=sample)
        | Q(genelistnode__sample=sample)
        | Q(allelefrequencynode__sample=sample)
        | Q(moinode__sample=sample)
    )
    if sample.extraction_id:
        specimen = sample.extraction.specimen
        q |= Q(samplenode__extraction=sample.extraction_id) | Q(samplenode__specimen=specimen)
        # A patient level node reaches samples via the extraction's patient as well as Sample.patient
        q |= Q(samplenode__patient=specimen.patient_id)
    if patient := get_patient_for_source(SampleSourceLevel.SAMPLE, sample):
        q |= Q(samplenode__patient=patient) | (
            Q(zygositynode__patient=patient)
            | Q(genelistnode__patient=patient)
            | Q(allelefrequencynode__patient=patient)
            | Q(moinode__patient=patient)
        )
    return q


def update_node_warnings(nodes_qs: QuerySet[AnalysisNode]):
    """ The node card draws the warnings its load wrote (NodeVersion.load_data). Something that changes
        them without changing the node's results - a VCF it reads was re-sent (#2929) - rewrites them on
        the version the node is on, as update_analysis_tag_node_counts does counts. A node that isn't
        READY writes its own when it loads """
    sql = """UPDATE analysis_nodeversion
             SET load_data = jsonb_set(load_data, '{warnings}', %s::jsonb)
             WHERE node_id = %s AND version = %s"""
    with connection.cursor() as cursor:
        for node in nodes_qs.filter(status=NodeStatus.READY).select_subclasses():
            cursor.execute(sql, [json.dumps(node.get_warnings()), node.pk, node.version])


def get_hidden_error_node_statuses(nodes_by_id, parent_ids_by_child, analysis_errors, node_ids=None) -> dict:
    """ A template run hides a node that fails configuration and every node below it (analysis_templates.py).
        Loading one would only set an error status, so it's set directly and the node stays in error until
        node_reveal_hidden shows it again. Decided on the node's errors rather than visible alone - the
        hidden analysis tags node (TagNode.get_analysis_tags_node) has none, so it keeps loading. A stored
        load failure (NodeErrorSource.INTERNAL_ERROR) is left for a reload to retry.

        node_ids - check these (default all) plus any hidden ancestors they need
        returns {node_id: error status} for the hidden nodes that would only error """
    error_statuses = {}
    checked = set()

    def check(node_id):
        if node_id not in checked:
            checked.add(node_id)
            node = nodes_by_id.get(node_id)
            if node is not None and not node.visible:
                parent_ids = parent_ids_by_child.get(node_id, ())
                node._cached_analysis_errors = analysis_errors
                node._cached_parents = [nodes_by_id[parent_id] for parent_id in parent_ids]
                errors = [(source, error) for source, error in node.get_errors(include_parent_errors=False)
                          if source != NodeErrorSource.INTERNAL_ERROR]
                if any(check(parent_id) for parent_id in parent_ids):
                    errors.append((NodeErrorSource.PARENT, "Parent has errors"))
                if errors:
                    error_statuses[node_id] = AnalysisNode.get_status_from_errors(errors)
        return error_statuses.get(node_id)

    if node_ids is None:
        node_ids = nodes_by_id
    for node_id in node_ids:
        check(node_id)
    return error_statuses


def reload_analysis_nodes(analysis_id, only_errors=False):
    """ only_errors: only reload nodes with error statuses (children of error nodes
        have ERROR_WITH_PARENT status, so the error set is closed under descendants)
        Hidden nodes that would only error are set to that status rather than reloaded
        @see get_hidden_error_node_statuses """
    with disable_auditlog():
        start = time.time()
        analysis = Analysis.objects.get(pk=analysis_id)
        nodes_qs = analysis.analysisnode_set.all()
        nodes_by_id = get_nodes_by_id(nodes_qs.select_subclasses())
        parent_ids_by_child = defaultdict(set)
        for parent, child in AnalysisEdge.objects.filter(parent__analysis=analysis).values_list("parent", "child"):
            parent_ids_by_child[child].add(parent)

        analysis_errors = analysis.get_errors()
        hidden_error_statuses = get_hidden_error_node_statuses(nodes_by_id, parent_ids_by_child, analysis_errors)
        hidden_error_nodes_by_status = defaultdict(list)
        valid_nodes = []
        invalid_nodes = []
        for node_id, node in nodes_by_id.items():
            if error_status := hidden_error_statuses.get(node_id):
                if node.status != error_status:
                    hidden_error_nodes_by_status[error_status].append(node_id)
                continue
            node._cached_analysis_errors = analysis_errors
            node._cached_parents = [nodes_by_id[parent_id] for parent_id in parent_ids_by_child.get(node_id, ())]
            if only_errors and not NodeStatus.is_error(node.status):
                continue
            if node.get_errors():
                invalid_nodes.append(node_id)
            else:
                valid_nodes.append(node_id)
        hidden_error_nodes = [node_id for node_ids in hidden_error_nodes_by_status.values() for node_id in node_ids]
        num_nodes = len(valid_nodes) + len(invalid_nodes) + len(hidden_error_nodes)

        update_kwargs = {
            "status": NodeStatus.DIRTY,
            "count": None,
            "errors": None,
            "cloned_from": None,
            "version": F("version") + 1,
            "appearance_version": F("appearance_version") + 1,
        }
        # The Analysis lock AnalysisNode.save takes, so a node save never bumps from a version this has moved past
        with transaction.atomic():
            Analysis.objects.select_related(None).select_for_update().get(pk=analysis_id)
            if valid_nodes:
                nodes_qs.filter(pk__in=valid_nodes).update(valid=True, **update_kwargs)
            if invalid_nodes:
                nodes_qs.filter(pk__in=invalid_nodes).update(valid=False, **update_kwargs)
            for error_status, node_ids in hidden_error_nodes_by_status.items():
                nodes_qs.filter(pk__in=node_ids).update(valid=False, **(update_kwargs | {"status": error_status}))

            node_versions = []
            reloaded_qs = nodes_qs.filter(pk__in=valid_nodes + invalid_nodes + hidden_error_nodes)
            for node_id, version in reloaded_qs.values_list("pk", "version"):
                node_versions.append(NodeVersion(node_id=node_id, version=version))
            if node_versions:
                NodeVersion.objects.bulk_create(node_versions, ignore_conflicts=True)

            Analysis.objects.filter(pk=analysis_id).update(modified=timezone.now())
        end = time.time()
        logging.info("%d saves took %.2f secs", num_nodes, end-start)
        return update_analysis(analysis_id)


def get_rendering_dict(node):
    node_class = node.get_class_name()
    # Need to add 'node-overlay' so we can find it again
    css_classes = ["node-overlay", node_class] + node.get_css_classes()
    node_args = node.get_rendering_args()

    if node.pk:
        node_id = int(node.pk)
    else:
        node_id = None

    try:
        node_class_label = node.get_node_class_label()
        # This has happened a few times, help debug problem
    except NotImplementedError as e:
        e.add_note(f"Node {node_id=}: {e}")
        raise e

    style = f"left: {node.x}px; top: {node.y}px"
    attributes = {
        "node_id": node_id,
        "node_class": node_class_label,
        "node_classification": node.get_node_classification(),  # Card colour - see analysis_nodes.css
        "version_id": node.version,
        "appearance_version_id": node.appearance_version,
        "id": node.get_css_id(),
        "style": style,
        "input_endpoint": node.max_inputs != 0,
        "output_endpoint": True,  # Can always have output
        "x": node.x,
        "y": node.y
    }
    return {
        "attributes": attributes,
        "node_class": node_class,
        "overlay_css_classes": " ".join(css_classes),
        "name": node.name,
        "icon": asdict(node.get_node_icon()),
        "class_label_short": node.get_node_strip_label(),
        "chips": [asdict(chip) for chip in node.get_node_chips()],
        "description": node.get_node_description(),
        "args": node_args
    }
