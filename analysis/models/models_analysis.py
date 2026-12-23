"""
Analysis (a DAG of nodes over one build and AnnotationVersion, Guardian-permissioned, with a
version that invalidates every node cache) and its template machinery: AnalysisTemplate /
AnalysisTemplateVersion snapshot an analysis, AnalysisVariable exposes node fields as parameters,
AnalysisTemplateRun records a run and its arguments, and Sample/Cohort/GroupAnalysisTemplateRun plus
AutoLaunchAnalysisTemplate drive the auto-analyses on import (@see analysis.auto_launch). AnalysisClassification links the
classifications made from an analysis. Nodes are in nodes/analysis_node.py.
"""
from collections import defaultdict
from datetime import datetime
from functools import cached_property
from typing import Optional, Union

from auditlog.context import disable_auditlog
from auditlog.models import LogEntry
from auditlog.registry import auditlog
from django.apps import apps
from django.conf import settings
from django.contrib.auth.models import Group, User
from django.db import models, transaction
from django.db.models import Count, F, Max, Model, OuterRef, Q, QuerySet, Subquery
from django.db.models.deletion import CASCADE, PROTECT, SET_DEFAULT, SET_NULL, ProtectedError
from django.db.models.signals import pre_delete
from django.dispatch import receiver
from django.urls.base import reverse
from django.utils import timezone
from guardian.shortcuts import assign_perm
from model_utils.models import TimeStampedModel

from analysis.enums import AnalysisTemplateRunTrigger, AnalysisTemplateType, AnalysisType
from annotation.models import AnnotationVersion, InvalidAnnotationVersionError
from classification.models import Classification
from genes.models import CanonicalTranscriptCollection
from library.django_utils.guardian_permissions_mixin import GuardianPermissionsAutoInitialSaveMixin
from library.guardian_utils import DjangoPermission, admin_bot, assign_permission_to_user_and_groups
from library.preview_request import PreviewModelMixin
from patients.enums import SampleSourceLevel
from patients.models import Extraction, Patient, Specimen
from seqauto.models import EnrichmentKit, SequencingRun
from snpdb.enums import BuiltInFilters
from snpdb.models import (
    AbstractNodeCountSettings,
    Cohort,
    CustomColumn,
    CustomColumnsCollection,
    Sample,
    TagConfigCollection,
    UserSettings,
)
from snpdb.models.models_genome import GenomeBuild


class Analysis(GuardianPermissionsAutoInitialSaveMixin, TimeStampedModel, PreviewModelMixin):
    # Changing some analysis settings alters node editors/grids - and we need to increment version to expire node cache
    VERSION_BUMP_FIELDS = ["custom_columns_collection", "default_sort_by_column", "tag_config_collection"]

    genome_build = models.ForeignKey(GenomeBuild, on_delete=CASCADE)
    version = models.IntegerField(default=0)  # By bumping this we can invalidate node caches
    # TODO: Remove 'analysis_type' by creating legacy 'AnalysisTemplateSnapshot'
    analysis_type = models.CharField(max_length=1, choices=AnalysisType.choices, null=True, blank=True)
    # The owner. Whoever opens the analysis, everything inside it - rows, node names, patient details in the
    # editors - is permission-checked as this user, so it is the same for everyone it is shared with
    user = models.ForeignKey(User, on_delete=CASCADE)
    name = models.TextField()
    description = models.TextField(null=True, blank=True)
    grid_sample_label_template = models.TextField(null=True, blank=True)
    custom_columns_collection = models.ForeignKey(CustomColumnsCollection,
                                                  default=CustomColumnsCollection.get_system_default_id,
                                                  on_delete=SET_DEFAULT)
    default_sort_by_column = models.ForeignKey(CustomColumn, null=True, blank=True, on_delete=SET_NULL)
    tag_config_collection = models.ForeignKey(TagConfigCollection, null=True, blank=True, on_delete=SET_NULL)
    canonical_transcript_collection = models.ForeignKey(CanonicalTranscriptCollection, null=True, blank=True, on_delete=SET_NULL)
    show_igv_links = models.BooleanField(default=True)
    analysis_panel_fraction = models.FloatField(default=0.25)
    analysis_horizontal_mode = models.BooleanField(default=False)
    annotation_version = models.ForeignKey(AnnotationVersion, null=True, on_delete=SET_NULL)
    lock_input_sources = models.BooleanField(default=False)
    visible = models.BooleanField(default=True)
    template_type = models.CharField(max_length=1, choices=AnalysisTemplateType.choices, null=True, blank=True)
    node_queryset_filter_contigs = models.BooleanField(default=False)
    node_count_auto_add_tags = models.BooleanField(
        default=True,
        help_text="Tagging a variant adds a node count for that tag. "
                  "Turn this off to choose the tag counts yourself on the Node Counts tab.")

    class Meta:
        verbose_name = 'Analysis'
        verbose_name_plural = 'Analyses'

    @classmethod
    def preview_icon(cls) -> str:
        return "fa-solid fa-diagram-project"

    @classmethod
    def preview_if_url_visible(cls) -> str:
        return 'analysis'

    def __str__(self):
        name = self.name or f"Analysis {self.pk}"
        if self.description:
            name = f"{name} ({self.description})"
        return name

    @cached_property
    def template(self):
        """ Works for both a template and a snapshot """
        try:
            return self.analysistemplate
        except AnalysisTemplate.DoesNotExist:
            try:
                return self.analysistemplateversion.template
            except AnalysisTemplateVersion.DoesNotExist:
                return None

    @property
    def last_lock(self):
        return self.analysislock_set.order_by("pk").last()

    @property
    def is_locked(self):
        is_snapshot = AnalysisTemplateVersion.objects.filter(analysis_snapshot=self).exists()
        return is_snapshot or (self.last_lock and self.last_lock.locked)

    @property
    def has_user_work(self) -> bool:
        """ Someone has worked from its results - tagged, classified or locked it - so they mustn't change
            underneath them (#2929) """
        return self.varianttag_set.exists() or self.analysisclassification_set.exists() or bool(self.is_locked)

    def can_unlock(self, user_or_group: Union[User, Group]):
        """ Use parent to see if we have Guardian permissions to write """
        is_snapshot = AnalysisTemplateVersion.objects.filter(analysis_snapshot=self).exists()
        return (not is_snapshot) and super().can_write(user_or_group)

    def log_entry_qs(self) -> QuerySet[LogEntry]:
        # This is put on there via AnalysisNode.get_additional_data
        return LogEntry.objects.filter(additional_data__analysis_id=self.pk)

    def has_audit_log(self) -> bool:
        return self.log_entry_qs().exists()

    def lock_history(self):
        return self.analysislock_set.order_by("pk")

    def get_permission_object(self):
        """ Snapshots use template analysis for permission """
        if self.template_type == AnalysisTemplateType.SNAPSHOT:
            return self.analysistemplateversion.template.analysis
        return self

    def can_write(self, user_or_group: Union[User, Group]) -> bool:
        """ Disable modification when locked """
        if super().can_write(user_or_group):
            return not self.is_locked
        return False

    def can_take_ownership(self, user: User) -> bool:
        """ Someone who can write to the analysis of a deactivated owner can take it over """
        return not self.user.is_active and self.can_write(user)

    def change_owner(self, user: User):
        """ Everything inside an analysis is permission-checked as its owner, so the caller reloads the nodes
            afterwards (analysis/models/nodes/node_utils.py:reload_analysis_nodes) """
        self.user = user
        self.save()
        for permission in (DjangoPermission.READ, DjangoPermission.WRITE):
            assign_perm(DjangoPermission.perm(self, permission), user, self)

    @classmethod
    def filter_writable_for_user(cls, user, pks=None):
        """ Batch can_write - a locked analysis, and a snapshot (which is locked by definition),
            are read only @see is_locked """
        last_lock_locked = Subquery(AnalysisLock.objects.filter(analysis=OuterRef("pk"))
                                    .order_by("-pk").values("locked")[:1])
        unlocked = cls.objects.annotate(last_lock_locked=last_lock_locked).filter(
            Q(last_lock_locked__isnull=True) | Q(last_lock_locked=False),
            analysistemplateversion__isnull=True)
        return super().filter_writable_for_user(user, pks=pks).filter(pk__in=unlocked.values("pk"))

    def get_absolute_url(self):
        return reverse('analysis', kwargs={"analysis_id": self.pk})

    @cached_property
    def gene_annotation_release(self):
        return self.annotation_version.variant_annotation_version.gene_annotation_release

    @property
    def variant_tag_stale_date(self) -> Optional[datetime]:
        """ Tag events before this are considered stale (None = staleness disabled) """
        if self.tag_config_collection is None:
            return None
        return self.tag_config_collection.variant_tag_stale_date

    @classmethod
    def get_listing_url(cls):
        return reverse('analyses')

    @classmethod
    def filter_for_user(cls, user, queryset=None, **kwargs):
        """ Hide invisible ones from general queries """
        qs = super().filter_for_user(user, queryset=queryset, **kwargs)
        return qs.filter(visible=True)

    def check_valid(self):
        for e in self.get_errors():
            raise ValueError(e)

    def get_errors(self) -> list[str]:
        errors = []
        for field in ['custom_columns_collection', 'annotation_version']:
            field_fk = f"{field}_id"  # Avoid fetching related object
            value = getattr(self, field_fk)
            if value is None:
                errors.append(f"Analysis setting '{field}' is not set")

        if not settings.ANNOTATION_GENE_ANNOTATION_VERSION_ENABLED:
            errors.append("System incorrectly configured - speak to your systems administrator. "
                          "settings.ANNOTATION_GENE_ANNOTATION_VERSION_ENABLED=False, it must be set for analysis")

        try:
            if self.annotation_version:
                self.annotation_version.validate()
        except InvalidAnnotationVersionError as ve:
            errors.append(str(ve))

        if av := self.annotation_version:
            if vav := av.variant_annotation_version:
                if vav.data_archived:
                    errors.append(
                        f"Annotation data archived: VariantAnnotationVersion {vav.pk} was archived on "
                        f"{vav.data_archived_date:%Y-%m-%d}. "
                        "It is possible to restore this, please contact your administrator."
                    )
        return errors

    def get_warnings(self) -> list[str]:
        warnings = []
        if self.annotation_version:
            try:
                latest_av = AnnotationVersion.latest(self.genome_build)
                if self.annotation_version != latest_av:
                    warnings.append(f"Using AnnotationVersion {self.annotation_version} while most recent version "
                                    f"for build is : {latest_av}.")
            except InvalidAnnotationVersionError as e:
                warnings.append(str(e))

            vav = self.annotation_version.variant_annotation_version
            if vav and vav.data_archived:
                warnings.append(
                    f"VariantAnnotationVersion {vav.pk} archived on {vav.data_archived_date:%Y-%m-%d}. "
                    "It is possible to restore this, please contact your administrator."
                )
        return warnings

    @property
    def is_valid(self):
        return not self.get_errors()

    def set_defaults_and_save(self, user: User):
        self.user = user
        self.annotation_version = AnnotationVersion.latest(self.genome_build)

        # Initial config from user settings
        user_settings = UserSettings.get_for_user(user)
        self.custom_columns_collection = user_settings.columns
        self.default_sort_by_column = user_settings.default_sort_by_column
        self.grid_sample_label_template = user_settings.grid_sample_label_template
        self.tag_config_collection = user_settings.tag_config
        self.analysis_horizontal_mode = bool(user_settings.analysis_horizontal_mode)
        self.save()

        default_node_count_config = user_settings.get_node_count_settings_collection()
        if default_node_count_config:
            self.set_node_count_types(default_node_count_config.get_node_count_filters())
            self.save()

    def get_node_count_types(self):
        """ Return ordered array of tuples """

        node_count_labels = []
        try:
            node_count_config = self.analysisnodecountconfiguration
            for nc in node_count_config.analysisnodecountconfigrecord_set.all().order_by("sort_order"):
                node_count_labels.append(nc.node_count_type)
        except AnalysisNodeCountConfiguration.DoesNotExist:
            node_count_labels = BuiltInFilters.DEFAULT_NODE_COUNT_FILTERS

        return AbstractNodeCountSettings.get_types_from_labels(node_count_labels)

    def set_node_count_types(self, node_counts_array):
        """ OK to pass in arrays of blank (as no entries does), will just delete everything """
        node_count_config, _ = AnalysisNodeCountConfiguration.objects.get_or_create(analysis=self)
        record_set = node_count_config.analysisnodecountconfigrecord_set

        AbstractNodeCountSettings.save_count_configs_from_array(record_set, node_counts_array)

    def add_node_count_type(self, node_count_type: str):
        """ Appends a node count, keeping the order of the existing ones """
        existing_types = [nc[0] for nc in self.get_node_count_types()]
        if node_count_type not in existing_types:
            self.set_node_count_types(existing_types + [node_count_type])

    def remove_node_count_type(self, node_count_type: str):
        existing_types = [nc[0] for nc in self.get_node_count_types()]
        if node_count_type in existing_types:
            self.set_node_count_types([nc for nc in existing_types if nc != node_count_type])

    def rotate_node_positions(self):
        """ Node positions are laid out for an orientation (vertical DAGs are tall and narrow) so
            switching analysis_horizontal_mode turns them a quarter turn to line up with the new flow
            direction - anti-clockwise going horizontal, so what flowed down now flows right, and
            clockwise coming back. A turn (rather than a diagonal flip) keeps the layout's handedness,
            so a Venn's left parent stays on the side its ring and input endpoint are on.

            Self-inverse - switching back restores the original layout. Doesn't affect queries, so no
            version bump """
        nodes = list(self.analysisnode_set.all())
        if not nodes:
            return

        old_top_left = (min(n.x for n in nodes), min(n.y for n in nodes))
        anti_clockwise = self.analysis_horizontal_mode
        for node in nodes:
            if anti_clockwise:
                node.x, node.y = node.y, -node.x
            else:
                node.x, node.y = -node.y, node.x

        # Turning about the origin swings the layout off the canvas - put it back where it was
        x_offset = old_top_left[0] - min(n.x for n in nodes)
        y_offset = old_top_left[1] - min(n.y for n in nodes)
        for node in nodes:
            node.x += x_offset
            node.y += y_offset

        self.analysisnode_set.bulk_update(nodes, ["x", "y"])

    def get_samples(self) -> list[Sample]:
        samples = set()
        for node in self.analysisnode_set.filter(analysisnode_parent__isnull=True).select_subclasses():
            samples.update(node.get_samples_from_node_only_not_ancestors())
        return sorted(samples)

    def clone(self, user: User = None):
        """ user - if provided, assign new ownership """
        from analysis.models import AnalysisEdge, AnalysisNode
        from analysis.models.nodes.node_utils import get_toposorted_nodes

        # No point documenting all this copying
        with disable_auditlog():
            now = timezone.now()
            analysis_id = self.pk
            analysis_copy = self
            analysis_copy.pk = None  # to save as new
            analysis_copy.name = f"Copy of {self.name}"
            analysis_copy.created = now
            analysis_copy.modified = now
            if user:
                analysis_copy.user = user
            analysis_copy.template_type = None
            analysis_copy.save()

            nodes_qs = AnalysisNode.objects.filter(analysis_id=analysis_id).select_subclasses()
            topo_sorted = get_toposorted_nodes(nodes_qs)

            # Still need to copy the edges. Probably need to build up a table of old vs new
            old_version_and_new_mapping: dict[tuple] = {}
            old_new_map = {}

            nodes = []
            for group in topo_sorted:
                for node in group:
                    old_id = node.pk
                    old_version = node.version
                    node.analysis = analysis_copy
                    try:
                        copy = node.save_clone()
                    except NotImplementedError as nie:
                        raise NotImplementedError(f"Could not clone node {old_id}") from nie
                    copy.adjust_cloned_parents(old_new_map)
                    copy.save()

                    nodes.append(copy)

                    old_version_and_new_mapping[old_id] = (old_version, copy.pk)
                    old_new_map[old_id] = copy

            for edge in AnalysisEdge.objects.filter(parent__analysis_id=analysis_id):
                edge.parent_id = old_version_and_new_mapping[edge.parent_id][1]
                edge.child_id = old_version_and_new_mapping[edge.child_id][1]
                edge.pk = None
                edge.save()

            # Edges are copied after the nodes, so validate them now they're joined up
            for node in nodes:
                node.valid = node.is_valid
                node.save()

            for av in AnalysisVariable.objects.filter(node__analysis_id=analysis_id):
                new_node = old_new_map[av.node.pk]
                av.pk = None
                av.node = new_node
                av.save()

            if source_config := AnalysisNodeCountConfiguration.objects.filter(analysis_id=analysis_id).first():
                # An empty record set is a real setting (every count switched off), so copy the
                # configuration itself - falling back to the defaults would be a different analysis
                config_copy = AnalysisNodeCountConfiguration.objects.create(analysis=analysis_copy)
                for record in source_config.analysisnodecountconfigrecord_set.all().order_by("sort_order"):
                    record.pk = None
                    record.node_count_config = config_copy
                    record.save()

        return analysis_copy

    def get_toolbar_warnings(self, user: User) -> list[str]:
        """ Warnings for top toolbar """
        warnings = []
        if self.lock_input_sources:
            warnings.append("INPUT LOCKED - cannot create new input source nodes.")
        if not self.can_write(user) and not self.is_locked:  # Locked has own icon, no need for warning
            warnings.append("This analysis is READ-ONLY - you do not have write permission to modify anything")
        if not self.user.is_active:
            warning = (f"The analysis owner ({self.user}) is deactivated - permissions are checked as the owner, "
                       "so changing inputs may fail.")
            if self.can_take_ownership(user):
                warning += " Take ownership from Analysis Settings."
            warnings.append(warning)
        return warnings


@receiver(pre_delete, sender=Analysis)
def pre_delete_analysis(sender, instance, **kwargs):  # pylint: disable=unused-argument
    """ Delete analysis template if not used for a run, otherwise soft delete it.
        Running node loads are stopped by analysis/signals/signal_handlers.py:analysis_pre_delete """
    try:
        analysis_template = instance.analysistemplate
        analysis_template.delete_or_soft_delete()
    except AnalysisTemplate.DoesNotExist:
        pass


class AnalysisLock(models.Model):
    """ Users can lock/unlock however much they like - the last one set is the current status """
    analysis = models.ForeignKey(Analysis, on_delete=CASCADE)
    locked = models.BooleanField()
    user = models.ForeignKey(User, on_delete=CASCADE)
    date = models.DateTimeField()


class AnalysisNodeCountConfiguration(models.Model):
    analysis = models.OneToOneField(Analysis, on_delete=CASCADE)


class AnalysisNodeCountConfigRecord(AbstractNodeCountSettings):
    node_count_config = models.ForeignKey(AnalysisNodeCountConfiguration, on_delete=CASCADE)


class AnalysisVariable(models.Model):
    """ Node fields are extracted to an AnalysisVariable so they can be set """
    node = models.ForeignKey("AnalysisNode", on_delete=CASCADE)
    field = models.TextField()
    class_name = models.TextField()

    class Meta:
        unique_together = ('node', 'field')
        ordering = ['node__analysis', 'node', 'field']

    @staticmethod
    def get_node_field_class_name(node, field):
        field_value = getattr(node, field)
        if isinstance(field_value, Model):
            # Easy way - just ask for Python type
            class_name = field_value._meta.label
        else:
            # Hard way, try and determine from model meta
            PYTHON_CLASS = {"IntegerField": "int",
                            "TextField": "str"}
            f = node._meta.get_field(field)
            internal_type = f.get_internal_type()
            if internal_type == "ForeignKey":
                class_name = f.related_model._meta.label
            else:
                class_name = PYTHON_CLASS.get(internal_type)
                if class_name is None:
                    raise ValueError(f"Don't know how to handle {node}.{field} (internal type: {internal_type})")
        return class_name

    def __str__(self):
        return f"{self.node_id}/{self.field}"


# What a template can be launched from - the source node fields the launch pages hand it. VCF backed
# sources first, then the Patient -> Specimen -> Extraction levels that resolve to a set of samples
ANALYSIS_TEMPLATE_VCF_SOURCE_FIELDS = ("pedigree", "trio", "quad", "duo", "cohort", "sample")
ANALYSIS_TEMPLATE_SAMPLE_GROUP_FIELDS = ("extraction", "specimen", "patient")
ANALYSIS_TEMPLATE_SOURCE_FIELDS = ANALYSIS_TEMPLATE_VCF_SOURCE_FIELDS + ANALYSIS_TEMPLATE_SAMPLE_GROUP_FIELDS


class AnalysisTemplate(GuardianPermissionsAutoInitialSaveMixin, TimeStampedModel):
    """ A snapshot of an analysis - locked-down to be used as a template """
    name = models.TextField(unique=True)
    description = models.TextField(blank=True)
    user = models.ForeignKey(User, null=True, on_delete=CASCADE)
    analysis = models.OneToOneField(Analysis, null=True, on_delete=SET_NULL)  # deleted or soft deleted in pre_delete
    deleted = models.BooleanField(default=False)

    @staticmethod
    def get_template_from_setting(setting_name: str) -> 'AnalysisTemplate':
        if template_name := getattr(settings, setting_name, None):
            try:
                return AnalysisTemplate.objects.get(name=template_name)
            except AnalysisTemplate.DoesNotExist as exc:
                raise ValueError(f"Analysis Template '{template_name}' does not exist!") from exc
        else:
            raise ValueError(f"settings.{setting_name} not set. Talk to your administrator")

    @classmethod
    def get_permission_class(cls):
        # Delegate to Analysis for permissions
        return Analysis

    def get_permission_object(self):
        # Delegate to Analysis for permissions
        return self.analysis

    @classmethod
    def _filter_from_permission_object_qs(cls, queryset):
        return cls.objects.filter(analysis__in=queryset)

    def delete_or_soft_delete(self):
        try:
            self.delete()  # Will succeed if no analysis runs have been created
        except ProtectedError:
            self.deleted = True
            self.save()

    @property
    def active(self):
        return self.analysistemplateversion_set.filter(active=True).first()

    def latest_version(self):
        last = self.analysistemplateversion_set.order_by("-pk").first()
        if last:
            return last.version
        return 0

    @property
    def latest_version_obj(self):
        return self.analysistemplateversion_set.order_by("-pk").first()

    @property
    def draft(self) -> Optional['AnalysisTemplateVersion']:
        """ The latest version, when it hasn't been made active - only writers can run it """
        latest = self.latest_version_obj
        if latest and not latest.active:
            return latest
        return None

    @classmethod
    def filter_for_user(cls, user, queryset=None, **kwargs):
        """ Hides deleted objects """
        qs = super().filter_for_user(user, queryset=queryset, **kwargs)
        return qs.filter(deleted=False)

    @classmethod
    def filter_writable_for_user(cls, user, pks=None):
        """ Hides deleted objects """
        return super().filter_writable_for_user(user, pks=pks).filter(deleted=False)

    def default_name_template(self):
        """ The initial analysis_name_template in form for save version """
        analysis_name_template = "%(template)s for %(input)s"  # default
        if latest := self.latest_version_obj:
            # Use last value if available
            analysis_name_template = latest.analysis_name_template
        return analysis_name_template

    @staticmethod
    def _get_unique_name(name):
        """ AnalysisTemplate.name is unique, so we need to search to find them """
        names_qs = AnalysisTemplate.objects.filter(name__contains=name)
        potential_name_collisions = set(names_qs.values_list("name", flat=True))
        unique_name = name
        i = 2
        while True:
            if unique_name not in potential_name_collisions:
                break
            unique_name = f"{name} {i}"
            i += 1
        return unique_name

    def new_version(self, analysis_name_template: Optional[str] = None) -> 'AnalysisTemplateVersion':
        # Make sure it has variables
        analysis_variables = AnalysisVariable.objects.filter(node__analysis=self.analysis)
        error = None
        if not analysis_variables.exists():
            error = "You have not configured any analysis variables."
        else:
            if not analysis_variables.filter(field__in=ANALYSIS_TEMPLATE_SOURCE_FIELDS).exists():
                error = f"You need at at least one analysis variable of: " \
                        f"{', '.join(ANALYSIS_TEMPLATE_SOURCE_FIELDS)}"

        if error:
            raise ValueError(error)

        analysis_snapshot = self.analysis.clone()
        analysis_snapshot.visible = False
        analysis_snapshot.template_type = AnalysisTemplateType.SNAPSHOT
        analysis_snapshot.save()

        sample_gene_list = analysis_snapshot.analysisnode_set.filter(analysisvariable__field='sample_gene_list',
                                                                     analysisvariable__class_name='genes.SampleGeneList')
        requires_sample_gene_list = sample_gene_list.exists()

        data = self.analysistemplateversion_set.all().aggregate(max_version=Max("version"))
        current_max_version = data.get("max_version") or 0
        version = current_max_version + 1
        return AnalysisTemplateVersion.objects.create(template=self,
                                                      version=version,
                                                      analysis_name_template=analysis_name_template,
                                                      analysis_snapshot=analysis_snapshot,
                                                      active=False,
                                                      requires_sample_gene_list=requires_sample_gene_list)

    def clone(self, user: User = None):
        analysis_copy = self.analysis.clone(user)
        analysis_copy.template_type = AnalysisTemplateType.TEMPLATE
        analysis_copy.save()

        assign_permission_to_user_and_groups(user, analysis_copy)

        now = timezone.now()
        template_copy = self
        template_copy.pk = None  # to save as new
        template_copy.name = AnalysisTemplate._get_unique_name(f"Copy of {self.name}")
        template_copy.user = user
        template_copy.analysis = analysis_copy
        template_copy.created = now
        template_copy.modified = now
        template_copy.save()
        return template_copy

    def __str__(self):
        s = self.name
        if self.deleted:
            s += " (deleted)"
        return s


class AutoLaunchAnalysisTemplate(TimeStampedModel):
    """ Launches a template when a VCF imports. Every criterion is matched against each of its samples, a
        blank regex matching anything; launch_level says what the run is for - the sample, or the extraction /
        specimen / patient it belongs to (@see analysis.auto_launch) """
    template = models.ForeignKey(AnalysisTemplate, on_delete=CASCADE)
    enrichment_kit = models.ForeignKey(EnrichmentKit, null=True, blank=True, on_delete=CASCADE)
    sample_regex = models.TextField(null=True, blank=True)
    # The caller seqauto registered the VCF under (VCFFromSequencingRun), for uploads through the API
    variant_caller_regex = models.TextField(null=True, blank=True)
    # The VCF's ##source header, for uploads that have no sequencing records
    vcf_source_regex = models.TextField(null=True, blank=True)
    launch_level = models.CharField(max_length=1, choices=SampleSourceLevel.choices,
                                    default=SampleSourceLevel.SAMPLE)

    class Meta:
        unique_together = ('template', 'enrichment_kit', 'sample_regex', 'variant_caller_regex',
                           'vcf_source_regex', 'launch_level')


class AnalysisTemplateVersion(TimeStampedModel):
    template = models.ForeignKey(AnalysisTemplate, on_delete=CASCADE)
    version = models.IntegerField()
    analysis_name_template = models.TextField(null=True)  # Python string template
    analysis_snapshot = models.OneToOneField(Analysis, null=True, on_delete=PROTECT)
    active = models.BooleanField(default=False)
    appears_in_autocomplete = models.BooleanField(default=True)
    appears_in_links = models.BooleanField(default=False)
    requires_sample_somatic = models.BooleanField(default=False)
    requires_sample_gene_list = models.BooleanField(default=False)

    class Meta:
        unique_together = ('template', 'version')

    @transaction.atomic
    def activate(self):
        """ Make this the one version everyone who can view the template runs """
        self.template.analysistemplateversion_set.update(active=False)
        self.active = True
        self.save()

    @property
    def is_draft(self) -> bool:
        """ The latest saved version, before it's been made active - only writers can run it """
        if self.active:
            return False
        latest = self.template.latest_version_obj
        return latest is not None and latest.pk == self.pk

    @property
    def status_label(self) -> str:
        if self.active:
            return "Active"
        if self.is_draft:
            return "Draft"
        return ""

    @classmethod
    def filter_for_user(cls, user: User, requires_sample_somatic=None, requires_sample_gene_list=None,
                        class_name=None, **kwargs) -> QuerySet['AnalysisTemplateVersion']:
        """ The versions a user can launch - the active one of any template they can see, plus the
            draft of any template they can write.
            requires_sample_somatic/requires_sample_gene_list - leave None for all """
        qs = cls.objects.filter(**kwargs)

        if requires_sample_somatic is not None:
            qs = qs.filter(requires_sample_somatic=requires_sample_somatic)

        if requires_sample_gene_list is not None:
            qs = qs.filter(requires_sample_gene_list=requires_sample_gene_list)

        if class_name:
            # Must not have any other types not supported
            supported_types = {class_name}
            EXTRA_PROVIDED_TYPES = {
                'snpdb.Sample': {'genes.SampleGeneList'},
                'snpdb.Trio': {'snpdb.Sample'},
                'snpdb.Quad': {'snpdb.Sample'},
                'snpdb.Duo': {'snpdb.Sample'},
            }

            if extra_types := EXTRA_PROVIDED_TYPES.get(class_name):
                supported_types.update(extra_types)
            q_provided_types = Q(analysis_snapshot__analysisnode__analysisvariable__class_name__in=supported_types)
            count_kwargs = {"filter": ~q_provided_types}

            count_unsupported = Count("analysis_snapshot__analysisnode__analysisvariable__class_name", **count_kwargs)
            qs = qs.annotate(unsupported_args=count_unsupported).filter(unsupported_args=0)
            # Required to take main type as variable
            qs = qs.filter(analysis_snapshot__analysisnode__analysisvariable__class_name=class_name)

        # Subquery rather than Max() - an aggregate here would multiply out against unsupported_args
        latest_version = Subquery(cls.objects.filter(template=OuterRef("template"))
                                  .order_by("-version").values("version")[:1])
        qs = qs.annotate(latest_version=latest_version)
        q_active = Q(active=True, template__in=AnalysisTemplate.filter_for_user(user))
        q_draft = Q(active=False, version=F("latest_version"),
                    template__in=AnalysisTemplate.filter_writable_for_user(user))
        return qs.filter(q_active | q_draft)

    def __str__(self):
        s = f"{self.template} v.{self.version}"
        if self.is_draft:
            s += " (draft)"
        return s


class AnalysisTemplateRun(TimeStampedModel):
    template_version = models.ForeignKey(AnalysisTemplateVersion, null=True, on_delete=PROTECT)
    analysis = models.OneToOneField(Analysis, on_delete=CASCADE)  # Created new analysis
    # null: an auto-launched run from before this was recorded, which can't be told apart from a user's
    trigger = models.CharField(max_length=1, choices=AnalysisTemplateRunTrigger.choices, null=True)

    @staticmethod
    def create(analysis_template: AnalysisTemplate, genome_build: GenomeBuild,
               trigger: AnalysisTemplateRunTrigger, user: User = None,
               template_version: 'AnalysisTemplateVersion' = None,
               annotation_version: AnnotationVersion = None):
        """ annotation_version: the build's latest unless the caller has already settled on one """
        if user is None:
            user = admin_bot()

        if template_version is None:
            template_version = analysis_template.active
            if template_version is None:
                raise ValueError(f"{analysis_template} has no active version")

        if annotation_version is None:
            annotation_version = AnnotationVersion.latest(genome_build, validate=True)

        analysis = template_version.analysis_snapshot.clone()
        analysis.user = user
        analysis.genome_build = genome_build
        analysis.annotation_version = annotation_version
        analysis.template_type = None
        analysis.visible = True
        analysis.name = f"TemplateRun from {analysis_template.name}"  # Will be set in populate arguments
        analysis.save()

        assign_permission_to_user_and_groups(user, analysis)
        return AnalysisTemplateRun.objects.create(template_version=template_version, analysis=analysis,
                                                  trigger=trigger)

    def populate_arguments(self, data: dict):
        with disable_auditlog():
            for av in AnalysisVariable.objects.filter(node__analysis=self.analysis):
                if obj := data.get(av.field):
                    # If variable is a model instance - need to load object
                    variable_class = apps.get_model(av.class_name)
                    if isinstance(variable_class, type(Model)):
                        if isinstance(obj, (str, int)):
                            obj = variable_class.objects.get(pk=obj)
                            # Guardian security check (if available)
                            if check_can_view := getattr(obj, "check_can_view", None):
                                check_can_view(self.analysis.user)

                    object_class_name = obj._meta.label
                    object_pk = None
                    error = None
                    if object_class_name == av.class_name:
                        if isinstance(obj, Model):
                            object_pk = obj.pk
                    else:
                        error = f"{av} type was: {object_class_name} expected: {av.class_name}"

                    AnalysisTemplateRunArgument.objects.create(template_run=self,
                                                               variable=av,
                                                               object_pk=object_pk,
                                                               value=str(obj),
                                                               error=error)

    def _get_unset_or_errored_variables(self):
        av_qs = AnalysisVariable.objects.filter(node__analysis=self.analysis)
        return av_qs.exclude(analysistemplaterunargument__error__isnull=True)

    @property
    def is_populated(self) -> bool:
        return not self._get_unset_or_errored_variables().exists()

    def check_populated(self):
        """ Throws exception if all AnalysisVariables not populated w/o error """
        problems = []
        for variable_error in self._get_unset_or_errored_variables():
            problems.append(f"{variable_error.field}: {variable_error.analysistemplaterunargument.error}")

        if problems:
            raise ValueError(f"Problem with Analysis Variables: {', '.join(problems)}")

    def populate_analysis_name(self):
        """ Populate analysis_name_template with params based on AnalysisVariable fields, and the magic values:
                * template - TemplateVersion string representation
                * input - 1st we find of ANALYSIS_TEMPLATE_SOURCE_FIELDS """

        params = {"template": str(self.template_version)}
        for arg in self.analysistemplaterunargument_set.all():
            params[arg.variable.field] = arg.value

        # Do the family sources before sample so they're used first (they set proband as sample)
        for field in ANALYSIS_TEMPLATE_SOURCE_FIELDS:
            if field in params:
                params["input"] = params[field]
                break

        try:
            self.analysis.name = self.template_version.analysis_name_template % params
            self.analysis.save()
        except (TypeError, ValueError, KeyError):
            pass

    def get_node_field_values(self):
        self.check_populated()

        node_field_values = defaultdict(dict)

        for arg in self.analysistemplaterunargument_set.all():
            # Get the value
            if arg.object_pk:
                klass = apps.get_model(arg.variable.class_name)
                value = klass.objects.get(pk=arg.object_pk)
                if validate_func := getattr(value, "check_can_view", None):
                    validate_func(self.analysis.user)
            else:
                value = arg.value

            node_field_values[arg.variable.node_id][arg.variable.field] = value
        return node_field_values


class AnalysisTemplateRunArgument(models.Model):
    """ Arguments used to create a template copy """
    template_run = models.ForeignKey(AnalysisTemplateRun, on_delete=CASCADE)
    variable = models.OneToOneField(AnalysisVariable, on_delete=CASCADE)
    object_pk = models.TextField(null=True, blank=True)  # for variable.class_name object
    value = models.TextField()
    error = models.TextField(null=True)


class CohortAnalysisTemplateRun(models.Model):
    """ Analysis (settings.ANALYSIS_TEMPLATES_AUTO_COHORT_EXPORT) automatically run against a cohort - one per
        template version and annotation version (@see analysis.analysis_templates.get_cohort_analysis) """
    cohort = models.ForeignKey(Cohort, on_delete=CASCADE)
    analysis_template_run = models.ForeignKey(AnalysisTemplateRun, on_delete=CASCADE)

    class Meta:
        unique_together = ('cohort', 'analysis_template_run')


class SampleAnalysisTemplateRun(models.Model):
    """ Analysis (settings.ANALYSIS_TEMPLATES_AUTO_SAMPLE) automatically run against a sample - one per
        template version and annotation version (@see analysis.analysis_templates.get_sample_analysis) """
    sample = models.ForeignKey(Sample, on_delete=CASCADE)
    analysis_template_run = models.ForeignKey(AnalysisTemplateRun, on_delete=CASCADE)

    class Meta:
        unique_together = ('sample', 'analysis_template_run')


class GroupAnalysisTemplateRun(models.Model):
    """ An auto-launched run against the extraction, specimen or patient a sample belongs to - one per template,
        group and sequencing run (null for VCFs with no sequencing records), and another each time a re-sent VCF
        arrives after someone worked in the latest. The latest is the one later imports reload
        @see analysis.auto_launch """
    analysis_template_run = models.OneToOneField(AnalysisTemplateRun, on_delete=CASCADE)
    template = models.ForeignKey(AnalysisTemplate, on_delete=CASCADE)
    source_level = models.CharField(max_length=1, choices=SampleSourceLevel.choices)
    extraction = models.ForeignKey(Extraction, null=True, on_delete=CASCADE)
    specimen = models.ForeignKey(Specimen, null=True, on_delete=CASCADE)
    patient = models.ForeignKey(Patient, null=True, on_delete=CASCADE)
    sequencing_run = models.ForeignKey(SequencingRun, null=True, on_delete=CASCADE)


class AnalysisClassification(models.Model):
    analysis = models.ForeignKey(Analysis, on_delete=CASCADE)
    classification = models.ForeignKey(Classification, on_delete=CASCADE)


auditlog.register(Analysis)
