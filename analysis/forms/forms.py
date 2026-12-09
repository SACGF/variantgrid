import itertools
import operator
import re
from collections import defaultdict
from functools import cached_property
from typing import Optional

from crispy_forms.bootstrap import FieldWithButtons, StrictButton
from crispy_forms.layout import Field, Layout
from dal import forward
from django import forms
from django.core.exceptions import ValidationError
from django.db import models, transaction
from django.db.models import Count
from django.forms import inlineformset_factory
from django.forms.widgets import TextInput

from analysis.enums import (
    AnalysisTemplateType,
    AnalysisType,
    CandidateStatus,
    DuoSample,
    NodeStatus,
    QuadSample,
    SNPMatrix,
    TrioSample,
)
from analysis.models import (
    Analysis,
    AnalysisNode,
    AnalysisTemplate,
    AnalysisTemplateVersion,
    AutoLaunchAnalysisTemplate,
    FilterNodeItem,
    NodeGraphType,
)
from analysis.models.models_analysis import AnalysisVariable
from analysis.models.nodes.node_types import (
    get_node_class_choices,
    get_nodes_by_classification,
)
from analysis.models.nodes.sources.sample_node import SampleNode
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.models.models_version import VariantAnnotationVersion
from genes.models.models_gene import GeneSymbol
from genes.models.models_gene_coverage import CanonicalTranscriptCollection
from library.django_utils import get_models_dict_by_column
from library.django_utils.autocomplete_utils import ModelSelect2, Select2Multiple
from library.forms import NumberInput, ROFormMixin
from library.guardian_utils import assign_permission_to_user_and_groups
from patients.enums import SampleSourceLevel, Sex
from seqauto.models import EnrichmentKit
from seqauto.models.models_software import VariantCaller
from snpdb.forms import UserSettingsGenomeBuildMixin
from snpdb.models import (
    CustomColumnsCollection,
    TagConfigCollection,
    UserSettings,
    VariantGridColumn,
)
from uicore.utils.form_helpers import form_helper_horizontal
from uicore.widgets.date_widget import NativeDateInput


class AnalysisChoiceForm(forms.Form):
    analysis = forms.ModelChoiceField(queryset=Analysis.objects.all(),
                                      widget=ModelSelect2(url='analysis_autocomplete',
                                                          attrs={'data-placeholder': 'Analysis...'}))


class AnalysisTemplateTypeChoiceForm(forms.Form):
    analysis = forms.ModelChoiceField(queryset=Analysis.objects.all(),
                                      widget=ModelSelect2(url='analysis_autocomplete',
                                                          attrs={'data-placeholder': 'Analysis...'},
                                                          forward=(forward.Const(AnalysisTemplateType.TEMPLATE,
                                                                                 'template_type'),)))


def get_analysis_template_form_for_variables_only_of_class(class_name, autocomplete_field=True,
                                                           requires_sample_somatic=None, requires_sample_gene_list=None):
    """ Returns a AnalysisTemplateForm - with either autocomplete forwards set or hidden input """
    if autocomplete_field:
        widget = ModelSelect2(url='analysis_template_autocomplete',
                              attrs={'data-placeholder': 'Analysis Template...'},
                              forward=(forward.Const(class_name, 'class_name'),
                                       forward.Const(requires_sample_somatic, 'requires_sample_somatic'),
                                       forward.Const(requires_sample_gene_list, 'requires_sample_gene_list'),))

    else:
        widget = forms.HiddenInput()

    class _AnalysisTemplateForm(forms.Form):
        analysis_template_version = forms.ModelChoiceField(queryset=AnalysisTemplateVersion.objects.all(),
                                                           widget=widget)

    return _AnalysisTemplateForm


class AnalysisNodeClassesForm(forms.Form):
    node_types = forms.ChoiceField()

    def __init__(self, source_nodes=True, filter_nodes=True):
        super().__init__()
        choices = self._get_node_types_choices(source_nodes=source_nodes, filter_nodes=filter_nodes)
        self.fields['node_types'].choices = choices
        all_keys = [key for _, group in choices for key, _ in group]
        preferred = f"SampleNode:{SampleSourceLevel.SAMPLE}"
        self.fields['node_types'].initial = preferred if preferred in all_keys else all_keys[0]

    @staticmethod
    def _get_node_types_choices(source_nodes=True, filter_nodes=True):
        choices = []

        node_classifications = []
        if source_nodes:
            node_classifications.append("source")
        if filter_nodes:
            node_classifications.append("filter")

        nodes_by_classification = get_nodes_by_classification()
        for classification in node_classifications:
            nodes = nodes_by_classification[classification]
            node_classes = [(data["class_name"], data["class_label"]) for data in nodes]
            nc = sorted(node_classes, key=operator.itemgetter(1))
            choices.append((classification.title(), tuple(nc)))

        return choices


class CreateAnalysisForm(UserSettingsGenomeBuildMixin, forms.ModelForm):
    class Meta:
        fields = ('name', 'genome_build')
        model = Analysis
        widgets = {'name': TextInput()}

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.helper = form_helper_horizontal()

    def save(self, commit=True):
        instance = super().save(commit=False)
        instance.set_defaults_and_save(self.user)

        if commit:
            assign_permission_to_user_and_groups(self.user, instance)

        return instance


class AnalysisTemplateForm(forms.ModelForm):
    class Meta:
        fields = ('name', 'description')
        model = AnalysisTemplate
        widgets = {'name': TextInput(),
                   'description': TextInput()}


class AutoLaunchAnalysisTemplateForm(forms.ModelForm):
    REGEX_FIELDS = ("sample_regex", "variant_caller_regex", "vcf_source_regex")

    class Meta:
        model = AutoLaunchAnalysisTemplate
        fields = ("enrichment_kit", "sample_regex", "variant_caller_regex", "vcf_source_regex", "launch_level")
        widgets = {
            "enrichment_kit": ModelSelect2(url='enrichment_kit_autocomplete',
                                           attrs={'data-placeholder': 'Enrichment Kit...'}),
            "sample_regex": forms.TextInput(attrs={"size": 20, "class": "form-control form-control-sm"}),
            "variant_caller_regex": forms.TextInput(attrs={"size": 20, "class": "form-control form-control-sm"}),
            "vcf_source_regex": forms.TextInput(attrs={"size": 20, "class": "form-control form-control-sm"}),
            "launch_level": forms.Select(attrs={"class": "form-control form-control-sm"}),
        }

    def clean(self):
        cleaned_data = super().clean()
        for field in self.REGEX_FIELDS:
            if value := cleaned_data.get(field):
                try:
                    re.compile(value)
                except re.error as e:
                    self.add_error(field, f"RegEx error: {e}")

        # The run hands the template the sample, or the group at the launch level, through its variable
        if (launch_level := cleaned_data.get("launch_level")) and self.instance.template_id:
            variable_field = SampleNode.SOURCE_LEVEL_FIELDS[launch_level]
            template_analysis = self.instance.template.analysis
            if not AnalysisVariable.objects.filter(node__analysis=template_analysis, field=variable_field).exists():
                self.add_error("launch_level", f"The template has no '{variable_field}' variable to launch with")
        return cleaned_data

    @cached_property
    def variant_caller_matches(self) -> Optional[list[str]]:
        """ The variant caller names registered so far that the regex matches, so a typo shows as matching
            nothing. None when the regex is blank (matches anything) or doesn't compile """
        if not (regex := self["variant_caller_regex"].value()):
            return None
        try:
            pattern = re.compile(regex)
        except re.error:
            return None
        names = VariantCaller.objects.order_by("name").values_list("name", flat=True).distinct()
        return [name for name in names if pattern.match(name)]


AutoLaunchFormSet = inlineformset_factory(
    AnalysisTemplate,
    AutoLaunchAnalysisTemplate,
    form=AutoLaunchAnalysisTemplateForm,
    extra=1,
    can_delete=True
)


class CreateAnalysisTemplateForm(forms.ModelForm):
    class Meta:
        fields = ('name', )
        model = AnalysisTemplate
        widgets = {'name': TextInput()}

    def __init__(self, *args, **kwargs):
        self.user = kwargs.pop("user")
        self.analysis = kwargs.pop("analysis", None)
        super().__init__(*args, **kwargs)

        self.fields['name'].label = "Unique Name"
        helper = form_helper_horizontal()
        helper.layout = Layout(
            FieldWithButtons(Field('name', placeholder=""),
                             StrictButton(name="action", type="submit", css_class="btn-primary", content="<i class='fas fa-plus-circle'></i> Create New Template"))
        )
        self.helper = helper

    def save(self, commit=True):
        instance = super().save(commit=False)
        instance.user = self.user

        if self.analysis:
            analysis = self.analysis.clone()
        else:
            # Create empty analysis for template
            user_settings = UserSettings.get_for_user(self.user)
            genome_build = user_settings.default_genome_build  # Doesn't matter for templates
            analysis = Analysis(genome_build=genome_build, name=f"analysis for template {instance.name}")

        analysis.template_type = AnalysisTemplateType.TEMPLATE
        analysis.set_defaults_and_save(self.user)
        assign_permission_to_user_and_groups(self.user, analysis)
        instance.analysis = analysis
        if commit:
            instance.save()
        return instance


class AnalysisTemplateVersionForm(forms.ModelForm):
    class Meta:
        model = AnalysisTemplateVersion
        fields = ("analysis_name_template",
                  "appears_in_autocomplete",
                  "appears_in_links",
                  "requires_sample_somatic",
                  "requires_sample_gene_list")
        widgets = {'analysis_name_template': TextInput()}

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        for boolean_field in ["appears_in_autocomplete", "appears_in_links",
                              "requires_sample_somatic", "requires_sample_gene_list"]:
            self.fields[boolean_field].required = False


class AnalysisForm(forms.ModelForm, ROFormMixin):
    SUPER_USER_ONLY_FIELDS = ['lock_input_sources']

    class Meta:
        fields = ("user", 'genome_build',
                  "name", "description", "analysis_type",
                  "custom_columns_collection", "default_sort_by_column", "canonical_transcript_collection",
                  "grid_sample_label_template", "tag_config_collection",
                  "show_igv_links", "analysis_horizontal_mode", "annotation_version", "lock_input_sources",
                  "node_queryset_filter_contigs")
        read_only = ('genome_build', )
        read_only_display = ('user', )
        model = Analysis
        widgets = {'name': TextInput(),
                   'grid_sample_label_template': TextInput(),
                   'default_sort_by_column': ModelSelect2(url='custom_column_autocomplete',
                                                          forward=['custom_columns_collection'],
                                                          attrs={'data-placeholder': 'Column...'})}

    def __init__(self, *args, **kwargs):
        user = kwargs.pop("user")
        super().__init__(*args, **kwargs)

        if self.instance.template_type != AnalysisTemplateType.TEMPLATE and not user.is_superuser:
            for f in AnalysisForm.SUPER_USER_ONLY_FIELDS:
                if f in self.fields:
                    del self.fields[f]

        annotation_version_qs = AnnotationVersion.objects.filter(
            genome_build=self.instance.genome_build,
            variant_annotation_version__status=VariantAnnotationVersion.Status.ACTIVE,
        )
        if annotation_version_id := self.instance.annotation_version_id:
            # Keep an old (non-active) version selectable, otherwise saving any other setting clears it
            annotation_version_qs |= AnnotationVersion.objects.filter(pk=annotation_version_id)
        self.fields['annotation_version'].queryset = annotation_version_qs.order_by("-pk")
        self.fields['custom_columns_collection'].queryset = CustomColumnsCollection.filter_for_user(user)
        tag_config_qs = TagConfigCollection.filter_for_user(user)
        if tag_config_collection_id := self.instance.tag_config_collection_id:
            # Keep what it's set to selectable, otherwise saving any other setting clears it
            tag_config_qs |= TagConfigCollection.objects.filter(pk=tag_config_collection_id)
        self.fields['tag_config_collection'].queryset = tag_config_qs
        canonical_transcripts_qs = CanonicalTranscriptCollection.filter_for_user(user)
        if canonical_transcript_collection_id := self.instance.canonical_transcript_collection_id:
            canonical_transcripts_qs |= CanonicalTranscriptCollection.objects.filter(pk=canonical_transcript_collection_id)
        self.fields['canonical_transcript_collection'].queryset = canonical_transcripts_qs

    def clean_custom_columns_collection(self):
        ccc = self.cleaned_data["custom_columns_collection"]
        fni_qs = FilterNodeItem.objects.filter(filter_node__analysis=self.instance)
        invalid_items = fni_qs.exclude(field__in=ccc.get_variant_columns())
        if invalid_items.exists():
            node_items: dict[AnalysisNode, set] = defaultdict(set)
            for fni in invalid_items.order_by("filter_node"):
                node_items[fni.filter_node].add(fni.column.label)

            node_descriptions_list = []
            for node, columns in node_items.items():
                name = node.name or f"#{node.pk}"
                columns_description = ", ".join(columns)
                node_descriptions_list.append(f"'FilterNode {name}' uses: {columns_description}")
            node_descriptions = ", ".join(node_descriptions_list)
            msg = f"Cannot use these columns as they are missing columns used in this analysis: {node_descriptions}. "
            msg += "Either choose columns that contain these missing columns, or change/delete the nodes"
            raise forms.ValidationError(msg)
        return ccc

    def save(self, commit=True):
        instance = super().save(commit=False)
        if any(f in self.changed_data for f in Analysis.VERSION_BUMP_FIELDS):
            instance.version += 1

        if commit:
            with transaction.atomic():
                instance.save()
                if "analysis_horizontal_mode" in self.changed_data:
                    instance.rotate_node_positions()
        return instance


class ColumnSummaryForm(forms.Form):
    """ The node Summary tab shows one summary per picked column, stacked """
    columns = forms.MultipleChoiceField(widget=Select2Multiple(attrs={'data-placeholder': 'Columns...'}))

    def __init__(self, rich_columns, *args, **kwargs):
        super().__init__(*args, **kwargs)
        summarisable = ColumnSummaryForm.get_summarisable_columns(rich_columns)
        self.fields['columns'].choices = [(rc.name, rc.label) for rc in summarisable]

    @staticmethod
    def get_summarisable_columns(rich_columns):
        """ Columns from the catalogue whose value is selected out - the summary groups on the field """
        variantgrid_columns_dict = get_models_dict_by_column(VariantGridColumn, column="variant_column")
        return [rc for rc in rich_columns if rc.key and rc.name in variantgrid_columns_dict]


class SNPMatrixForm(forms.Form):
    conversion = forms.ChoiceField(choices=SNPMatrix.choices)
    significant_figures = forms.IntegerField(widget=NumberInput(attrs={'class': 'narrow', 'min': '0', 'step': '1'}))


class SelectGridColumnForm(forms.Form):
    GRID_COLUMNS_CHOICE = [('gene_symbol', 'Gene Symbol'),
                           ('gene_id', 'Gene Id')]
    export_grid_column = forms.ChoiceField(choices=GRID_COLUMNS_CHOICE)


class GraphTypeChoiceForm(forms.Form):
    COLORMAP_CHOICES = [('jet', 'jet'),
                        ('hot', 'hot'),
                        ('RdYlGn_r', 'green-red'),
                        ('gray', 'gray'),
                        ('gist_heat', 'heat')]
    graph_type = forms.ModelChoiceField(queryset=None, empty_label=None)
    cmap = forms.ChoiceField(choices=COLORMAP_CHOICES)

    def __init__(self, node, columns, *args, **kwargs):
        super().__init__(*args, **kwargs)

        # We don't join to observed variant anymore, but to keep compatibility
        # We can still get it if we have exactly 1 sample
        if len(node.get_sample_ids_with_genotype()) == 1:
            columns.append("observedvariant__zygosity")
            columns.append("observedvariant__allele_frequency")

        self.fields['graph_type'].queryset = NodeGraphType.objects.filter(required_column__in=columns)

    @property
    def has_graph_types(self):
        return self.fields["graph_type"].queryset.exists()


def _affected_widget() -> forms.CheckboxInput:
    """ Bootstrap custom switch - the wizard templates supply the custom-control wrapper and label """
    return forms.CheckboxInput(attrs={"class": "custom-control-input"})


BLANK_ROLE = ("", "---")


def _family_role_widget() -> forms.Select:
    return forms.Select(attrs={"class": "custom-select custom-select-sm"})


class FamilyWizardForm(forms.Form):
    """ Give each of a cohort's samples a role in the family, and say which of them are affected.
        Pass patient_sexes (one Sex per sample, in field order): a sample is refused the parent role
        its patient record's sex contradicts (PARENT_ROLE_BY_SEX), as the record is there to be
        corrected. A sex only guessed from chrX calls refuses nothing - it is warned about client side """
    ROLE_ENUM: type[models.TextChoices]
    SAMPLE_FIELDS: list[str] = []
    PARENT_ROLE_BY_SEX: dict = {}

    # Blank names the family after its members' roles and the cohort
    name = forms.CharField(required=False, widget=forms.TextInput(attrs={"class": "form-control"}))
    # Only asked for when the patient record and the sample's detected sex disagree
    proband_sex = forms.ChoiceField(choices=[("", "---")] + [(s, Sex(s).label) for s in Sex.FILLED_IN_CHOICES],
                                    required=False, widget=_family_role_widget())

    def __init__(self, *args, patient_sexes=None, **kwargs):
        super().__init__(*args, **kwargs)
        sexes = patient_sexes or [Sex.UNKNOWN] * len(self.SAMPLE_FIELDS)
        for field_name, sex in zip(self.SAMPLE_FIELDS, sexes):
            field = self.fields[field_name]
            withheld = self.roles_withheld_for_sex(sex)
            # Roles start blank so no two samples hold the same one until they're picked
            field.choices = [BLANK_ROLE, *[(value, label) for value, label in field.choices if value not in withheld]]

    @classmethod
    def roles_withheld_for_sex(cls, sex: Sex) -> list:
        """ The other sex's parent role - proband and sibling are open to anyone """
        if sex not in cls.PARENT_ROLE_BY_SEX:
            return []
        return [role for other_sex, role in cls.PARENT_ROLE_BY_SEX.items() if other_sex != sex]

    def clean(self):
        cleaned_data = super().clean()

        for a, b in itertools.combinations(self.SAMPLE_FIELDS, 2):
            a_v = cleaned_data.get(a)
            if a_v and a_v == cleaned_data.get(b):
                role = self.ROLE_ENUM(a_v)
                msg = f"Samples {a}/{b} are both assigned to: {role.label}"
                raise forms.ValidationError(msg)

        roles = [cleaned_data.get(field_name) for field_name in self.SAMPLE_FIELDS]
        if all(roles) and self.ROLE_ENUM.PROBAND not in roles:
            raise forms.ValidationError("One of the samples must be the proband")

        return cleaned_data

    @property
    def roles(self) -> list[str]:
        """ The role picked for each sample, in the order the samples were passed in """
        return [self.cleaned_data[field_name] for field_name in self.SAMPLE_FIELDS]

    @property
    def affected_by_role(self) -> dict:
        """ The proband is affected by definition - everyone else carries their own tick """
        affected = {}
        for i, field_name in enumerate(self.SAMPLE_FIELDS, start=1):
            role = self.cleaned_data[field_name]
            affected[role] = role == self.ROLE_ENUM.PROBAND or self.cleaned_data[f"sample_{i}_affected"]
        return affected


class UserTrioWizardForm(FamilyWizardForm):
    ROLE_ENUM = TrioSample
    SAMPLE_FIELDS = ["sample_1", "sample_2", "sample_3"]
    PARENT_ROLE_BY_SEX = {Sex.MALE: TrioSample.FATHER, Sex.FEMALE: TrioSample.MOTHER}

    sample_1 = forms.ChoiceField(choices=TrioSample.choices, widget=_family_role_widget())
    sample_1_affected = forms.BooleanField(required=False, widget=_affected_widget())
    sample_2 = forms.ChoiceField(choices=TrioSample.choices, widget=_family_role_widget())
    sample_2_affected = forms.BooleanField(required=False, widget=_affected_widget())
    sample_3 = forms.ChoiceField(choices=TrioSample.choices, widget=_family_role_widget())
    sample_3_affected = forms.BooleanField(required=False, widget=_affected_widget())


class UserQuadWizardForm(FamilyWizardForm):
    ROLE_ENUM = QuadSample
    SAMPLE_FIELDS = ["sample_1", "sample_2", "sample_3", "sample_4"]
    PARENT_ROLE_BY_SEX = {Sex.MALE: QuadSample.FATHER, Sex.FEMALE: QuadSample.MOTHER}

    sample_1 = forms.ChoiceField(choices=QuadSample.choices, widget=_family_role_widget())
    sample_1_affected = forms.BooleanField(required=False, widget=_affected_widget())
    sample_2 = forms.ChoiceField(choices=QuadSample.choices, widget=_family_role_widget())
    sample_2_affected = forms.BooleanField(required=False, widget=_affected_widget())
    sample_3 = forms.ChoiceField(choices=QuadSample.choices, widget=_family_role_widget())
    sample_3_affected = forms.BooleanField(required=False, widget=_affected_widget())
    sample_4 = forms.ChoiceField(choices=QuadSample.choices, widget=_family_role_widget())
    sample_4_affected = forms.BooleanField(required=False, widget=_affected_widget())


class UserDuoWizardForm(FamilyWizardForm):
    """ Mother/Father/Sibling/Proband, with only two samples to place - the relative's role is what
        the Duo stores as its relationship """
    ROLE_ENUM = DuoSample
    SAMPLE_FIELDS = ["sample_1", "sample_2"]
    PARENT_ROLE_BY_SEX = {Sex.MALE: DuoSample.FATHER, Sex.FEMALE: DuoSample.MOTHER}

    sample_1 = forms.ChoiceField(choices=DuoSample.choices, widget=_family_role_widget())
    sample_1_affected = forms.BooleanField(required=False, widget=_affected_widget())
    sample_2 = forms.ChoiceField(choices=DuoSample.choices, widget=_family_role_widget())
    sample_2_affected = forms.BooleanField(required=False, widget=_affected_widget())

    @property
    def relative_role(self) -> str:
        """ Mother, Father or Sibling - whichever of the two samples isn't the proband """
        return next(role for role in self.roles if role != DuoSample.PROBAND)


class TrioKaryomappingGeneForm(forms.Form):
    """ Gene and flanks to karyomap for a trio - a GET form, nothing is saved """
    gene_symbol = forms.ModelChoiceField(queryset=GeneSymbol.objects.all(),
                                         widget=ModelSelect2(url='gene_symbol_autocomplete',
                                                             attrs={'data-placeholder': 'Gene...'}))
    upstream_kb = forms.IntegerField(min_value=0, initial=2000, label="Upstream (kb)",
                                     widget=NumberInput(attrs={'class': 'narrow', 'step': '1000'}))
    downstream_kb = forms.IntegerField(min_value=0, initial=2000, label="Downstream (kb)",
                                       widget=NumberInput(attrs={'class': 'narrow', 'step': '1000'}))


class VCFLocusFilterForm(forms.Form):

    def __init__(self, *args, **kwargs):
        vcf_filters = kwargs.pop("vcf_filters")
        super().__init__(*args, **kwargs)

        pass_only = vcf_filters.pop("PASS")
        self.fields["PASS"] = forms.BooleanField(required=False, initial=pass_only)

        for filter_id, initial in sorted(vcf_filters.items(), key=lambda s: s[0].lower()):
            self.fields[filter_id] = forms.BooleanField(required=False, initial=initial)


class AnalysisFilterForm(forms.Form):
    analysis_type = forms.ChoiceField(choices=[('', '---')] + AnalysisType.choices, required=False)
    my_user = forms.BooleanField(required=False)
    date_min = forms.DateField(required=False, widget=forms.DateInput(attrs={'type': 'date'}))
    date_max = forms.DateField(required=False, widget=forms.DateInput(attrs={'type': 'date'}))

    def clean(self):
        cleaned = super().clean()
        dmin = cleaned.get('date_min')
        dmax = cleaned.get('date_max')

        if dmin and dmax and dmin > dmax:
            raise ValidationError('date_min must be <= date_max')


class AnalysisNodeIssuesFilterForm(forms.Form):
    """ Filters the failed nodes on the analysis issues page - shared by its grid and 'Reload matching' """
    node_class = forms.ChoiceField(required=False)
    modified_from = forms.DateField(required=False, widget=NativeDateInput())
    modified_to = forms.DateField(required=False, widget=NativeDateInput())
    error_contains = forms.CharField(required=False)
    max_nodes = forms.IntegerField(required=False, min_value=1, label="Reload at most",
                                   widget=forms.NumberInput(attrs={"style": "width: 7em"}))

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields['node_class'].choices = [('', 'All'), *get_node_class_choices()]
        self.num_matching: Optional[int] = None

    def get_queryset(self):
        """ What the grid shows and 'Reload matching' reloads. Invalid fields are left out of
            cleaned_data, so they don't filter.
            A reload is per analysis, so max_nodes takes whole analyses (oldest first) while they fit -
            always at least one, so an analysis with more failed nodes than the limit is still reachable.
            Sets num_matching (failed nodes before the cap) when capping, else leaves it None """
        self.is_valid()
        data = self.cleaned_data
        qs = AnalysisNode.objects.filter(status=NodeStatus.ERROR)
        if node_class := data.get('node_class'):
            qs = qs.filter(node_type=node_class)
        if modified_from := data.get('modified_from'):
            qs = qs.filter(modified__date__gte=modified_from)
        if modified_to := data.get('modified_to'):
            qs = qs.filter(modified__date__lte=modified_to)
        if error_contains := data.get('error_contains'):
            qs = qs.filter(errors__icontains=error_contains)

        if max_nodes := data.get('max_nodes'):
            analysis_counts = list(qs.order_by().values_list("analysis_id").annotate(Count("pk")).order_by("analysis_id"))
            self.num_matching = sum(analysis_nodes for _, analysis_nodes in analysis_counts)
            analysis_ids = []
            num_nodes = 0
            for analysis_id, analysis_nodes in analysis_counts:
                if analysis_ids and num_nodes + analysis_nodes > max_nodes:
                    break
                analysis_ids.append(analysis_id)
                num_nodes += analysis_nodes
            qs = qs.filter(analysis_id__in=analysis_ids)
        return qs


class SampleCandidatesSearchForm(forms.Form):
    max_samples = forms.IntegerField(required=False, initial=10, min_value=1)
    max_results = forms.IntegerField(required=False, initial=20, min_value=1)
    hom_ref = forms.BooleanField(required=False)
    het = forms.BooleanField(required=False, initial=True)
    hom_alt = forms.BooleanField(required=False, initial=True)


class CandidateStatusForm(forms.Form):
    candidate_status = forms.MultipleChoiceField(
        choices=CandidateStatus.choices,
        widget=forms.CheckboxSelectMultiple,
        required=False,
    )

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields["candidate_status"].initial = [CandidateStatus.OPEN, CandidateStatus.HIGHLIGHTED]


def get_mult_choice_form(choices, field_name: str, initial=None):
    """ initial = initially selected, default=all """
    if initial is None:
        initial = [c[0] for c in choices]

    fields = {
        field_name: forms.MultipleChoiceField(
            choices=choices,
            widget=forms.CheckboxSelectMultiple,
            required=False,
            label=field_name.capitalize(),
        )
    }

    FormClass = type("MultiChoiceForm", (forms.Form,), fields)

    class WrappedForm(FormClass):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.fields[field_name].initial = initial

    return WrappedForm


class AnalysisTemplateAutoLaunchForm(forms.Form):
    enrichment_kit = forms.ModelChoiceField(queryset=EnrichmentKit.objects.all(),
                                            required=False, blank=True,
                                            widget=ModelSelect2(url='enrichment_kit_autocomplete',
                                                                attrs={'data-placeholder': 'Enrichment Kit...'}))
    example_sample_name = forms.CharField(required=False)
    example_variant_caller = forms.CharField(required=False)
    example_vcf_source = forms.CharField(required=False)
