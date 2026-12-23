"""
The editor form for each analysis node type, one ModelForm per node (`<Type>NodeForm`), set as `form_class` on the
node's view in `analysis/views/nodes/node_views.py`. `BaseNodeForm` restricts every model choice to what the
analysis owner can see (and, for another user with write access, what they can see too) - the autocompletes only
narrow what's offered, so this is the permission check - and copies the node's own field errors onto the form. The
`*Mixin` forms carry JSON in hidden fields that the node editor's JS fills in before submit (allele frequency, VCF
locus filters, sample filters) or a single picker standing in for several FKs (`AncestorSampleSourceMixin`,
`SampleNodeForm.source`).
"""
import json
import re
from functools import cached_property
from typing import Any

from dal import forward
from django import forms
from django.core.exceptions import PermissionDenied
from django.db.models import Q, QuerySet
from django.forms.models import fields_for_model
from django.forms.widgets import CheckboxInput, HiddenInput, RadioSelect, TextInput
from django.http import Http404
from django.utils.text import slugify

from analysis import models
from analysis.enums import AnalysisTemplateType, NodeMatchInput
from analysis.models import Analysis, AnalysisNode, MOINode
from analysis.models.nodes.filters.classifications_node import ClassificationsNode
from analysis.models.nodes.filters.clinvar_node import ClinVarNode
from analysis.models.nodes.filters.conservation_node import ConservationNode
from analysis.models.nodes.filters.damage_node import DamageNode
from analysis.models.nodes.filters.damage_node_filters import (
    GROUP_NAMES,
    SENTENCE,
    get_effect_filters,
)
from analysis.models.nodes.filters.gene_list_node import GeneListNode
from analysis.models.nodes.filters.intersection_node import IntersectionNode
from analysis.models.nodes.filters.merge_node import MergeNode
from analysis.models.nodes.filters.phenotype_node import PhenotypeNode
from analysis.models.nodes.filters.population_node import PopulationNode
from analysis.models.nodes.filters.selected_in_parent_node import SelectedInParentNode
from analysis.models.nodes.filters.tag_node import TagNode
from analysis.models.nodes.filters.tissue_node import TissueNode
from analysis.models.nodes.filters.venn_node import VennNode
from analysis.models.nodes.node_allele_frequency import NodeAlleleFrequencyFilter
from analysis.models.nodes.node_vcf_filter import NodeVCFFilter
from analysis.models.nodes.sources.all_variants_node import AllVariantsNode
from analysis.models.nodes.sources.cohort_node import (
    CohortNode,
    CohortNodeZygosityFilter,
    CohortNodeZygosityFiltersCollection,
)
from analysis.models.nodes.sources.duo_node import DuoNode
from analysis.models.nodes.sources.pedigree_node import PedigreeNode
from analysis.models.nodes.sources.quad_node import QuadNode
from analysis.models.nodes.sources.sample_node import SampleNode
from analysis.models.nodes.sources.trio_node import TrioNode
from analysis.node_presets import NodePreset, get_node_presets, has_presets
from analysis.variant_text import resolve_variant_text
from annotation.models import VariantAnnotation
from annotation.pathogenicity_predictions import (
    ALPHAGENOME_SPLICING_MAX,
    ALPHAGENOME_SPLICING_MIN,
    ALPHAGENOME_SPLICING_STEP,
    ANNOTSV_ACMG_SCORE_CUTOFF,
    ANNOTSV_ACMG_SCORE_MAX,
    ANNOTSV_ACMG_SCORE_MIN,
    ANNOTSV_ACMG_SCORE_STEP,
    GENE_LOEUF_CUTOFF,
    GENE_LOEUF_MAX,
    GENE_LOEUF_MIN,
    GENE_LOEUF_STEP,
    GENE_MIS_Z_CUTOFF,
    GENE_MIS_Z_MAX,
    GENE_MIS_Z_MIN,
    GENE_MIS_Z_STEP,
    SPLICEAI_DELTA_CUTOFF,
    TOOLS,
)
from genes.custom_text_gene_list import create_custom_text_gene_list
from genes.models import CustomTextGeneList, GeneList, GeneListCategory, PanelAppPanel
from library.django_utils.autocomplete_utils import ListSelect2, ModelSelect2, ModelSelect2Multiple
from library.forms import NumberInput, StarsWidget
from library.guardian_utils import label_if_can_view
from library.utils import sha256sum_str
from ontology.models import OntologyTerm
from patients.enums import GnomADPopulation, SampleSourceLevel
from patients.models import Patient
from patients.sample_grouping import SOURCE_LEVELS, get_patient_for_source
from snpdb.enums import AlleleOriginFilterDefault
from snpdb.forms import GenomeBuildAutocompleteForwardMixin, VariantTypesField
from snpdb.models import Cohort, Lab, Sample, Tag, VCFFilter
from snpdb.models.models_genome import Contig, Cytoband
from uicore.widgets.date_widget import NativeDateInput

# Can use this for ModelForm.exclude to only use node specific fields
ANALYSIS_NODE_FIELDS = fields_for_model(AnalysisNode)
WIDGET_INTEGER_MIN_0 = NumberInput(attrs={'class': 'narrow', 'min': '0', 'step': '1'})
WIDGET_INTEGER_MIN_1 = NumberInput(attrs={'class': 'narrow', 'min': '1', 'step': '1'})
# Hidden field written by setupSlider() - the visible control is the .slider-container in the template
WIDGET_UNIT_INTERVAL_SLIDER = HiddenInput(attrs={'min': '0', 'max': '1', 'step': '0.05', 'decimal_places': '2'})


class AlleleFrequencyMixin(forms.Form):
    """ Hidden Field, automatically populated in base_editor ajaxForm beforeSerialize """
    allele_frequency = forms.CharField(widget=HiddenInput())

    def clean_allele_frequency(self):
        data = self.cleaned_data["allele_frequency"]
        return json.loads(data)

    def save_allele_frequency(self, node):
        allele_frequency_params: dict = self.cleaned_data.get("allele_frequency")
        if allele_frequency_params:
            group_operation = allele_frequency_params["group_operation"]
            sliders = allele_frequency_params["sliders"]

            af_filter, created = NodeAlleleFrequencyFilter.objects.get_or_create(node=node)
            af_filter.group_operation = group_operation
            af_filter.save()

            af_ranges = af_filter.nodeallelefrequencyrange_set
            if not created:
                af_ranges.all().delete()
            for min_val, max_val in sliders:
                af_ranges.create(min=min_val, max=max_val)


class VCFLocusFiltersMixin(forms.Form):
    """ Hidden Field, automatically populated in base_editor ajaxForm beforeSerialize.

        {"pass": bool, "by_vcf": {"<vcf_id>": ["LowDepth", ...]}} - PASS is global because it is the
        one FILTER value that means the same thing in every VCF; everything else belongs to the VCF
        that declared it. A node spanning VCFs stores a row per (vcf, filter). """
    vcf_locus_filters = forms.CharField(widget=HiddenInput())

    def clean_vcf_locus_filters(self):
        data = self.cleaned_data["vcf_locus_filters"]
        return json.loads(data)

    @staticmethod
    def get_saved_vcf_locus_filters(node) -> dict:
        """ What save_vcf_locus_filters wrote, in the shape the editor posts back """
        by_vcf = {}
        for vcf_id, filter_id in NodeVCFFilter.get_vcf_filter_ids(node):
            by_vcf.setdefault(str(vcf_id), []).append(filter_id)
        return {"pass": NodeVCFFilter.has_pass(node), "by_vcf": by_vcf}

    def save_vcf_locus_filters(self, node):
        vcfs = node.get_vcf_locus_filter_vcfs()
        if not vcfs:
            return

        vcf_locus_filters = self.cleaned_data["vcf_locus_filters"] or {}
        by_vcf = vcf_locus_filters.get("by_vcf") or {}
        vcfs_by_id = {str(vcf.pk): vcf for vcf in vcfs}

        nvf_qs = NodeVCFFilter.objects.filter(node=node)
        saved_vcfs = type(node).objects.get(pk=node.pk).get_vcf_locus_filter_vcfs()
        if set(saved_vcfs) != set(vcfs) and not any(by_vcf.get(vcf_id) for vcf_id in vcfs_by_id):
            # Moved to another VCF with nothing ticked on it yet - leave the old VCF's rows for
            # node.save() to carry over by name (@see NodeVCFFilter.carry_over_to_vcf)
            nvf_qs = nvf_qs.filter(Q(vcf_filter__isnull=True) | Q(vcf_filter__vcf__in=vcfs))
        nvf_qs.delete()

        if vcf_locus_filters.get("pass"):
            NodeVCFFilter.objects.create(node=node, vcf_filter=None)

        for vcf_id, filter_ids in by_vcf.items():
            vcf = vcfs_by_id.get(str(vcf_id))
            if vcf is None:
                continue  # A VCF the node no longer reads
            for vcf_filter in VCFFilter.objects.filter(vcf=vcf, filter_id__in=filter_ids):
                NodeVCFFilter.objects.create(node=node, vcf_filter=vcf_filter)


def _label_for_viewer(obj, viewer) -> str:
    return label_if_can_view(obj, viewer) if viewer else str(obj)


class AncestorSampleSourceMixin(forms.Form):
    """ How the four AncestorSampleMixin filter nodes work out the samples they filter on.

        `sample_source` carries "<sample|patient>:<pk>" - one control rather than a sample select and
        a patient select, since the node reads exactly one of them
        (@see analysis/models/nodes/cohort_mixin.py:AncestorSampleMixin). The choices are the
        ancestor samples the node validates against and the patients they resolve to, so they are
        already permission checked and small enough for a plain Select. """
    sample_source = forms.ChoiceField(required=False, label="Applies to")

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields["sample_source"].choices = self._get_sample_source_choices()
        self.fields["sample_source"].initial = self._get_sample_source_initial()

    def label_choices_for_viewer(self, user):
        super().label_choices_for_viewer(user)
        self.fields["sample_source"].choices = self._get_sample_source_choices(user)

    def _get_sample_source_choices(self, viewer=None) -> list:
        samples = sorted(self.instance.get_ancestor_samples(), key=lambda s: s.pk)
        samples_by_patient = {}
        for sample in samples:
            if patient := get_patient_for_source(SampleSourceLevel.SAMPLE, sample):
                samples_by_patient.setdefault(patient, []).append(sample)

        choices = [("", "---------")]
        choices.extend((f"patient:{patient.pk}",
                        f"{_label_for_viewer(patient, viewer)} (all {len(patient_samples)} samples)")
                       for patient, patient_samples in samples_by_patient.items())
        choices.extend((f"sample:{sample.pk}", str(sample.name)) for sample in samples)
        return choices

    def _get_sample_source_initial(self) -> str:
        if self.instance.sample:
            return f"sample:{self.instance.sample_id}"
        if self.instance.patient:
            return f"patient:{self.instance.patient_id}"
        return ""

    def get_analysis_variable_field(self, field_name: str) -> str:
        """ The picker stands in for whichever FK is set - that FK is what a template's
            AnalysisVariable is keyed on, since populate_arguments sets node fields by name """
        if field_name == "sample_source":
            return "patient" if self.instance.patient else "sample"
        return super().get_analysis_variable_field(field_name)

    def set_sample_source(self, node):
        """ Unpack the picker into the node's sample / patient - exactly one of them is set """
        value = self.cleaned_data.get("sample_source")
        kind, _, pk = (value or "").partition(":")
        if kind == "sample":
            node._set_sample(Sample.objects.get(pk=pk))
        elif kind == "patient":
            node._set_patient(Patient.objects.get(pk=pk))
        else:
            node._set_sample(None)


class BaseNodeForm(forms.ModelForm):
    editor = None  # the user saving the node, when NodeView has set it
    PRESET_FIELD = "preset"

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._restrict_choices_to_analysis_user()
        if self.has_presets:
            # The key of the preset picked from the dropdown, set by node_presets.js
            self.fields[self.PRESET_FIELD] = forms.CharField(required=False, widget=HiddenInput())
        if ignorable_fields := self.instance.get_ignorable_error_fields():
            label = f"Ignore {', '.join(ignorable_fields)} errors"
            self.fields["ignore_field_errors"] = forms.BooleanField(required=False, label=label,
                                                                    initial=self.instance.ignore_field_errors)

    def _restrict_choices_to_analysis_user(self):
        """ Everything in an analysis is read as its owner, so a picked cohort, gene list etc has to be
            one the owner can see - the autocompletes only narrow what's offered, not what's posted """
        self._restrict_choices_to(self.instance.analysis.user)

    def label_choices_for_viewer(self, user):
        """ An analysis can be shared with someone who can't open its patients. Forms with a patient picker
            override this to keep the choice but not the name """

    def restrict_choices_to_editor(self, user):
        """ Someone else with write access can only pick what they can view as well, or sharing an analysis
            would share everything its owner can see. What the node already has stays valid, so they can still
            save the node's other fields """
        self.editor = user
        if user != self.instance.analysis.user:
            self._restrict_choices_to(user, keep_current=True)

    def _restrict_choices_to(self, user, keep_current=False):
        for name, field in self.fields.items():
            if isinstance(field, forms.ModelChoiceField):
                model = field.queryset.model
                if filter_for_user := getattr(model, "filter_for_user", None):
                    allowed = Q(pk__in=filter_for_user(user).values("pk"))
                    if keep_current and (current := self._current_pks(name)):
                        allowed |= Q(pk__in=current)
                    field.queryset = field.queryset.filter(allowed)

    def _current_pks(self, field_name) -> list:
        value = self.initial.get(field_name)
        values = value if isinstance(value, (list, tuple, QuerySet)) else [value]
        return [getattr(v, "pk", v) for v in values if v is not None]

    def _post_clean(self):
        """ The instance now carries the submitted values, so the node's own field checks can run """
        super()._post_clean()
        if "ignore_field_errors" in self.cleaned_data:
            self.instance.ignore_field_errors = self.cleaned_data["ignore_field_errors"]
        if preset_key := self.cleaned_data.get(self.PRESET_FIELD):
            presets_by_key = {preset.key: preset for preset in get_node_presets(self.instance)}
            if preset := presets_by_key.get(preset_key):
                # The criterion is what the node is for, so it names the node rather than the generated cutoffs
                self.instance.name = preset.name
                self.instance.auto_node_name = False
        for field, errors in self.instance.get_field_errors().items():
            if field in self.fields:
                for error in errors:
                    self.add_error(field, error)

    # ACMG criterion presets (#2605, analysis/node_presets.py). Applying one resets every form field to the node's
    # default then sets the preset's own, so a leftover filter can't quietly AND itself in. A field that isn't a
    # model field names its reset value here; one the preset should leave alone goes in PRESET_KEEP_FIELDS.
    PRESET_KEEP_FIELDS: frozenset[str] = frozenset()
    PRESET_FIELD_DEFAULTS: dict[str, Any] = {}

    @property
    def has_presets(self) -> bool:
        return has_presets(type(self.instance))

    def get_preset_data(self) -> list[dict]:
        """ The presets as the editor's dropdown and node_presets.js take them, each with the complete form state """
        return [{"key": preset.key, "label": preset.label, "description": preset.description,
                 "values": self._preset_form_values(preset)} for preset in get_node_presets(self.instance)]

    def _preset_form_values(self, preset: NodePreset) -> dict[str, Any]:
        values = {}
        for name in self.fields:
            if name in self.PRESET_KEEP_FIELDS or name == self.PRESET_FIELD:
                continue
            if name in self.PRESET_FIELD_DEFAULTS:
                values[name] = self.PRESET_FIELD_DEFAULTS[name]
            else:
                values[name] = self._meta.model._meta.get_field(name).get_default()
        values.update(preset.values)
        return values

    @property
    def media(self):
        m = super().media
        if self.instance.analysis.template_type == AnalysisTemplateType.TEMPLATE:
            m += forms.Media(js=["js/analysis_templates.js"])
        return m

    def get_analysis_variable_field(self, field_name: str) -> str:
        """ The node field an AnalysisVariable on this form field is keyed on - the same name, unless
            a form field stands in for one (see SampleNodeForm.source) """
        return field_name


class VCFSourceNodeForm(AlleleFrequencyMixin, VCFLocusFiltersMixin, BaseNodeForm):

    def set_node_fields(self, node):
        """ Node fields the form works out rather than binding straight to. Runs before the filter
            and allele frequency rows, which are resolved against what the node now reads """

    def save(self, commit=True):
        node = super().save(commit=False)
        self.set_node_fields(node)
        self.save_allele_frequency(node)
        self.save_vcf_locus_filters(node)
        if commit:
            node.save()
        return node


class AlleleFrequencyNodeForm(AncestorSampleSourceMixin, AlleleFrequencyMixin, BaseNodeForm):
    class Meta:
        model = models.AlleleFrequencyNode
        fields = ()

    def save(self, commit=True):
        node = super().save(commit=False)
        self.set_sample_source(node)
        self.save_allele_frequency(node)
        if commit:
            node.save()
        return node


class AnalysisNodeForm(BaseNodeForm):
    """ Warning: This only shows hide_node_and_descendants_upon_template_configuration_error for templates """
    auto_name = forms.CharField(required=False, widget=HiddenInput())

    class Meta:
        fields = ('name', 'auto_node_name', 'output_node',
                  'hide_node_and_descendants_upon_template_configuration_error')
        model = AnalysisNode
        widgets = {'name': TextInput()}

    def __init__(self, *args, **kwargs):
        node = kwargs["instance"]
        initial = kwargs.get("initial", {})
        initial["auto_name"] = node.get_node_name()
        kwargs["initial"] = initial
        super().__init__(*args, **kwargs)

        if self.instance.analysis.template_type != AnalysisTemplateType.TEMPLATE:
            del self.fields['hide_node_and_descendants_upon_template_configuration_error']
        self.fields.pop("ignore_field_errors", None)  # Set from the node's own editor


class AnalysisOutputNodeChoiceForm(forms.Form):
    node = forms.ModelChoiceField(queryset=AnalysisNode.objects.all())

    def __init__(self, analysis: Analysis, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if analysis:
            node_qs = analysis.analysisnode_set.filter(output_node=True).order_by("name")
        else:
            node_qs = AnalysisNode.objects.none()
        self.fields["node"].queryset = node_qs


class AllVariantsNodeForm(GenomeBuildAutocompleteForwardMixin, BaseNodeForm):
    genome_build_fields = ["contigs", "cytobands"]
    contigs = forms.ModelMultipleChoiceField(required=False,
                                             queryset=Contig.objects.all(),
                                             widget=ModelSelect2Multiple(url='contig_autocomplete',
                                                                         attrs={'data-placeholder': 'Chromosome...'}))
    cytobands = forms.ModelMultipleChoiceField(required=False,
                                               queryset=Cytoband.objects.all(),
                                               widget=ModelSelect2Multiple(url='cytoband_autocomplete',
                                                                           attrs={'data-placeholder': 'Band or arm, eg 11p13, 17p'}))
    variant_types = VariantTypesField(include_reference=True, label="Variant types")

    class Meta:
        model = AllVariantsNode
        fields = ('max_variant', "gene_symbol", "variant_types",
                  "min_het_or_hom_count", "max_het_or_hom_count",
                  "min_unk_count", "max_unk_count", "min_ref_count", "max_ref_count",
                  "min_hom_count", "max_hom_count", "min_het_count", "max_het_count")
        widgets = {'max_variant': HiddenInput(),
                   'gene_symbol': ModelSelect2(url='gene_symbol_autocomplete',
                                               attrs={'data-placeholder': 'Gene...'}),
                   'min_het_or_hom_count': WIDGET_INTEGER_MIN_0,
                   'max_het_or_hom_count': WIDGET_INTEGER_MIN_1,
                   'min_unk_count': WIDGET_INTEGER_MIN_0,
                   'max_unk_count': WIDGET_INTEGER_MIN_1,
                   'min_ref_count': WIDGET_INTEGER_MIN_0,
                   'max_ref_count': WIDGET_INTEGER_MIN_1,
                   'min_het_count': WIDGET_INTEGER_MIN_0,
                   'max_het_count': WIDGET_INTEGER_MIN_1,
                   'min_hom_count': WIDGET_INTEGER_MIN_0,
                   'max_hom_count': WIDGET_INTEGER_MIN_1}

    def save(self, commit=True):
        node = super().save(commit=False)

        contigs_set = self.instance.allvariantsnodecontig_set
        contigs_set.all().delete()
        for contig in self.cleaned_data["contigs"]:
            contigs_set.create(contig=contig)

        cytobands_set = self.instance.allvariantsnodecytoband_set
        cytobands_set.all().delete()
        for cytoband in self.cleaned_data["cytobands"]:
            cytobands_set.create(cytoband=cytoband)

        if commit:
            node.save()
        return node


class VennNodeForm(BaseNodeForm):
    class Meta:
        model = VennNode
        fields = ('set_operation',)


class BuiltInFilterNodeForm(BaseNodeForm):
    class Meta:
        model = models.BuiltInFilterNode
        fields = ("built_in_filter", "clinvar_stars_min", "cosmic_count_min")
        widgets = {"clinvar_stars_min": StarsWidget(stars=4),
                   "cosmic_count_min": HiddenInput(attrs={"min": 0, "max": 50, "step": 1})}


class SignificanceFilterFormMixin:
    """ The editor greys out the pill row for the origin the node isn't filtering on, and disabled pills
        don't post - keep the stored values so switching the origin back restores what was on """
    GERMLINE_FIELDS: tuple[str, ...] = ()
    SOMATIC_FIELDS: tuple[str, ...] = ()
    MATCHING_VARIANTS_LABEL: str = ""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # The enum is shared, so each node names the source it reads when it has no parent
        self.fields["node_input"].choices = [
            (value, self.MATCHING_VARIANTS_LABEL if value == NodeMatchInput.MATCHING_VARIANTS else label)
            for value, label in NodeMatchInput.choices
        ]

    def clean(self):
        cleaned_data = super().clean()
        allele_origin = cleaned_data.get("allele_origin")
        if allele_origin == AlleleOriginFilterDefault.SOMATIC:
            remembered_fields = self.GERMLINE_FIELDS
        elif allele_origin == AlleleOriginFilterDefault.GERMLINE:
            remembered_fields = self.SOMATIC_FIELDS
        else:
            remembered_fields = ()
        for field in remembered_fields:
            cleaned_data[field] = getattr(self.instance, field)
        return cleaned_data


class ClassificationsNodeForm(SignificanceFilterFormMixin, BaseNodeForm):
    GERMLINE_FIELDS = tuple(ClassificationsNode.FIELD_CLINICAL_SIGNIFICANCE)
    SOMATIC_FIELDS = tuple(ClassificationsNode.FIELD_SOMATIC_CLINICAL_SIGNIFICANCE)
    MATCHING_VARIANTS_LABEL = "All classifications in this database (no parent)"

    lab = forms.ModelMultipleChoiceField(queryset=Lab.objects.all(),
                                         required=False,
                                         widget=ModelSelect2Multiple(url='lab_autocomplete',
                                                                     attrs={'data-placeholder': 'Lab...'}))

    class Meta:
        model = ClassificationsNode
        fields = ('node_input', 'lab', 'allele_origin',
                  'other', 'benign', 'likely_benign', 'vus', 'likely_pathogenic', 'pathogenic',
                  'tier_1', 'tier_2', 'tier_3', 'tier_4')
        widgets = {
            'allele_origin': RadioSelect(),
        }

    def save(self, commit=True):
        node = super().save(commit=False)

        lab_set = node.classificationsnodelab_set
        lab_set.all().delete()
        for lab in self.cleaned_data["lab"]:
            lab_set.create(lab=lab)

        if commit:
            node.save()
        return node


class ClinVarNodeForm(SignificanceFilterFormMixin, BaseNodeForm):
    GERMLINE_FIELDS = tuple(ClinVarNode.FIELD_PATHOGENICITY)
    SOMATIC_FIELDS = tuple(ClinVarNode.FIELD_SOMATIC_TIER) + tuple(ClinVarNode.FIELD_ONCOGENICITY)
    MATCHING_VARIANTS_LABEL = "All records in ClinVar (no parent)"

    variation_ids = forms.CharField(required=False, label="ClinVar variation IDs",
                                    widget=TextInput(attrs={'placeholder': 'eg 12345, 67890'}))

    class Meta:
        model = ClinVarNode
        fields = ('node_input', 'allele_origin',
                  'germline_pathogenic', 'germline_likely_pathogenic', 'germline_uncertain',
                  'germline_likely_benign', 'germline_benign', 'germline_other',
                  'somatic_tier_1', 'somatic_tier_2', 'somatic_tier_3', 'somatic_tier_4',
                  'oncogenicity_oncogenic', 'oncogenicity_likely_oncogenic', 'oncogenicity_uncertain',
                  'oncogenicity_likely_benign', 'oncogenicity_benign',
                  'stars_min', 'conflicting', 'conflicting_significance')
        widgets = {
            'allele_origin': RadioSelect(),
            'stars_min': StarsWidget(),
            'conflicting_significance': TextInput(attrs={'placeholder': 'eg Pathogenic'}),
        }

    # Whether the node reads its parent or all of ClinVar is the node's shape, not evidence
    PRESET_KEEP_FIELDS = frozenset({"node_input"})
    PRESET_FIELD_DEFAULTS = {"variation_ids": ""}

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields["variation_ids"].initial = ", ".join(str(v) for v in self.instance.variation_ids)

    def clean_variation_ids(self) -> list[int]:
        variation_ids = []
        for value in re.split(r"[,\s]+", self.cleaned_data["variation_ids"]):
            if value:
                try:
                    variation_ids.append(int(value))
                except ValueError as e:
                    raise forms.ValidationError(f"'{value}' is not a ClinVar variation ID") from e
        return variation_ids

    def save(self, commit=True):
        node = super().save(commit=False)
        node.variation_ids = self.cleaned_data["variation_ids"]
        if commit:
            node.save()
        return node


class CohortNodeForm(VCFSourceNodeForm):
    per_sample_zygosity = forms.CharField(widget=HiddenInput())

    class Meta:
        model = CohortNode
        exclude = ANALYSIS_NODE_FIELDS
        widgets = {'cohort': ModelSelect2(url='cohort_autocomplete',
                                          attrs={'data-placeholder': 'Cohort...'}),
                   'min_het_or_hom_count': WIDGET_INTEGER_MIN_0,
                   'max_het_or_hom_count': WIDGET_INTEGER_MIN_1,
                   'min_unk_count': WIDGET_INTEGER_MIN_0,
                   'max_unk_count': WIDGET_INTEGER_MIN_1,
                   'min_ref_count': WIDGET_INTEGER_MIN_0,
                   'max_ref_count': WIDGET_INTEGER_MIN_1,
                   'min_het_count': WIDGET_INTEGER_MIN_0,
                   'max_het_count': WIDGET_INTEGER_MIN_1,
                   'min_hom_count': WIDGET_INTEGER_MIN_0,
                   'max_hom_count': WIDGET_INTEGER_MIN_1,
                   "min_ad": WIDGET_INTEGER_MIN_0,
                   "min_dp": WIDGET_INTEGER_MIN_0,
                   "min_gq": WIDGET_INTEGER_MIN_0,
                   "max_pl": WIDGET_INTEGER_MIN_0,
                   'accordion_panel': HiddenInput()}

    def __init__(self, *args, **kwargs):
        genome_build = kwargs.pop("genome_build", None)
        super().__init__(*args, **kwargs)
        widget_forward = [forward.Const(True, "exclude_archived")]
        if genome_build:
            widget_forward.append(forward.Const(genome_build.pk, "genome_build_id"))
        self.fields["cohort"].widget.forward = widget_forward

    def save(self, commit=True):
        node = super().save(commit=False)
        if node.cohort:
            per_sample_zygosity = self.cleaned_data["per_sample_zygosity"]
            if per_sample_zygosity:
                per_sample_zygosity = json.loads(per_sample_zygosity)
                cnzfc = CohortNodeZygosityFiltersCollection.get_for_node_and_cohort(node, node.cohort)

                for zyg_data in per_sample_zygosity:
                    cnzf_id = zyg_data['id']
                    cnzf_col_id = int(zyg_data['collection'])
                    show_in_grid = zyg_data.get('show_in_grid', True)
                    zygosity_ref = zyg_data.get('zygosity_ref', True)
                    zygosity_het = zyg_data.get('zygosity_het', True)
                    zygosity_hom = zyg_data.get('zygosity_hom', True)
                    zygosity_none = zyg_data.get('zygosity_none', True)

                    if cnzfc.pk != cnzf_col_id:
                        msg = f"Loaded {cnzfc} ({cnzfc.pk}), didn't match passed value: {cnzf_col_id}"
                        raise ValueError(msg)

                    cnzf = CohortNodeZygosityFilter.objects.get(pk=cnzf_id, collection=cnzfc)
                    cnzf.show_in_grid = show_in_grid
                    cnzf.zygosity_ref = zygosity_ref
                    cnzf.zygosity_het = zygosity_het
                    cnzf.zygosity_hom = zygosity_hom
                    cnzf.zygosity_none = zygosity_none
                    cnzf.save()

        if commit:
            node.save()
        return node


class ConservationNodeForm(BaseNodeForm):
    class Meta:
        model = ConservationNode
        exclude = ANALYSIS_NODE_FIELDS
        widgets = {
            "any_scaled_min": HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        num_steps = 20
        for field_name, field in self.individual_conservation_score_fields.items():
            data = VariantAnnotation.CONSERVATION_SCORES[field_name]
            step = (data['max'] - data['min']) / num_steps
            field.widget = HiddenInput(attrs={"min": data['min'], "max": data['max'], "step": step})

    @property
    def individual_conservation_score_names(self) -> list[str]:
        return list(self.individual_conservation_score_fields)

    @property
    def individual_conservation_score_fields(self) -> dict:
        conservation_score_fields = {}
        for field_name in self.instance.get_individual_field_names():
            field = self.fields[field_name]
            conservation_score_fields[field_name] = field
        return conservation_score_fields


class DamageNodeForm(BaseNodeForm):
    variant_types = VariantTypesField()

    class Meta:
        model = DamageNode
        exclude = ANALYSIS_NODE_FIELDS
        widgets = {
            "accordion_panel": HiddenInput(),
            "splice_min": HiddenInput(attrs={"min": 0, "max": 1, "step": 0.1, "data-default": SPLICEAI_DELTA_CUTOFF}),
            "alphagenome_splicing_min": HiddenInput(attrs={"min": ALPHAGENOME_SPLICING_MIN,
                                                           "max": ALPHAGENOME_SPLICING_MAX,
                                                           "step": ALPHAGENOME_SPLICING_STEP}),
            "cosmic_count_min": HiddenInput(attrs={"min": 0, "max": 50, "step": 1}),
            # data-default: the published cutoff (Pathogenicity Thresholds page), where the slider starts
            "gene_loeuf_max": HiddenInput(attrs={"min": GENE_LOEUF_MIN, "max": GENE_LOEUF_MAX,
                                                 "step": GENE_LOEUF_STEP, "data-default": GENE_LOEUF_CUTOFF}),
            "gene_mis_z_min": HiddenInput(attrs={"min": GENE_MIS_Z_MIN, "max": GENE_MIS_Z_MAX,
                                                 "step": GENE_MIS_Z_STEP, "data-default": GENE_MIS_Z_CUTOFF}),
            "annotsv_acmg_score_min": HiddenInput(attrs={"min": ANNOTSV_ACMG_SCORE_MIN, "max": ANNOTSV_ACMG_SCORE_MAX,
                                                         "step": ANNOTSV_ACMG_SCORE_STEP,
                                                         "data-default": ANNOTSV_ACMG_SCORE_CUTOFF}),
            "damage_predictions_min": HiddenInput(attrs={"min": 0, "step": 1}),
            # Columns v1
            "cadd_score_min": HiddenInput(attrs={"min": 0, "max": 70, "step": 1}),
            "revel_score_min": HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
            # Columns v2
            'bayesdel_noaf_rankscore_min': HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
            'cadd_raw_rankscore_min': HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
            'clinpred_rankscore_min': HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
            'metalr_rankscore_min': HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
            'revel_rankscore_min': HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
            'vest4_rankscore_min': HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
            # Columns v3
            'alphamissense_rankscore_min': HiddenInput(attrs={"min": 0, "max": 1, "step": 0.05}),
        }

    GROUPS = tuple(GROUP_NAMES.items())

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields["damage_predictions_min"].widget.attrs["max"] = self.instance.num_prediction_fields
        # Columns v4 raw-score sliders driven by the per-tool table. data-* threshold attrs drive the
        # calibrated ClinGen colour bands and value colouring in damagenode_editor.js (omitted when None).
        for tool in TOOLS:
            if tool.raw_field:
                attrs = {"min": tool.raw_min, "max": tool.raw_max, "step": tool.raw_step}
                if tool.raw_pathogenic_threshold is not None:
                    attrs["data-pathogenic-min"] = tool.raw_pathogenic_threshold
                if tool.raw_max_benign_threshold is not None:
                    attrs["data-benign-max"] = tool.raw_max_benign_threshold
                self.fields[tool.node_threshold_field].widget = HiddenInput(attrs=attrs)
        for effect_filter in self.effect_filters:
            if effect_filter.default is not None:
                self.fields[effect_filter.key].widget.attrs["data-default"] = effect_filter.default

    @cached_property
    def effect_filters(self):
        return get_effect_filters(self.instance)

    @cached_property
    def filter_rows(self) -> list[dict]:
        """ The editor's rows, each filter with its bound fields - damagenode_editor.js places them in their group """
        node = self.instance
        rows = []
        for effect_filter in self.effect_filters:
            values = []
            for i, field_name in enumerate(effect_filter.value_fields):
                if field_name == "alphagenome_splicing_min" and not node.has_alphagenome_splicing():
                    continue
                widget = self.fields[field_name].widget
                values.append({
                    "field": self[field_name],
                    "slider": isinstance(widget, HiddenInput),
                    "flag": isinstance(widget, CheckboxInput),
                    "choices": field_name == "variant_types",
                    "control": effect_filter.value_controls[i] if effect_filter.value_controls else None,
                })
            # A row drawing more than one value gives each its own on/off - with one, the row being there is the switch
            multi = len(values) > 1
            rows.append({
                "filter": effect_filter,
                "label": effect_filter.multi_label if multi else effect_filter.label,
                "multi": multi,
                "values": values,
                "required_field": self[effect_filter.required_field] if effect_filter.required_field else None,
                "allow_null_field": self[effect_filter.allow_null_field] if effect_filter.allow_null_field else None,
                "legacy_null_field": self[effect_filter.legacy_null_field] if effect_filter.legacy_null_field else None,
            })
        return rows

    def get_editor_options(self) -> dict:
        """ What initDamageNodeEditor (damagenode_editor.js) needs to place, add and describe the rows """
        def model_default(field_name):
            return DamageNode._meta.get_field(field_name).get_default() if field_name else None

        filters = [{
            "key": f.key,
            "label": f.label,
            "category": f.category,
            "valueFields": f.value_fields,
            "words": f.words,
            "requiredField": f.required_field,
            "allowNullField": f.allow_null_field,
            "nullWords": f.null_words,
            "legacyNullField": f.legacy_null_field,
            "legacyNullWords": f.legacy_null_words,
            "defaultRequired": model_default(f.required_field),
            "defaultAllowNull": model_default(f.allow_null_field),
        } for f in self.effect_filters]
        return {"filters": filters, "sentence": SENTENCE}


class FilterNodeForm(BaseNodeForm):
    """ This isn't used - just need a form for ModelView """

    class Meta:
        model = models.FilterNode
        exclude = ANALYSIS_NODE_FIELDS


class GeneListNodeForm(AncestorSampleSourceMixin, BaseNodeForm):
    custom_gene_list_text = forms.CharField(widget=forms.Textarea(attrs={'placeholder': 'Gene names...'}),
                                            required=False)
    gene_list = forms.ModelMultipleChoiceField(required=False,
                                               queryset=GeneList.objects.all(),
                                               widget=ModelSelect2Multiple(url='category_gene_list_autocomplete',
                                                                           attrs={'data-placeholder': 'Gene List...'},
                                                                           forward=(forward.Const(None, 'category'),)))
    panel_app_panel_aus = forms.ModelMultipleChoiceField(required=False,
                                                         queryset=PanelAppPanel.objects.all(),
                                                         widget=ModelSelect2Multiple(
                                                             url='panel_app_panel_aus_autocomplete',
                                                             attrs={
                                                                 'data-placeholder': 'Australian Genomics PanelApp panel...'}))

    panel_app_panel_eng = forms.ModelMultipleChoiceField(required=False,
                                                         queryset=PanelAppPanel.objects.all(),
                                                         widget=ModelSelect2Multiple(
                                                             url='panel_app_panel_eng_autocomplete',
                                                             attrs={
                                                                 'data-placeholder': 'Genomics England PanelApp panel...'}))

    class Meta:
        model = GeneListNode
        fields = ("pathology_test_version", "min_panel_app_confidence", "exclude", "accordion_panel")
        widgets = {
            "pathology_test_version": ModelSelect2(url='pathology_test_version_autocomplete',
                                                   attrs={'data-placeholder': 'Pathology Test...'},
                                                   forward=(forward.Const(True, "active"),)),
            'accordion_panel': HiddenInput(),
        }

    def save(self, commit=True):
        node = super().save(commit=False)
        custom_gene_list_text = self.cleaned_data["custom_gene_list_text"].strip()
        if custom_gene_list_text:
            sha256_hash = sha256sum_str(custom_gene_list_text)
            if node.custom_text_gene_list:
                custom_text_gene_list = node.custom_text_gene_list
                if custom_text_gene_list.sha256_hash != sha256_hash:
                    custom_text_gene_list.sha256_hash = 'deleted_will_regen'
                    if custom_text_gene_list.gene_list is not None:
                        custom_text_gene_list.gene_list.delete()
                        custom_text_gene_list.gene_list = None
                    custom_text_gene_list.gene_list = None
            else:
                custom_text_gene_list = CustomTextGeneList()

            # logging.debug("gene_list is currently %s", custom_text_gene_list.gene_list)
            custom_text_gene_list.name = f"Node_{self.instance.pk}_custom"
            custom_text_gene_list.text = custom_gene_list_text
            custom_text_gene_list.save()
            create_custom_text_gene_list(custom_text_gene_list, self.instance.analysis.user.username,
                                         GeneListCategory.NODE_CUSTOM_TEXT, hidden=True)
            node.custom_text_gene_list = custom_text_gene_list
        elif node.custom_text_gene_list:
            # Cleared the text - remove the gene list rather than filtering against an empty one
            custom_text_gene_list = node.custom_text_gene_list
            node.custom_text_gene_list = None
            if custom_text_gene_list.gene_list:
                custom_text_gene_list.gene_list.delete()
            custom_text_gene_list.delete()

        # TODO: I'm sure there's a way to get Django to handle this via save_m2m()
        gl_set = node.genelistnodegenelist_set
        gl_set.all().delete()
        for gene_list in self.cleaned_data["gene_list"]:
            gl_set.create(gene_list=gene_list)

        # PanelAppPanel app objects are the same
        pap_set = node.genelistnodepanelapppanel_set
        pap_set.all().delete()
        for form_name in ["panel_app_panel_aus", "panel_app_panel_eng"]:
            for pap in self.cleaned_data[form_name]:
                pap_set.create(panel_app_panel=pap)

        # _set_sample also resolves the sample's active QC gene list
        self.set_sample_source(node)

        if commit:
            node.save()
        return node


class IntersectionNodeForm(GenomeBuildAutocompleteForwardMixin, BaseNodeForm):
    genome_build_fields = ["genomic_intervals_collection", "contigs", "cytobands"]
    VARIANT_TEXT_PLACEHOLDER = "\n".join([
        "One entry per line, eg:",
        "rs6025",
        "NM_000552.4:c.3922G>A",
        "1:169519049 T>C",
        "CA285410130",
        "chr1:169519049-169520049",
        "11p13-p12",
    ])
    contigs = forms.ModelMultipleChoiceField(required=False,
                                             queryset=Contig.objects.all(),
                                             widget=ModelSelect2Multiple(url='contig_autocomplete',
                                                                         attrs={'data-placeholder': 'Chromosome...'}))
    cytobands = forms.ModelMultipleChoiceField(required=False,
                                               queryset=Cytoband.objects.all(),
                                               widget=ModelSelect2Multiple(url='cytoband_autocomplete',
                                                                           attrs={'data-placeholder': 'Band or arm, eg 11p13, 17p'}))

    class Meta:
        model = IntersectionNode
        fields = ("genomic_intervals_collection", "variant_text", "accordion_panel")
        widgets = {
            "genomic_intervals_collection": ModelSelect2(url='genomic_intervals_collection_autocomplete',
                                                         attrs={'data-placeholder': 'Genomic Intervals...'}),
            'accordion_panel': HiddenInput(),
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields["variant_text"].widget = forms.Textarea(attrs={"rows": 6,
                                                                  "placeholder": self.VARIANT_TEXT_PLACEHOLDER})
        self.variant_text_resolution = None

    def clean(self):
        cleaned_data = super().clean()
        # Resolving hits external services (dbSNP, ClinGen), so only do it when the text actually changed
        if "variant_text" in self.changed_data:
            analysis = self.instance.analysis
            self.variant_text_resolution = resolve_variant_text(analysis.user, analysis.genome_build,
                                                                cleaned_data.get("variant_text"))
            for error in self.variant_text_resolution.errors:
                self.add_error("variant_text", error)
        return cleaned_data

    def save(self, commit=True):
        node = super().save(commit=False)

        if self.variant_text_resolution is not None:
            node.variant_ids = self.variant_text_resolution.variant_ids
            node.variant_regions = self.variant_text_resolution.regions
            node.variant_text_unresolved = self.variant_text_resolution.unresolved

        contigs_set = self.instance.intersectionnodecontig_set
        contigs_set.all().delete()
        for contig in self.cleaned_data["contigs"]:
            contigs_set.create(contig=contig)

        cytobands_set = self.instance.intersectionnodecytoband_set
        cytobands_set.all().delete()
        for cytoband in self.cleaned_data["cytobands"]:
            cytobands_set.create(cytoband=cytoband)

        if commit:
            node.save()
        return node


class MergeNodeForm(BaseNodeForm):
    """ This doesn't do anything, just need a ModelForm for view """

    class Meta:
        model = MergeNode
        exclude = ANALYSIS_NODE_FIELDS


class MOINodeForm(AncestorSampleSourceMixin, BaseNodeForm):
    mondo = forms.ModelMultipleChoiceField(required=False,
                                           queryset=OntologyTerm.objects.all(),
                                           widget=ModelSelect2Multiple(url='mondo_autocomplete',
                                                                       attrs={
                                                                           'data-placeholder': 'Curated MONDO disease...'},
                                                                       forward=(forward.Const(True, 'gene_disease'),)))

    class Meta:
        model = MOINode
        exclude = list(ANALYSIS_NODE_FIELDS) + ["sample", "patient"]
        widgets = {
            'min_date': NativeDateInput(allow_future=True),
            'max_date': NativeDateInput(allow_future=True),
            'accordion_panel': HiddenInput(),
        }

    def __init__(self, *args, **kwargs):
        """ We save data as the raw fields, only slugify in the form """
        super().__init__(*args, **kwargs)

        # Dynamically add fields
        ontology_version = self.instance.analysis.annotation_version.ontology_version
        moi_list, submitters = ontology_version.moi_and_submitters()
        moi_initial = {}
        moi_related = self.instance.moinodemodeofinheritance_set
        if moi_related.exists():
            for moi_moi in moi_related.values_list("mode_of_inheritance", flat=True):
                moi_initial[moi_moi] = True

        for moi in moi_list:
            field = f"moi_{slugify(moi)}"
            field_kwargs = {}
            if moi_initial:  # Some set
                fi = moi_initial.get(moi, False)
            else:
                fi = True  # All set
            field_kwargs["initial"] = fi
            self.fields[field] = forms.BooleanField(required=False, label=moi, **field_kwargs)

        submitter_initial = {}
        submitter_related = self.instance.moinodesubmitter_set
        if submitter_related.exists():
            for submitter in submitter_related.values_list("submitter", flat=True):
                submitter_initial[submitter] = True
        for submitter in submitters:
            field = f"submitter_{slugify(submitter)}"
            field_kwargs = {}
            if submitter_initial:  # Some set
                fi = submitter_initial.get(submitter, False)
            else:
                fi = True  # All set
            field_kwargs["initial"] = fi
            self.fields[field] = forms.BooleanField(required=False, label=submitter, **field_kwargs)

    def save(self, commit=True):
        node = super().save(commit=False)
        self.set_sample_source(node)

        ontology_term_set = self.instance.moinodeontologyterm_set
        ontology_term_set.all().delete()  # Clear existing
        for ot in self.cleaned_data["mondo"]:
            ontology_term_set.create(ontology_term=ot)

        ontology_version = self.instance.analysis.annotation_version.ontology_version
        moi_list, submitters = ontology_version.moi_and_submitters()
        RELATED = [
            ("moinodemodeofinheritance_set", "mode_of_inheritance", "moi_", moi_list),
            ("moinodesubmitter_set", "submitter", "submitter_", submitters),
        ]
        for (relation, fk, prefix, fields) in RELATED:
            related_set = getattr(node, relation)
            related_set.all().delete()  # Clear existing
            # If ALL of them are set, then don't worry about setting any
            data = {}
            for field in fields:
                data[field] = self.cleaned_data[prefix + slugify(field)]
            if not all(data.values()):
                for key, value in data.items():
                    if value:
                        related_set.create(**{fk: key})

        if commit:
            node.save()
        return node

    def _get_fields_with_prefix(self, prefix) -> list[str]:
        fields = []
        for field_name in self.fields:
            if field_name.startswith(prefix):
                fields.append(self[field_name])
        return fields

    def get_moi_fields(self) -> list[str]:
        return self._get_fields_with_prefix("moi_")

    def get_submitter_fields(self) -> list[str]:
        return self._get_fields_with_prefix("submitter_")


class PedigreeNodeForm(GenomeBuildAutocompleteForwardMixin, VCFSourceNodeForm):
    genome_build_fields = ["pedigree"]
    exclude_archived = True

    class Meta:
        model = PedigreeNode
        exclude = ANALYSIS_NODE_FIELDS
        widgets = {
            "pedigree": ModelSelect2(url='pedigree_autocomplete',
                                     attrs={'data-placeholder': 'Pedigree...'}),
            "min_ad": WIDGET_INTEGER_MIN_0,
            "min_dp": WIDGET_INTEGER_MIN_0,
            "min_gq": WIDGET_INTEGER_MIN_0,
            "max_pl": WIDGET_INTEGER_MIN_0,
        }


class PhenotypeNodeForm(BaseNodeForm):
    """ `phenotype_source` carries "<patient|cohort>:<pk>" - one control rather than a patient select
        and a cohort select, since the node reads exactly one of them
        (@see analysis/models/nodes/filters/phenotype_node.py:PhenotypeNode.get_phenotype_source).
        The choices are the ancestors the node validates against, so they are already permission
        checked and small enough for a plain grouped Select. """
    phenotype_source = forms.ChoiceField(required=False, label="Phenotype from")
    omim = forms.ModelMultipleChoiceField(required=False,
                                          queryset=OntologyTerm.objects.all(),
                                          widget=ModelSelect2Multiple(url='omim_autocomplete',
                                                                      attrs={'data-placeholder': 'OMIM...'}))
    hpo = forms.ModelMultipleChoiceField(required=False,
                                         queryset=OntologyTerm.objects.all(),
                                         widget=ModelSelect2Multiple(url='hpo_autocomplete',
                                                                     attrs={'data-placeholder': 'HPO...'}))

    mondo = forms.ModelMultipleChoiceField(required=False,
                                           queryset=OntologyTerm.objects.all(),
                                           widget=ModelSelect2Multiple(url='mondo_autocomplete',
                                                                       attrs={'data-placeholder': 'MONDO...'}))

    class Meta:
        model = PhenotypeNode
        exclude = list(ANALYSIS_NODE_FIELDS) + ["patient", "cohort"]
        widgets = {
            "text_phenotype": TextInput(attrs={'placeholder': 'Phenotype text'}),
            'accordion_panel': HiddenInput(),
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields["phenotype_source"].choices = self._get_phenotype_source_choices()
        self.fields["phenotype_source"].initial = self._get_phenotype_source_initial()

    def label_choices_for_viewer(self, user):
        super().label_choices_for_viewer(user)
        self.fields["phenotype_source"].choices = self._get_phenotype_source_choices(user)

    def _get_phenotype_source_choices(self, viewer=None) -> list:
        choices = [("", "---------")]
        if patients := list(self.instance.get_ancestor_patients_qs().order_by("pk")):
            choices.append(("Patients", [(f"patient:{p.pk}", _label_for_viewer(p, viewer)) for p in patients]))
        if cohorts := self.instance.get_ancestor_cohorts():
            cohort_choices = []
            for cohort in cohorts:
                label = cohort.name if cohort.phenotype else f"{cohort.name} (no phenotype)"
                cohort_choices.append((f"cohort:{cohort.pk}", label))
            choices.append(("Cohorts", cohort_choices))
        return choices

    def _get_phenotype_source_initial(self) -> str:
        if self.instance.cohort:
            return f"cohort:{self.instance.cohort_id}"
        if self.instance.patient:
            return f"patient:{self.instance.patient_id}"
        return ""

    def get_analysis_variable_field(self, field_name: str) -> str:
        """ The picker stands in for whichever FK is set - that FK is what a template's
            AnalysisVariable is keyed on, since populate_arguments sets node fields by name """
        if field_name == "phenotype_source":
            return "cohort" if self.instance.cohort else "patient"
        return super().get_analysis_variable_field(field_name)

    def _set_phenotype_source(self, node):
        """ Unpack the picker into the node's patient / cohort - at most one of them is set """
        value = self.cleaned_data.get("phenotype_source")
        kind, _, pk = (value or "").partition(":")
        if kind == "patient":
            node._set_patient(Patient.objects.get(pk=pk))
        elif kind == "cohort":
            node._set_cohort(Cohort.objects.get(pk=pk))
        else:
            node._set_patient(None)

    def save(self, commit=True):
        node = super().save(commit=False)
        self._set_phenotype_source(node)

        # TODO: I'm sure there's a way to get Django to handle this via save_m2m()
        ontology_term_set = self.instance.phenotypenodeontologyterm_set
        ontology_term_set.all().delete()
        for ontology_field in ["omim", "hpo", "mondo"]:
            for ot in self.cleaned_data[ontology_field]:
                ontology_term_set.create(ontology_term=ot)

        if commit:
            node.save()
        return node


class PopulationNodeForm(BaseNodeForm):
    gnomad_population = forms.MultipleChoiceField(
        required=False,
        widget=forms.CheckboxSelectMultiple,
        choices=GnomADPopulation.choices,
    )

    class Meta:
        model = PopulationNode
        fields = ('percent', 'group_operation', 'gnomad_af', 'gnomad_popmax_af',
                  'gnomad_fafmax_faf95_max', 'gnomad_fafmax_faf99_max', 'af_1kg', 'af_uk10k', 'topmed_af',
                  'gnomad_ac_max', 'gnomad_hom_alt_max', 'gnomad_hemi_count_max', 'show_gnomad_filtered', 'zygosity', 'use_internal_counts', 'max_samples',
                  'internal_percent', 'keep_internally_classified_pathogenic', 'keep_clinvar_pathogenic')
        widgets = {'gnomad_ac_max': WIDGET_INTEGER_MIN_0,
                   'gnomad_hom_alt_max': WIDGET_INTEGER_MIN_0,
                   'gnomad_hemi_count_max': WIDGET_INTEGER_MIN_0,
                   'max_samples': WIDGET_INTEGER_MIN_1}

    PRESET_FIELD_DEFAULTS = {"gnomad_population": []}

    def save(self, commit=True):
        node = super().save(commit=False)
        gnomad_population = self.cleaned_data["gnomad_population"]
        gpop_set = node.populationnodegnomadpopulation_set
        gpop_set.all().delete()
        for pop_code in gnomad_population:
            gpop_set.create(population_node=node, population=pop_code)
        if commit:
            node.save()
        return node


class SampleFiltersMixin(forms.Form):
    """ Hidden field, automatically populated in base_editor ajaxForm beforeSerialize.

        Per sample overrides of the node's genotype filters - what sapath#301 asked for, different
        settings per caller. Only the fields the user set are sent and stored, so anything else
        follows the node, including for a sample linked to the extraction later.

        {"<sample_id>": {"min_ad": 10, "zygosity": "EO", "pass_only": true, "af_min": 0.2}} """
    sample_filters = forms.CharField(widget=HiddenInput(), required=False)
    OVERRIDE_FIELDS = list(SampleNode.THRESHOLD_FIELDS) + ["zygosity", "pass_only", "af_min", "af_max"]

    def clean_sample_filters(self):
        data = self.cleaned_data["sample_filters"]
        if not data:
            return {}
        return {int(sample_id): values for sample_id, values in json.loads(data).items()}

    @staticmethod
    def get_saved_sample_filters(node) -> dict:
        """ What save_sample_filters wrote, in the shape the editor posts back - only what was
            overridden, since a field the row leaves out is one the editor shows as inherited """
        overrides = {}
        for row in node.samplenodesamplefilter_set.all():
            values = {f: value for f in SampleFiltersMixin.OVERRIDE_FIELDS
                      if (value := getattr(row, f)) is not None}
            if values:
                overrides[row.sample_id] = values
        return overrides

    def save_sample_filters(self, node):
        sample_filters: dict = self.cleaned_data.get("sample_filters") or {}
        filter_set = node.samplenodesamplefilter_set
        filter_set.all().delete()

        samples = node.get_source_samples()
        if len(samples) < 2:
            # Reading one sample, the node's own fields are that sample's settings - which is what
            # the editor shows, so a row overriding them would win over what the user can see
            node.__dict__.pop("_sample_filters", None)
            return

        for sample in samples:
            posted = sample_filters.get(sample.pk) or {}
            values = {f: value for f in SampleFiltersMixin.OVERRIDE_FIELDS
                      if (value := posted.get(f)) is not None}
            if values:
                filter_set.create(sample=sample, **values)
        node.__dict__.pop("_sample_filters", None)  # Rows just changed under the cached lookup


class SampleNodeForm(GenomeBuildAutocompleteForwardMixin, SampleFiltersMixin, VCFSourceNodeForm):
    """ One picker for all four levels - the editor asks for the thing, not for a level and then a
        thing. `source` carries "<level>:<pk>"; save() unpacks it into source_level plus one FK. """
    source = forms.CharField(
        label="Source",
        widget=ListSelect2(url='sample_source_autocomplete',
                           attrs={'data-placeholder': 'Patient, specimen, extraction or sample...'}))

    GENOTYPE_FIELDS = ["zygosity_ref", "zygosity_het", "zygosity_hom", "zygosity_unk"]
    DEPTH_FIELDS = ["min_ad", "min_dp", "min_gq", "max_pl", "allele_frequency"]
    COPY_RATIO_FIELDS = ["min_copy_gain_ratio", "max_copy_loss_ratio"]
    LOCKED_INPUT_FIELDS = ['source', 'restrict_to_qc_gene_list']
    # Only meaningful over a single sample - hidden at group levels rather than given an invented meaning
    SAMPLE_LEVEL_FIELDS = ["sample_gene_list", "restrict_to_qc_gene_list"]
    genome_build_fields = ["source"]
    exclude_archived = True

    class Meta:
        model = SampleNode
        exclude = list(ANALYSIS_NODE_FIELDS) + ["has_gene_coverage", "source_level",
                                                "sample", "extraction", "specimen", "patient"]
        widgets = {
            "min_ad": WIDGET_INTEGER_MIN_0,
            "min_dp": WIDGET_INTEGER_MIN_0,
            "min_gq": WIDGET_INTEGER_MIN_0,
            "max_pl": WIDGET_INTEGER_MIN_0,
            "min_copy_gain_ratio": NumberInput(attrs={'class': 'narrow', 'min': '1', 'step': 'any'}),
            "max_copy_loss_ratio": NumberInput(attrs={'class': 'narrow', 'min': '0', 'max': '1', 'step': 'any'}),
            "sample_gene_list": ModelSelect2Multiple(url='category_gene_list_autocomplete',
                                                     attrs={'data-placeholder': 'Sample Gene List...'},
                                                     forward=(None, 'category'),),  # Set in __init__
        }

    def __init__(self, *args, has_genotype=True, has_depth=True, has_copy_ratio=True, lock_input_sources=False,
                 **kwargs):
        super().__init__(*args, **kwargs)

        # A saved node has to round trip - select2 loads its options by ajax, so the current one is
        # put in as a choice or the box comes back empty
        if source_object := self.instance.get_source_object():
            value = f"{self.instance.source_level}:{source_object.pk}"
            self.fields["source"].initial = value
            self.fields["source"].widget.choices = [(value, str(source_object))]

        remove_fields = []
        if has_genotype is False:
            # Ref still applies - reference genotypes are the one zygosity a VCF without GT stores
            remove_fields.extend(f for f in SampleNodeForm.GENOTYPE_FIELDS if f != "zygosity_ref")
        if has_depth is False:
            remove_fields.extend(SampleNodeForm.DEPTH_FIELDS)
        if has_copy_ratio is False:
            remove_fields.extend(SampleNodeForm.COPY_RATIO_FIELDS)

        if lock_input_sources:
            remove_fields.extend(SampleNodeForm.LOCKED_INPUT_FIELDS)

        if self.instance.is_group_level:
            remove_fields.extend(SampleNodeForm.SAMPLE_LEVEL_FIELDS)

        for f in remove_fields:
            if f in self.fields:
                del self.fields[f]

        # Set forward
        if "sample_gene_list" in self.fields:
            sample_gl = GeneListCategory.get_or_create_category(GeneListCategory.SAMPLE_GENE_LIST, hidden=True)
            self.fields["sample_gene_list"].widget.forward = [
                forward.Const(sample_gl.pk, "category")
            ]

    def label_choices_for_viewer(self, user):
        super().label_choices_for_viewer(user)
        source_object = self.instance.get_source_object()
        if source_object and self.instance.is_group_level and "source" in self.fields:
            value = self.fields["source"].initial
            self.fields["source"].widget.choices = [(value, label_if_can_view(source_object, user))]

    def get_analysis_variable_field(self, field_name: str) -> str:
        """ The picker stands in for whichever FK the level uses - that FK is what a template's
            AnalysisVariable is keyed on, since populate_arguments sets node fields by name """
        if field_name == "source":
            return self.instance.source_field
        return super().get_analysis_variable_field(field_name)

    def clean_source(self):
        value = self.cleaned_data["source"]
        if not value:
            return None
        level, _, pk = value.partition(":")
        source_level = SOURCE_LEVELS.get(level)
        if source_level is None or level not in SampleNode.implemented_source_levels():
            raise forms.ValidationError(f"Unknown source level: '{level}'")
        model = source_level.model
        current_source = self.instance.get_source_object()
        is_current = current_source is not None and value == f"{self.instance.source_level}:{current_source.pk}"
        users = [self.instance.analysis.user]
        if self.editor and not is_current:
            users.append(self.editor)
        try:
            for user in users:
                source = model.get_for_user(user, pk)
            return level, source
        except (Http404, PermissionDenied, ValueError) as e:
            raise forms.ValidationError(f"Could not use {model._meta.verbose_name} '{pk}'") from e

    def set_node_fields(self, node):
        if "source" in self.fields:
            level, source_object = self.cleaned_data["source"] or (SampleSourceLevel.SAMPLE, None)
            node.source_level = level
            for source_level, field_name in SampleNode.SOURCE_LEVEL_FIELDS.items():
                setattr(node, field_name, source_object if source_level == level else None)
            # The filter and allele frequency rows below are resolved against what the node now
            # reads, so the group this node resolved before the pick changed has to go
            node.__dict__.pop("_sample_group", None)

    def save(self, commit=True):
        node = super().save(commit=commit)
        self.save_sample_filters(node)
        return node


class SelectedInParentNodeForm(BaseNodeForm):
    """ This doesn't do anything, just need a ModelForm for view """

    class Meta:
        model = SelectedInParentNode
        exclude = ANALYSIS_NODE_FIELDS


class TagNodeForm(BaseNodeForm):
    # The editor's tag pills are the picker - they maintain the selection as hidden inputs
    tags = forms.ModelMultipleChoiceField(required=False,
                                          queryset=Tag.objects.none(),
                                          widget=forms.MultipleHiddenInput)

    class Meta:
        model = TagNode
        exclude = ANALYSIS_NODE_FIELDS
        widgets = {
            "mode": forms.RadioSelect(attrs={'class': 'horizontal-radio'}),
            "node_input": forms.RadioSelect(),
        }
        labels = {
            "tagged_within_days": "Only tags added within (days)",
            "include_resolved": "Include resolved",
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Everything the pills can offer has to validate: a retired tag still tagged in this
        # analysis, or one the node already filters on
        q_selectable = Q(retired__isnull=True) | Q(varianttag__analysis=self.instance.analysis)
        if self.instance.pk:
            q_selectable |= Q(tagnodetag__tag_node=self.instance)
        self.fields["tags"].queryset = Tag.objects.filter(q_selectable).distinct()

        if not self.instance.visible:
            # Hide in special all tags node (tags button) - it's always all of this analysis' tags, no parent
            for field_name in ("mode", "node_input", "tagged_within_days"):
                self.fields[field_name].widget = HiddenInput()

    def save(self, commit=True):
        node = super().save(commit=False)

        # TODO: I'm sure there's a way to get Django to handle this via save_m2m()
        tags_set = self.instance.tagnodetag_set
        tags_set.all().delete()

        for tag in self.cleaned_data["tags"]:
            tags_set.create(tag=tag)

        if commit:
            node.save()
        return node


class TissueNodeForm(BaseNodeForm):
    class Meta:
        model = TissueNode
        exclude = ANALYSIS_NODE_FIELDS
        widgets = {'text_tissue': TextInput(),
                   'accordion_panel': HiddenInput()}


def _family_node_form(node_class) -> type[VCFSourceNodeForm]:
    """ The Duo/Trio/Quad editor forms differ only in the family they pick """
    source_field = node_class.FAMILY_SHAPE.source_field

    class Meta:
        model = node_class
        exclude = ANALYSIS_NODE_FIELDS
        widgets = {
            source_field: ModelSelect2(url=f'{source_field}_autocomplete',
                                       attrs={'data-placeholder': f'{source_field.title()}...'}),
            "min_ad": WIDGET_INTEGER_MIN_0,
            "min_dp": WIDGET_INTEGER_MIN_0,
            "min_gq": WIDGET_INTEGER_MIN_0,
            "max_pl": WIDGET_INTEGER_MIN_0,
            "mosaic_max_af": WIDGET_UNIT_INTERVAL_SLIDER,
            "mosaic_min_alt_reads": WIDGET_INTEGER_MIN_1,
        }

    attrs = {
        "__module__": __name__,
        "genome_build_fields": [source_field],
        "exclude_archived": True,
        "Meta": Meta,
    }
    return type(f"{node_class.__name__}Form", (GenomeBuildAutocompleteForwardMixin, VCFSourceNodeForm), attrs)


TrioNodeForm = _family_node_form(TrioNode)
QuadNodeForm = _family_node_form(QuadNode)
DuoNodeForm = _family_node_form(DuoNode)


class ZygosityNodeForm(AncestorSampleSourceMixin, BaseNodeForm):
    class Meta:
        model = models.ZygosityNode
        fields = ("zygosity", 'exclude')

    def save(self, commit=True):
        node = super().save(commit=False)
        self.set_sample_source(node)
        if commit:
            node.save()
        return node
