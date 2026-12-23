"""
snpdb's Django forms: the BaseForm / BaseModelForm variants that drop the ':' label suffix, the
autocomplete-backed pickers (user, lab, genome build via GenomeBuildAutocompleteForwardMixin), the
Lab / Organization / VCF / user settings model forms (ROFormMixin gives read-only rendering), the
Guardian GroupPermissionForm, manual variant entry and creating an API token. VCFForm hides unused sample-field columns, so
not every model field is on the form.
"""
import collections
from datetime import timedelta
from functools import cached_property
from typing import Optional

from crispy_forms.bootstrap import FieldWithButtons
from crispy_forms.layout import Field, Layout, Submit
from dal import forward
from django import forms
from django.conf import settings
from django.contrib.auth.models import Group, User
from django.core.exceptions import ValidationError
from django.db.models import BooleanField, ExpressionWrapper, Q
from django.forms import ALL_FIELDS, BaseInlineFormSet, EmailInput, URLInput, inlineformset_factory
from django.forms.forms import DeclarativeFieldsMetaclass
from django.forms.widgets import HiddenInput, NullBooleanSelect, Textarea, TextInput
from guardian import shortcuts
from guardian.shortcuts import assign_perm, remove_perm

from annotation.enums import ManualVariantEntryType
from annotation.models import ManualVariantEntry
from library.cache import timed_cache
from library.django_utils.autocomplete_utils import ModelSelect2, ModelSelect2Multiple
from library.forms import ROFormMixin
from library.guardian_utils import DjangoPermission, no_access_label
from patients.models import Extraction, Patient, Specimen
from snpdb import models
from snpdb.enums import (
    DEFAULT_GRID_LOADING_ANIMATIONS,
    AlleleOriginBucket,
    GridLoadingAnimation,
    ImportStatus,
    SampleFileType,
    VariantOrigin,
)
from snpdb.models import (
    TAG_ALLELE_ORIGIN_CHOICES,
    VCF,
    Cohort,
    CustomColumnsCollection,
    GenomicIntervalsCollection,
    LabUserSettingsOverride,
    OrganizationUserSettingsOverride,
    Project,
    Sample,
    SampleFilePath,
    SettingsInitialGroupPermission,
    Tag,
    UserContact,
    UserSettings,
    UserSettingsOverride,
)
from snpdb.models.models import Lab, Organization
from snpdb.models.models_genome import GenomeBuild
from snpdb.models.models_lab_request import (
    LabRequest,
    email_matches_website,
    group_name_slug,
    lab_group_name,
)
from snpdb.models.models_user_settings import (
    ANALYSIS_NODE_ZOOM_MAX,
    ANALYSIS_NODE_ZOOM_MIN,
    ANALYSIS_NODE_ZOOM_STEP,
    UserDataPrefix,
)
from snpdb.sample_file_path import PATTERN_KEYS, validate_sample_file_path_pattern
from snpdb.tag_operations import get_case_collision
from snpdb.variant_filters import get_variant_type_choices
from uicore.utils.form_helpers import FormHelperHelper, form_helper_horizontal
from uicore.widgets.optional_range_widget import OptionalRangeWidget
from variantgrid.perm_path import get_visible_url_names
from variantgrid.tips import get_tips


class BaseForm(forms.BaseForm):
    """
    Removes the ":" suffix on forms
    """

    def __init__(self, *args, **kwargs):
        kwargs.setdefault('label_suffix', '')
        super().__init__(*args, **kwargs)


class BaseDeclareForm(BaseForm, metaclass=DeclarativeFieldsMetaclass):
    pass


class BaseModelForm(forms.ModelForm):
    """
    Removes the ":" suffix on forms
    """

    def __init__(self, *args, **kwargs):
        kwargs.setdefault('label_suffix', '')
        super().__init__(*args, **kwargs)


class GenomeBuildAutocompleteForwardMixin:
    genome_build_fields = []
    # Subclasses set exclude_archived=True to forward exclude_archived to the
    # underlying autocomplete view, dropping rows whose source data is archived.
    exclude_archived = False

    def __init__(self, *args, **kwargs):
        genome_build = kwargs.pop("genome_build", None)
        super().__init__(*args, **kwargs)
        for f in self.genome_build_fields:
            widget_forward = []
            if genome_build:
                widget_forward.append(forward.Const(genome_build.pk, "genome_build_id"))
            if self.exclude_archived:
                widget_forward.append(forward.Const(True, "exclude_archived"))
            self.fields[f].widget.forward = widget_forward


class LabMemberForm(forms.Form):
    """ Pick someone to add to a lab - the pool is whoever the acting user is allowed to add """
    user = forms.ModelChoiceField(queryset=User.objects.none(),
                                  label="User",
                                  widget=ModelSelect2(url='lab_add_member_autocomplete',
                                                      attrs={'data-placeholder': 'User...'}))

    def __init__(self, *args, **kwargs):
        self.lab = kwargs.pop("lab")
        self.for_user = kwargs.pop("for_user")
        super().__init__(*args, **kwargs)
        user_field = self.fields['user']
        user_field.queryset = self.lab.candidate_members_qs(self.for_user)
        user_field.widget.forward = [forward.Const(self.lab.pk, "lab_id")]

    def clean_user(self):
        user = self.cleaned_data["user"]
        if not self.lab.candidate_members_qs(self.for_user).filter(pk=user.pk).exists():
            raise ValidationError(f"{user} cannot be added to {self.lab}")
        return user


class LabRequestForm(forms.ModelForm):
    class Meta:
        model = LabRequest
        fields = ("organization_name", "lab_name", "website", "email")
        labels = {"organization_name": "Organisation", "website": "Institution website",
                  "email": "Institutional email"}
        help_texts = {"organization_name": "eg the university or hospital",
                      "website": "Your institution's home page - your email must be on the same domain",
                      "email": "We email a link to this address to confirm it is yours"}
        widgets = {"organization_name": TextInput(), "lab_name": TextInput()}

    def clean(self):
        cleaned_data = super().clean()
        email = cleaned_data.get("email")
        website = cleaned_data.get("website")
        if email and website and not email_matches_website(email, website):
            raise ValidationError("Your email address must be on the same domain as the institution's website")
        return cleaned_data


class LabRequestApproveForm(forms.Form):
    """ Group names come from the names: a new organisation's from its name, the lab's from both """
    organization = forms.ModelChoiceField(queryset=Organization.objects.filter(active=True), required=False,
                                          label="Existing organisation",
                                          help_text="Leave blank to create a new organisation with the name below")
    organization_name = forms.CharField(label="New organisation name", required=False)
    lab_name = forms.CharField()

    def clean(self):
        cleaned_data = super().clean()
        organization = cleaned_data.get("organization")
        organization_name = cleaned_data.get("organization_name")
        lab_name = cleaned_data.get("lab_name")
        if organization:
            organization_group_name = organization.group_name
        elif organization_name:
            organization_group_name = group_name_slug(organization_name)
            if not organization_group_name:
                raise ValidationError({"organization_name": "Needs letters or numbers"})
            if Organization.objects.filter(group_name=organization_group_name).exists():
                raise ValidationError({"organization": f"An organisation '{organization_group_name}' already "
                                                       f"exists - pick it"})
        else:
            raise ValidationError({"organization_name": "Pick an existing organisation or name a new one"})

        if lab_name:
            if not group_name_slug(lab_name):
                raise ValidationError({"lab_name": "Needs letters or numbers"})
            group_name = lab_group_name(organization_group_name, lab_name)
            if Lab.objects.filter(group_name=group_name).exists() or Group.objects.filter(name=group_name).exists():
                raise ValidationError({"lab_name": f"Group '{group_name}' already exists"})
        return cleaned_data


class UserSelectForm(forms.Form):
    user = forms.ModelChoiceField(queryset=User.objects.all(),
                                  required=False,
                                  widget=ModelSelect2(url='username_autocomplete',
                                                      attrs={'data-placeholder': 'Username...'}))


class KeycloakUserForm(BaseForm):
    base_fields = collections.OrderedDict()
    base_fields['first_name'] = forms.CharField(required=True, max_length=100)
    base_fields['last_name'] = forms.CharField(required=True, max_length=100)
    base_fields['email'] = forms.EmailField(required=True)
    base_fields['lab'] = forms.ModelChoiceField(
        required=True,
        queryset=Lab.objects.all(),
        widget=ModelSelect2(url='lab_autocomplete',
                            attrs={'data-placeholder': 'Lab...'}))

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.helper = form_helper_horizontal()
        self.helper.layout = Layout(
            Field('first_name'),
            Field('last_name'),
            Field('email'),
            Field('lab'),
            Submit('submit', 'Create User')
        )


class LabSelectForm(forms.Form):
    lab = forms.ModelChoiceField(queryset=Lab.objects.all(),
                                 required=False,
                                 widget=ModelSelect2(url='lab_autocomplete',
                                                     attrs={'data-placeholder': 'Lab...'}))


class LabMultiSelectForm(forms.Form):
    lab = forms.ModelMultipleChoiceField(queryset=Lab.objects.all(),
                                         required=False,
                                         widget=ModelSelect2Multiple(url='lab_autocomplete',
                                                                     attrs={'data-placeholder': 'Lab...'}))


class TagForm(forms.Form):
    tag = forms.ModelChoiceField(queryset=Tag.live_qs(),
                                 widget=ModelSelect2(url='tag_autocomplete',
                                                     attrs={'data-placeholder': 'Tag...'}))


class UserForm(BaseModelForm):

    class Meta:
        model = User
        fields = ['first_name', 'last_name', 'email']
        labels = {
            "first_name": "First Name",
            "last_name": "Last Name",
            "email": "Email Address",
            "username": "Username"
        }


class UserContactForm(BaseModelForm):

    class Meta:
        model = UserContact
        fields = ['phone_number']
        widgets = {'phone_number': TextInput()}
        labels = {
            "phone_number": "Phone Number"
        }


class LabForm(forms.ModelForm, ROFormMixin):
    class Meta:
        model = Lab
        # fields = '__all__'
        exclude = ("css_class", )
        read_only = ("name", "external", "group_name", "organization")
        widgets = {
            "name": TextInput(),
            "city": TextInput(),
            "state": TextInput(),
            "country": TextInput(),
            "contact_name": TextInput(),
            "contact_email": TextInput(),
            "contact_phone": TextInput(),
            "url": TextInput(),
            "css_class": TextInput(),
            "group_name": TextInput(),
            "email": EmailInput(),
            "slack_webhook": URLInput()
        }
        labels = {
            "email": "Group Email",
            "url": "URL",
            "group_name": "Group Name",
            "organization": "Organisation",  # really need to do translations, even if just en-US vs en-UK
            "slack_webhook": "Slack Webhook",
            "contact_name": "Contact Name",
            "contact_email": "Contact Email",
            "contact_phone": "Contact Phone",
            "mme_enabled": "MatchMaker Exchange Enabled — shares VUS and above at "
                           "3rd Party Databases level"
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Labs on non-MME deployments never see the opt-in toggle.
        if not settings.MME_ENABLED:
            self.fields.pop("mme_enabled", None)
        help_texts = {
            "email": "Lab wide email for discordance and general communications.",
            "contact_name": "Name of contact person available for other labs to contact (if applicable)",
            "contact_email": "Email address to be provided to other labs when needing to communicate",
            "contact_phone": "Phone number to be provided to other labs when needing to communicate",
            "slack_webhook": "If provided, discordance and general communications can be posted to your Slack instance. Should look like https://hooks.slack.com/services/ABC/DEF/GHI",
            "mme_enabled": "Opt this lab into MatchMaker Exchange, a federated rare-disease "
                           "patient-matching network. Classifications of VUS and above that are "
                           "shared at '3rd Party Databases' level become candidate genes other "
                           "labs can match against, and a match results in a person-to-person "
                           "email to your Contact Email.",
        }
        for field_name, help_text in help_texts.items():
            if field := self.fields.get(field_name):
                field.help_text = help_text


class OrganizationForm(forms.ModelForm, ROFormMixin):
    class Meta:
        model = Organization
        fields = '__all__'
        read_only = ("name", "group_name", "active")
        widgets = {
            "name": TextInput(),
            "short_name": TextInput(),
            "group_name": TextInput(),
        }


class VCFForm(forms.ModelForm, ROFormMixin):
    class Meta:
        model = models.VCF
        fields = ['name', 'date', 'genome_build', 'user', 'project']
        read_only = ('date',)
        widgets = {'name': TextInput(),
                   'user': ModelSelect2(url='user_autocomplete',
                                        attrs={'data-placeholder': 'User...'})}

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if self.instance.genome_build:
            self.fields["genome_build"].disabled = True


class GroupPermissionForm(forms.Form):
    """ Displays and allows changing Guardian permissions for an object """
    read = forms.BooleanField(required=False)
    write = forms.BooleanField(required=False)

    def __init__(self, *args, **kwargs):
        self.group = kwargs.pop("group")
        obj = kwargs.pop("obj")

        self.obj = obj
        self.read_perm_name = DjangoPermission.perm(obj, DjangoPermission.READ)
        self.write_perm_name = DjangoPermission.perm(obj, DjangoPermission.WRITE)

        if self.group:
            kwargs['prefix'] = f"{self.group.name}_{self.obj.pk}"

        super().__init__(*args, **kwargs)
        self.set_checked()

    def set_checked(self):
        perms = shortcuts.get_perms(self.group, self.obj)
        read_checked = self.read_perm_name in perms
        write_checked = self.write_perm_name in perms

        self.set_field_checked('read', read_checked)
        self.set_field_checked('write', write_checked)

    def save(self):
        read = self.cleaned_data['read']
        write = self.cleaned_data['write']

        self.set_perm(self.read_perm_name, read, self.group, self.obj)
        self.set_perm(self.write_perm_name, write, self.group, self.obj)
        self.set_checked()

    @staticmethod
    def set_perm(perm, test, group_or_user, obj):
        if test:
            assign_perm(perm, group_or_user, obj)
        else:
            remove_perm(perm, group_or_user, obj)

    def set_field_checked(self, field, test):
        CHECKED = 'checked'
        attrs = self.fields[field].widget.attrs
        if test:
            attrs[CHECKED] = 'checked'
        elif attrs.get(CHECKED):
            del attrs[CHECKED]


class SettingsInitialGroupPermissionForm(forms.Form):
    """ Not done as a modelform as we always want to display all groups,
        and not make objects unless required """
    read = forms.BooleanField(required=False)
    write = forms.BooleanField(required=False)

    def __init__(self, *args, **kwargs):
        self.settings_override = kwargs.pop("settings_override")
        self.group = kwargs.pop("group")

        initial = kwargs.get("initial", {})
        self._original_read = initial.get("read")
        self._original_write = initial.get("write")

        kwargs['prefix'] = f"{self.settings_override.pk}_{self.group.name}"
        super().__init__(*args, **kwargs)

    def save(self):
        read = self.cleaned_data['read']
        write = self.cleaned_data['write']

        if read != self._original_read or write != self._original_write:
            defaults = {"read": read, "write": write}
            SettingsInitialGroupPermission.objects.update_or_create(settings=self.settings_override,
                                                                    group=self.group, defaults=defaults)


# Written by extraction matching (see ExtractionMatchMixin.apply_extraction_match) - shown, not edited
EXTRACTION_MATCH_FIELDS = ('extraction_reference', 'extraction_match_status',
                           'extraction_match_error', 'extraction_match_date')


def _label_unless_hidden(obj) -> str:
    return str(obj) if obj.user_can_view else no_access_label(obj)


def limit_sample_patient_choices(form, user):
    """ Sample patient/extraction choices are the ones the user can see (as the autocompletes offer),
        plus whatever the sample already links to - which stays selected, without its name, when the
        user can't see it """
    sample = form.instance
    for field_name, model, current_pk in [("patient", Patient, sample.patient_id),
                                          ("extraction", Extraction, sample.extraction_id)]:
        visible = Q(pk__in=model.filter_for_user(user).values("pk"))
        field = form.fields[field_name]
        field.queryset = model.objects.filter(visible | Q(pk=current_pk)).annotate(
            user_can_view=ExpressionWrapper(visible, output_field=BooleanField()))
        field.label_from_instance = _label_unless_hidden


class SampleForm(forms.ModelForm, ROFormMixin):
    genome_build = forms.CharField()  # From VCF.genome_build
    uploaded_by = forms.CharField()  # From VCF.user
    grid_sample_label = forms.CharField(help_text="Calculated from your current user settings. May be different in analysis due to analysis settings")

    class Meta:
        model = models.Sample
        exclude = ['vcf', 'has_genotype', 'import_status']
        read_only = ('genome_build', 'uploaded_by', 'vcf_sample_name', 'grid_sample_label') + EXTRACTION_MATCH_FIELDS
        widgets = {'vcf_sample_name': TextInput(),
                   'name': TextInput(),
                   'extraction_reference': TextInput(),
                   'extraction_match_error': TextInput(),
                   'patient': ModelSelect2(url='patient_autocomplete',
                                           attrs={'data-placeholder': 'Patient...'}),
                   'extraction': ModelSelect2(url='extraction_autocomplete',
                                              forward=['patient'],
                                              attrs={'data-placeholder': 'Extraction...'})}

    def __init__(self, *args, **kwargs):
        user = kwargs.pop("user")
        super().__init__(*args, **kwargs)
        self.order_fields(self._field_order())
        self.fields['genome_build'].initial = self.instance.vcf.genome_build
        self.fields['uploaded_by'].initial = self.instance.vcf.user
        self.fields['grid_sample_label'].initial = self._get_sample_label(user, self.instance)
        limit_sample_patient_choices(self, user)

    def _field_order(self) -> list[str]:
        """ Extraction matching goes last - it's system bookkeeping below the fields people edit """
        editable = [f for f in self.fields
                    if f not in EXTRACTION_MATCH_FIELDS and f != 'genome_build']
        return ["genome_build"] + editable + list(EXTRACTION_MATCH_FIELDS)

    @staticmethod
    def _get_sample_label(user, sample):
        user_settings = UserSettings.get_for_user(user)
        grid_sample_label_template = user_settings.grid_sample_label_template
        sample_formatter = Sample._get_sample_formatter_func(grid_sample_label_template, user)
        return sample_formatter(sample)

    def clean(self):
        cleaned_data = super().clean()
        extraction = cleaned_data.get('extraction')
        if extraction:
            patient = cleaned_data.get('patient')
            if patient is None:
                self.add_error('patient', "Patient must be supplied if extraction supplied")
            elif extraction.specimen.patient != patient:
                msg = "Extraction must be from supplied patient"
                self.add_error('extraction', msg)
                self.add_error('patient', msg)
        return cleaned_data


SampleFilesFormSet = inlineformset_factory(Sample,
                                           SampleFilePath,
                                           can_delete=True,
                                           fields=ALL_FIELDS,
                                           widgets={'label': TextInput(),
                                                    'file_path': TextInput()},
                                           extra=1)


class BaseUserDataPrefixFormSet(BaseInlineFormSet):
    """ A user's IGV path prefixes. The longest matching prefix is the one applied, so a prefix may sit inside
        another (/data and /data/bams) but not be listed twice """

    def clean(self):
        super().clean()
        directories = set()
        for form in self.forms:
            prefix = form.cleaned_data.get("prefix")
            if not prefix or self._should_delete_form(form):
                continue
            directory = prefix.rstrip(UserDataPrefix.PATH_SEPARATORS)
            if directory in directories:
                form.add_error("prefix", "This prefix is already listed - each can only have one replacement")
            directories.add(directory)


UserDataPrefixFormSet = inlineformset_factory(
    User, UserDataPrefix, formset=BaseUserDataPrefixFormSet, fields=("prefix", "replacement"),
    widgets={"prefix": TextInput(attrs={"class": "form-control", "placeholder": "eg /data/bams"}),
             "replacement": TextInput(attrs={"class": "form-control", "placeholder": "eg Z:\\bams"})},
    can_delete=True, extra=2, max_num=10)


class VCFSampleFilesPatternForm(forms.Form):
    """ Bulk create a file for each sample in a VCF, eg /data/%(vcf_sample_name)s.bam """
    pattern = forms.CharField(
        initial="/data/%(vcf_sample_name)s.bam",
        widget=TextInput(),
        help_text="Placeholders: " + ", ".join(f"%({k})s" for k in PATTERN_KEYS) + ". A literal '%' is written %%")
    file_type = forms.ChoiceField(choices=[(ft.value, ft.label) for ft in (SampleFileType.BAM, SampleFileType.CRAM)])
    label = forms.CharField(required=False, help_text="Applied to the files this save creates")

    def clean_pattern(self):
        pattern = self.cleaned_data["pattern"]
        try:
            validate_sample_file_path_pattern(pattern)
        except ValueError as e:
            raise ValidationError(str(e)) from e
        return pattern


class ProjectChoiceForm(forms.Form):
    project = forms.ModelChoiceField(queryset=Project.objects.all(),
                                     required=False,
                                     widget=ModelSelect2(url='project_autocomplete',
                                                         attrs={'data-placeholder': 'Project...'}))


class SampleChoiceForm(GenomeBuildAutocompleteForwardMixin, BaseDeclareForm):
    genome_build_fields = ["sample"]
    sample = forms.ModelChoiceField(queryset=Sample.objects.all(),
                                    required=False,
                                    widget=ModelSelect2(url='sample_autocomplete',
                                                        attrs={'data-placeholder': 'Sample...'}))


class SampleMultiForm(GenomeBuildAutocompleteForwardMixin, BaseDeclareForm):
    genome_build_fields = ["sample"]
    sample = forms.ModelMultipleChoiceField(queryset=Sample.objects.all(),
                                            required=False,
                                            widget=ModelSelect2Multiple(url='sample_autocomplete',
                                                                        attrs={'data-placeholder': 'Sample...'}))


class VariantTypesField(forms.MultipleChoiceField):
    """ The variant type checkboxes the All Variants and Effect node editors share: the All Variants grid's
        types (snpdb.variant_filters), one per type the deployment offers, filled when the form is built so
        a deployment without symbolic alts or gene-level variants offers fewer """

    def __init__(self, *, include_reference: bool = False, **kwargs):
        kwargs.setdefault("required", False)
        kwargs.setdefault("label", "Variant type")
        kwargs.setdefault("widget", forms.CheckboxSelectMultiple)
        super().__init__(choices=lambda: get_variant_type_choices(include_reference=include_reference), **kwargs)


class VariantsTypeMultipleChoiceForm(forms.Form):
    variants_type = forms.MultipleChoiceField(choices=VariantOrigin.choices, widget=forms.CheckboxSelectMultiple())


class VCFChoiceForm(GenomeBuildAutocompleteForwardMixin, BaseDeclareForm):
    genome_build_fields = ["vcf"]

    vcf = forms.ModelChoiceField(queryset=VCF.objects.all(),
                                 required=False,
                                 widget=ModelSelect2(url='vcf_autocomplete',
                                                     attrs={'data-placeholder': 'VCF...'}))


class BlankNullBooleanSelect(NullBooleanSelect):
    """
    Has "-" instead of "Unknown"
    """
    def __init__(self, attrs=None):
        super().__init__(attrs)
        tup = self.choices[0]
        self.choices[0] = (tup[0], "-")


class SettingsFormFeatures:
    """
    Calculates which features (as relevant to the settings override forms) are enabled.
    Probably should be its own independent named class as the fact that the features are referenced
    on the settings form are second to if they're enabled features or not.
    Alternatively could just get an instance of SettingsOverrideForm to see if igv_links_enabled but that seems like overkill
    """

    @cached_property
    def analysis_enabled(self) -> bool:
        return get_visible_url_names().get("analysis")

    @cached_property
    def analysis_horizontal_mode(self) -> bool:
        return self.analysis_enabled

    @cached_property
    def upload_enabled(self) -> bool:
        return self.analysis_enabled and get_visible_url_names().get("upload")

    @cached_property
    def igv_links_enabled(self) -> bool:
        return any((self.analysis_enabled, settings.VARIANT_DETAILS_SHOW_ANNOTATION, settings.VARIANT_DETAILS_SHOW_SAMPLES))

    @cached_property
    def discordance_enabled(self) -> bool:
        return settings.DISCORDANCE_ENABLED

    @cached_property
    def tips_enabled(self) -> bool:
        """ Any tip applies to this deployment (TIPS_ENABLED, and not all filtered out by URL/setting) """
        return bool(get_tips())

    @cached_property
    def reanalysis_new_annotation_enabled(self) -> bool:
        implemented_reanalysis_new_annotation = False  # Not yet
        return implemented_reanalysis_new_annotation and self.analysis_enabled

    @cached_property
    def cross_sample_classification_enabled(self) -> bool:
        implemented_cross_sample_classification = False  # Not yet
        return implemented_cross_sample_classification and get_visible_url_names().get("view_sample")

    @cached_property
    def classification_evidence_update_enabled(self) -> bool:
        implemented_classification_evidence_update = False  # Not yet
        return implemented_classification_evidence_update


@timed_cache()
def get_settings_form_features() -> SettingsFormFeatures:
    return SettingsFormFeatures()


class SettingsOverrideForm(BaseModelForm):
    """ Warning: This hides some fields (in _hide_unused_fields) so not all fields from model will exist """
    class Meta:
        model = models.SettingsOverride
        fields = "__all__"
        widgets = {
            "email_weekly_updates": BlankNullBooleanSelect(),
            "email_discordance_updates": BlankNullBooleanSelect(),
            "variant_link_in_analysis_opens_new_tab": BlankNullBooleanSelect(),
            "tool_tips": BlankNullBooleanSelect(),
            "node_debug_tab": BlankNullBooleanSelect(),
            "analysis_horizontal_mode": BlankNullBooleanSelect(),
            "analysis_node_zoom": OptionalRangeWidget(attrs={"min": ANALYSIS_NODE_ZOOM_MIN,
                                                             "max": ANALYSIS_NODE_ZOOM_MAX,
                                                             "step": ANALYSIS_NODE_ZOOM_STEP},
                                                      initial=100, value_suffix="%"),
            "import_messages": BlankNullBooleanSelect(),
            'default_sort_by_column': ModelSelect2(url='custom_column_autocomplete',
                                                  forward=['columns'],
                                                  attrs={'data-placeholder': 'Column...'}),
            'timezone': forms.Select(choices=[(None, "")] + [(tz, tz) for tz in settings.AVAILABLE_TZS], attrs={}),
            "allele_origin_exclude_filter": BlankNullBooleanSelect(),
            "grid_sample_label_template": TextInput(),
            "initially_show_zygosity_table": BlankNullBooleanSelect(),
            "variant_grid_two_line_rows": BlankNullBooleanSelect(),
        }
        labels = {
            "email_weekly_updates": "Email Regular Updates",
            "email_discordance_updates": "Email Discordance Updates",
            "variant_link_in_analysis_opens_new_tab": "Variant Link in Analysis Opens New Tab",
            "tool_tips": "Tooltips",
            "tag_config": "Tag Config",
            "node_debug_tab": "Node Debug Tab",
            "analysis_horizontal_mode": "Analysis Horizontal Mode",
            "analysis_node_zoom": "Analysis Node Zoom",
            "import_messages": "Import Messages",
            "default_sort_by_column": "Default Sort by Column",
            "igv_port": "IGV Port",
            "default_genome_build": "Default Genome Build",
            "default_allele_origin": "Default Allele Origin Filter",
            "default_lab": "Default Lab",
            "timezone": "TimeZone (for downloads)",
            "allele_origin_focus": "Allele Origin focus",
            "allele_origin_exclude_filter": "Allele Origin (filter by default)",
            "grid_sample_label_template": "Grid Sample Label Template",
            "initially_show_zygosity_table": "Initially Show Duo/Trio/Quad Zygosity Table",
            "variant_grid_two_line_rows": "Variant Grid Two Line Rows",
            "node_grid_auto_load_max_variants": "Node Grid Auto Load Max Variants",
        }

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields['columns'].queryset = CustomColumnsCollection.filter_public()
        self.fields['default_genome_build'].queryset = GenomeBuild.builds_with_annotation()
        self._hide_unused_fields()

    def clean_grid_sample_label_template(self):
        data = self.cleaned_data["grid_sample_label_template"]
        if data:
            try:
                self._validate_sample_formatter_func(data)
            except (ValueError, KeyError) as e:
                raise ValidationError(e) from e
        return data

    @staticmethod
    def _validate_sample_formatter_func(sample_label_template):
        """ Throws error if invalid """
        specimen = Specimen(pk=3, reference_id='refId', description='description')
        extraction = Extraction(pk=4, specimen=specimen)
        patient = Patient(pk=2, first_name='first_name', last_name='last_name',
                          patient_code='patient_code')
        sample = Sample(pk=1, vcf_sample_name="vcf_sample_name", name="sample", patient=patient, extraction=extraction)
        params = sample._get_sample_formatter_params()
        errors = []
        for i, t in enumerate(sample_label_template.split("||")):
            try:
                t % params
            except (ValueError, KeyError) as exception:
                errors.append(f"{i+1}: '{t}: {exception=}'")
        if errors:
            error_msg = '\n'.join(errors)
            raise ValueError(f"Sample formatter function failed: {error_msg}")

    def _hide_unused_fields(self):
        settings_config = get_settings_form_features()
        field_visibility = {
            # "email_weekly_updates": settings.DISCORDANCE_ENABLED, # this is also used for release note updates
            "email_discordance_updates": settings_config.discordance_enabled,
            "columns": settings_config.analysis_enabled,
            "default_sort_by_column": settings_config.analysis_enabled,
            "variant_link_in_analysis_opens_new_tab": settings_config.analysis_enabled,
            "tool_tips": settings_config.analysis_enabled,
            "node_debug_tab": settings_config.analysis_enabled,
            "analysis_horizontal_mode": settings_config.analysis_horizontal_mode,
            "analysis_node_zoom": settings_config.analysis_enabled,
            "tag_config": settings_config.analysis_enabled,
            "import_messages": settings_config.upload_enabled,
            "igv_port": settings_config.igv_links_enabled,
            "grid_sample_label_template": settings_config.analysis_enabled,
            "show_candidates_reanalysis_new_annotation": settings_config.reanalysis_new_annotation_enabled,
            "show_candidates_cross_sample_classification":  settings_config.cross_sample_classification_enabled,
            "show_candidates_classification_evidence_update": settings_config.classification_evidence_update_enabled,
            "initially_show_zygosity_table": settings_config.analysis_enabled,
            "variant_grid_two_line_rows": settings_config.analysis_enabled,
            "node_grid_auto_load_max_variants": settings_config.analysis_enabled,
            "show_tips": settings_config.tips_enabled,
        }

        for f, visible in field_visibility.items():
            if f in self.fields and not visible:
                del self.fields[f]


class OrganizationUserSettingsOverrideForm(SettingsOverrideForm):
    class Meta(SettingsOverrideForm.Meta):
        model = OrganizationUserSettingsOverride
        exclude = ['organization']


class LabUserSettingsOverrideForm(SettingsOverrideForm):
    class Meta(SettingsOverrideForm.Meta):
        model = LabUserSettingsOverride
        exclude = ['lab']


class UserSettingsOverrideForm(SettingsOverrideForm):
    # Personal preference - checkboxes rather than the JSONField's default textarea.
    loading_animations = forms.MultipleChoiceField(
        choices=GridLoadingAnimation.choices,
        widget=forms.CheckboxSelectMultiple(),
        required=False,
        label="Grid Loading Animations",
        help_text="DNA animations randomly shown while a node's variant grid loads.")

    class Meta(SettingsOverrideForm.Meta):
        model = UserSettingsOverride
        exclude = ['user', 'oauth_sub']

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Some model fields may have been hidden in _hide_unused_fields - so need to check if they exist
        user = self.instance.user
        if "columns" in self.fields:
            self.fields['columns'].queryset = models.CustomColumnsCollection.filter_for_user(user)
        self.fields['default_lab'].queryset = Lab.valid_labs_qs(user)

        if not get_settings_form_features().analysis_enabled:
            del self.fields['loading_animations']
        elif self.instance.loading_animations is None:
            # Not chosen yet - show the defaults ticked
            self.initial['loading_animations'] = list(DEFAULT_GRID_LOADING_ANIMATIONS)


class CreateCohortForm(BaseModelForm):

    class Meta:
        model = models.Cohort
        fields = ['name', "genome_build"]
        widgets = {'name': TextInput()}

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.fields['genome_build'].choices = GenomeBuild.get_choices()


class CohortPhenotypeForm(forms.ModelForm):
    """ The cohort's shared condition - matched to ontology terms on save, as a Patient's is """

    class Meta:
        model = models.Cohort
        fields = ['phenotype']
        widgets = {'phenotype': Textarea(attrs={'class': 'form-control'})}

    def __init__(self, *args, **kwargs):
        self.user = kwargs.pop("user")
        super().__init__(*args, **kwargs)

    def save(self, commit=True):
        cohort = super().save(commit=False)
        if commit:
            cohort.save(phenotype_approval_user=self.user)
        return cohort


class CohortForm(CohortPhenotypeForm):

    class Meta(CohortPhenotypeForm.Meta):
        model = models.Cohort
        fields = ['name', 'phenotype']
        widgets = {**CohortPhenotypeForm.Meta.widgets, 'name': TextInput()}


class CustomColumnsCollectionForm(forms.ModelForm):

    class Meta:
        model = models.CustomColumnsCollection
        exclude = ['user', 'version_id']
        widgets = {'name': TextInput()}

    def __init__(self, *args, **kwargs):
        self.user = kwargs.pop("user")
        super().__init__(*args, **kwargs)
        helper = FormHelperHelper.instance.horizontal
        self.helper = helper

        helper.layout = Layout(
            FieldWithButtons('name', Submit(name="Create", value="create", css_class="btn btn-primary"))
        )

    def save(self, commit=True):
        instance = super().save(commit=False)
        instance.user = self.user

        if commit:
            instance.save()

        return instance


class ManualVariantEntryForm(forms.Form):
    variants_text = forms.CharField(widget=forms.Textarea(attrs={'placeholder': 'Variants...'}), required=False)
    variants_file = forms.FileField(required=False, label="Or upload a text file",
                                    widget=forms.ClearableFileInput(attrs={"accept": ".txt,text/plain"}),
                                    help_text="One variant per line")
    genome_build = forms.ChoiceField(widget=forms.RadioSelect)
    create_as_sample = forms.BooleanField(required=False, label="Create as sample",
                                          widget=forms.CheckboxInput(attrs={'class': 'form-check-input'}),
                                          help_text="Import the variants as a VCF with one sample, to analyse them")
    sample_name = forms.CharField(required=False, max_length=200,
                                  widget=forms.TextInput(attrs={'placeholder': 'Sample name...'}))

    def __init__(self, *args, **kwargs):
        user = kwargs.pop("user")
        user_settings = UserSettings.get_for_user(user)
        initial = {"genome_build": user_settings.default_genome_build.pk}
        passed_initial = kwargs.get("initial", {})
        initial.update(passed_initial)  # overwrite
        kwargs["initial"] = initial
        super().__init__(*args, **kwargs)
        choices = GenomeBuild.get_choices()
        self.fields['genome_build'].choices = choices

    def clean(self):
        cleaned_data = super().clean()
        variants_text = cleaned_data.get("variants_text")
        if variants_file := cleaned_data.get("variants_file"):
            if variants_text:
                raise forms.ValidationError("Enter variants or upload a file, not both")
            try:
                variants_text = variants_file.read().decode("utf-8-sig")
            except UnicodeDecodeError as e:
                raise forms.ValidationError(f"'{variants_file.name}' is not a text file") from e
            cleaned_data["variants_text"] = variants_text

        if "variants_text" in cleaned_data and "variants_file" in cleaned_data:
            self._check_has_variants(variants_text)

        if cleaned_data.get("create_as_sample") and not cleaned_data.get("sample_name"):
            self.add_error("sample_name", "A sample needs a name")
        return cleaned_data

    @staticmethod
    def _check_has_variants(variants_text: str):
        """ Lines that aren't variants are reported against their entry, as long as something can be imported """
        entry_lines = ManualVariantEntry.get_entry_lines(variants_text)
        if not entry_lines:
            raise forms.ValidationError("Enter at least one variant")
        if all(entry_type == ManualVariantEntryType.UNKNOWN for _, _, entry_type in entry_lines):
            _, line, _ = entry_lines[0]
            if ambiguous_message := ManualVariantEntry.get_ambiguous_message(line):
                raise forms.ValidationError(ambiguous_message)
            msg = f"'{line}' does not match known patterns"
            if " " in line:
                msg += " (remember to only enter one variant per line)"
            raise forms.ValidationError(msg)


class UserCohortForm(forms.Form):
    cohort = forms.ModelChoiceField(queryset=Cohort.objects.all(),
                                    widget=ModelSelect2(url='cohort_autocomplete',
                                                        attrs={'data-placeholder': 'Cohort...'}))


def _tag_state_description(tag: Tag) -> str:
    """ Why a tag name is unavailable - a retired one still holds its name """
    if tag.active:
        return "already exists"
    if tag.merged_into_id:
        return f"was merged into '{tag.merged_into_id}'"
    return "was retired"


class CreateTagForm(forms.Form):
    tag = forms.CharField(widget=forms.TextInput(attrs={'placeholder': 'New Tag Name...'}), required=True)
    allele_origin_bucket = forms.ChoiceField(choices=TAG_ALLELE_ORIGIN_CHOICES, label="Allele origin",
                                             initial=AlleleOriginBucket.UNKNOWN, required=True)
    requires_classification = forms.BooleanField(label="Classify queue", required=False,
                                                 help_text="Tagged variants are listed as needing classification "
                                                           "on the sample and patient pages")

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)

        helper = FormHelperHelper.instance.horizontal
        helper.layout = Layout(
            FieldWithButtons('tag', Submit(name="Create", value="create", css_class="btn btn-primary")),
            Field('allele_origin_bucket'),
            Field('requires_classification'),
        )
        self.helper = helper

    def clean_tag(self):
        tag_name = self.cleaned_data['tag']
        if not tag_name.isalnum():
            raise ValidationError("Tag names must be alphanumeric (no spaces or special characters)")
        if existing := Tag.objects.filter(pk=tag_name).first():
            raise ValidationError(f"Tag '{tag_name}' {_tag_state_description(existing)}")
        if existing := get_case_collision(tag_name):
            raise ValidationError(f"Tag '{existing}' {_tag_state_description(existing)}, and only differs "
                                  f"by case. Use it, or ask an admin to merge the tags")
        return tag_name

    def save(self) -> Tag:
        return Tag.objects.create(pk=self.cleaned_data['tag'],
                                  allele_origin_bucket=self.cleaned_data['allele_origin_bucket'],
                                  requires_classification=self.cleaned_data['requires_classification'])


class UserSettingsGenomeBuildMixin:
    """ Mixin with ModelForm to have genome_build initialise from UserSettings """
    def __init__(self, *args, **kwargs):
        self.user = kwargs.pop("user")
        user_settings = UserSettings.get_for_user(self.user)
        initial = kwargs.get("initial", {})
        initial['genome_build'] = user_settings.default_genome_build
        kwargs["initial"] = initial
        super().__init__(*args, **kwargs)

        genome_builds_qs = GenomeBuild.builds_with_annotation()
        build_field = self.fields['genome_build']
        build_field.queryset = genome_builds_qs

        self.genome_build_hidden = False

        if genome_builds_qs.count() < 2:
            self.genome_build_hidden = True
            build_field.widget = HiddenInput()


class GenomicIntervalsCollectionForm(forms.ModelForm, ROFormMixin):
    class Meta:
        model = GenomicIntervalsCollection
        exclude = ['category', 'import_status']
        read_only = ('processed_file', 'processed_records', 'error_message')
        widgets = {'name': TextInput(),
                   'processed_file': TextInput(),
                   'user': ModelSelect2(url='user_autocomplete',
                                        attrs={'data-placeholder': 'User...'})}

    def save(self, commit=True):
        instance = super().save(commit=False)

        if commit:
            # Toggle REQUIRES_USER_INPUT if genome build set or not
            if instance.import_status == ImportStatus.REQUIRES_USER_INPUT:
                if instance.genome_build is not None:
                    instance.uploadedbed.process_bed_file_after_user_input()
            elif instance.import_status == ImportStatus.SUCCESS:
                if instance.genome_build is None:
                    instance.import_status = ImportStatus.REQUIRES_USER_INPUT
            instance.save()

        return instance


class UserLabChoiceForm(forms.Form):
    lab = forms.ModelChoiceField(
        required=True,
        queryset=Lab.objects.all(),
        widget=ModelSelect2(url='lab_autocomplete',
                            attrs={'data-placeholder': 'Lab...'}))

    def __init__(self, *args, **kwargs):
        user = kwargs.pop("user")
        default_lab = kwargs.pop("default_lab")
        super().__init__(*args, **kwargs)
        self.fields['lab'].queryset = Lab.valid_labs_qs(user)
        if default_lab:
            lab_field = self.fields['lab']
            lab_field.initial = default_lab
            # lab_field.choices = [(default_lab.pk, default_lab)]


class ApiTokenCreateForm(forms.Form):
    """ Expiry choices stop at settings.API_TOKEN_MAX_LIFETIME_DAYS, with "Never" only when that is None """
    EXPIRY_DAYS = (7, 30, 90, 180, 365)
    NEVER = 0

    name = forms.CharField(max_length=100, help_text="What the token is for, eg the script or machine that uses it")
    expiry_days = forms.TypedChoiceField(label="Expires", coerce=int)

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        max_days = settings.API_TOKEN_MAX_LIFETIME_DAYS
        choices = [(days, f"in {days} days") for days in self.EXPIRY_DAYS if max_days is None or days < max_days]
        if max_days is None:
            choices.append((self.NEVER, "Never"))
        else:
            choices.append((max_days, f"in {max_days} days"))
        self.fields["expiry_days"].choices = choices
        self.fields["expiry_days"].initial = choices[0][0]

    @property
    def expiry(self) -> Optional[timedelta]:
        if days := self.cleaned_data["expiry_days"]:
            return timedelta(days=days)
        return None
