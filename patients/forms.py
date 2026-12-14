from dal import forward
from django import forms
from django.forms.models import inlineformset_factory, modelformset_factory
from django.forms.widgets import Textarea, TextInput

from library.django_utils.autocomplete_utils import ModelSelect2
from library.guardian_utils import assign_permission_to_user_and_groups
from patients.enums import PatientRecordOriginType, PopulationGroup
from patients.models import (
    ExternalPK,
    Extraction,
    Patient,
    PatientModification,
    Specimen,
)
from uicore.widgets.date_widget import NativeDateInput


class PatientForm(forms.ModelForm):
    # Patient._deceased under a name templates can reach (they can't look up a leading underscore)
    MODEL_ATTRIBUTES = {"deceased": "_deceased"}

    population = forms.MultipleChoiceField(
        required=False,
        widget=forms.CheckboxSelectMultiple,
        choices=PopulationGroup.choices,
    )
    deceased = forms.NullBooleanField(required=False, help_text="For when the date of death is unknown")

    class Meta:
        model = Patient
        # patient_code first - the de-identified code we want people to enter and that's shown everywhere
        fields = ['patient_code', 'family_code', 'first_name', 'last_name',
                  'date_of_birth', 'date_of_death', 'deceased', 'sex',
                  'consanguineous', 'affected', 'phenotype']
        widgets = {'first_name': TextInput(attrs={'placeholder': 'First Name'}),
                   'last_name': TextInput(attrs={'placeholder': 'Last Name'}),
                   'family_code': TextInput(attrs={'placeholder': 'Family Code'}),
                   'patient_code': TextInput(attrs={'placeholder': 'Patient Code (de-identified)'}),
                   'date_of_birth': NativeDateInput(),
                   'date_of_death': NativeDateInput(),
                   'phenotype': Textarea(attrs={'class': 'form-control'})}

    def __init__(self, *args, **kwargs):
        self.user = kwargs.pop("user")
        instance = kwargs.get("instance")
        initial = kwargs.get("initial") or {}
        kwargs["initial"] = initial
        kwargs.setdefault('label_suffix', '')
        if instance and instance.pk:
            self.old_patient_data = instance.__dict__.copy()
            pop_set = instance.patientpopulation_set.all()
            initial["population"] = list(set(pop_set.values_list("population", flat=True)))
            initial["deceased"] = True if instance.date_of_death else instance._deceased
        else:
            self.old_patient_data = {}

        super().__init__(*args, **kwargs)

    def clean_patient_code(self):
        patient_code = self.cleaned_data["patient_code"]
        Patient.validate_patient_code_unused(self.user, patient_code, exclude_pk=self.instance.pk)
        return patient_code

    def clean(self):
        cleaned_data = super().clean()
        if cleaned_data.get("date_of_death") and cleaned_data.get("deceased") is False:
            self.add_error("deceased", "A patient with a date of death is deceased")
        return cleaned_data

    def create_patient_modification(self, description):
        PatientModification.objects.create(patient=self.instance,
                                           user=self.user,
                                           description=description,
                                           origin=PatientRecordOriginType.MANUAL_VG_GUI)

    def save(self, commit=True):
        patient = super().save(commit=False)
        # Patient keeps only one of the two - Patient.deceased already reads date_of_death
        patient._deceased = None if patient.date_of_death else self.cleaned_data["deceased"]
        if commit:
            created = patient.pk is None
            patient.save(phenotype_approval_user=self.user)
            if created:
                assign_permission_to_user_and_groups(self.user, patient)

            pop_set = patient.patientpopulation_set
            old_populations = set(pop_set.all().values_list("population", flat=True))

            changed = []
            for f in self.changed_data:
                attribute = self.MODEL_ATTRIBUTES.get(f, f)
                if attribute in self.old_patient_data:  # Only care about fields on the patient model
                    old_val = self.old_patient_data[attribute]
                    new_val = getattr(patient, attribute)
                    changed.append(f"{f}: '{old_val}' to '{new_val}'")

            if changed:
                description = "Changed: " + ', '.join(changed)
                self.create_patient_modification(description)

            new_populations = set(self.cleaned_data['population'])
            if new_populations != old_populations:
                added = new_populations - old_populations
                removed = old_populations - new_populations

                population_changes = "Population - "
                if added:
                    population_changes += "added: " + ",".join(added)
                    for population in added:
                        pop_set.create(population=population)

                if removed:
                    population_changes += " removed: " + ",".join(removed)
                    for population in removed:
                        pop_set.filter(population=population).delete()

                if self.old_patient_data:  # Don't save changes if newly created
                    self.create_patient_modification(population_changes)

        return patient


class PatientContactForm(forms.ModelForm):
    class Meta:
        model = Patient
        fields = ['street_address', 'suburb', 'postcode', 'telephone']
        widgets = {'street_address': TextInput(attrs={'placeholder': 'Number, Street'}),
                   'suburb': TextInput(attrs={'placeholder': 'Suburb'}),
                   'postcode': TextInput(attrs={'placeholder': 'Postcode'}),
                   'telephone': TextInput(attrs={'placeholder': 'Telephone'})}


class PatientSearchForm(forms.Form):
    patient = forms.ModelChoiceField(queryset=Patient.objects.all(),
                                     widget=ModelSelect2(url='patient_autocomplete',
                                                         attrs={'data-placeholder': 'Patient...'}))


class SpecimenReferenceForm(forms.ModelForm):
    """ Specimen.save stores reference_id in its canonical form, so the uniqueness check has to see that form
        too - otherwise a collapsed '2312345678' passes as new and the save collides with '23-123-45678' """

    def clean_reference_id(self):
        return Specimen.normalize_reference_id(self.cleaned_data['reference_id'])


# Tissue has no way to be created yet (#1747), so both editors here leave out a dropdown that
# could only ever be empty
PatientSpecimenFormSet = inlineformset_factory(Patient,
                                               Specimen,
                                               form=SpecimenReferenceForm,
                                               can_delete=True,
                                               exclude=['external_pk', 'tissue'],
                                               widgets={'name': TextInput(),
                                                        'description': TextInput(),
                                                        'reference_id': TextInput(),
                                                        'collected_by': TextInput(),
                                                        'collection_date': NativeDateInput(),
                                                        'received_date': NativeDateInput()},
                                               extra=1)


# The specimen/extraction pages edit the same fields as the patient tabs' formsets - the tabs stay the
# bulk editor, external_pk is the tracking system's identity so both show it read only beside the form
class SpecimenForm(SpecimenReferenceForm):
    """ Edits a specimen you already have in hand, so patient isn't a field - which is why the
        unique_together it takes part in is checked below """

    class Meta:
        model = Specimen
        fields = ['reference_id', 'description', 'collected_by', 'collection_date', 'received_date',
                  'tissue_status', '_age_at_collection_date']
        widgets = {'description': TextInput(),
                   'reference_id': TextInput(),
                   'collected_by': TextInput(),
                   'collection_date': NativeDateInput(),
                   'received_date': NativeDateInput()}

    def clean(self):
        cleaned_data = super().clean()
        # Django skips a unique_together whose fields the form leaves out, so a clash would otherwise
        # only surface as an IntegrityError
        if reference_id := cleaned_data.get('reference_id'):
            clash = Specimen.objects.filter(patient=self.instance.patient_id,
                                            reference_id=reference_id).exclude(pk=self.instance.pk)
            if clash.exists():
                self.add_error('reference_id', "This patient already has a specimen with this reference.")
        return cleaned_data


class ExtractionForm(forms.ModelForm):
    """ The specimen page and the extraction page both work on a specimen you already have in hand, so
        it isn't a field here - which is why the unique_together it takes part in is checked below """

    class Meta:
        model = Extraction
        fields = ['reference_id', 'nucleic_acid_source', 'extraction_date']
        widgets = {'reference_id': TextInput(),
                   'extraction_date': NativeDateInput()}

    def clean_reference_id(self):
        # Unnamed extractions are all distinct under Postgres (@see Extraction.Meta), so an empty box
        # means unnamed rather than named ""
        return Extraction.normalize_reference_id(self.cleaned_data['reference_id']) or None

    def clean(self):
        cleaned_data = super().clean()
        # Django skips a unique_together whose fields the form leaves out, so a clash would otherwise
        # only surface as an IntegrityError
        reference_id = cleaned_data.get('reference_id')
        # The patient tab's formset has specimen as a field, the specimen page has it on the instance
        specimen = cleaned_data.get('specimen') or self.instance.specimen_id
        if reference_id and specimen:
            clash = Extraction.objects.filter(specimen=specimen,
                                              reference_id=reference_id).exclude(pk=self.instance.pk)
            if clash.exists():
                self.add_error('reference_id', "This specimen already has an extraction with this reference.")
        return cleaned_data


def patient_extraction_formset_factory(patient):
    """ Not an inline formset as Extraction hangs off Specimen rather than Patient, so the patient is
        forwarded as a constant to narrow the specimen autocomplete. The view sets the queryset,
        which is what actually restricts what can be saved """
    specimen_widget = ModelSelect2(url='specimen_autocomplete',
                                   forward=(forward.Const(patient.pk, 'patient'),),
                                   attrs={'data-placeholder': 'Specimen...'})
    return modelformset_factory(Extraction,
                                form=ExtractionForm,
                                can_delete=True,
                                fields=['specimen', 'reference_id', 'nucleic_acid_source', 'extraction_date'],
                                widgets={'specimen': specimen_widget,
                                         'reference_id': TextInput(),
                                         'extraction_date': NativeDateInput()},
                                extra=1)


def external_pk_autocomplete_form_factory(external_type):
    class ExternalPKNameForm(forms.Form):
        external_pk = forms.ModelChoiceField(queryset=ExternalPK.objects.all(),
                                             widget=ModelSelect2(url='external_pk_autocomplete',
                                                                 attrs={'data-placeholder': f"{external_type}..."},
                                                                 forward=(forward.Const(external_type, 'external_type'),)))

    return ExternalPKNameForm()
