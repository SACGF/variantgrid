from dal import forward
from django import forms
from django.db.models import Q

from genes.models import GeneList
from library.django_utils.autocomplete_utils import ModelSelect2
from library.forms import ROFormMixin
from seqauto import models
from seqauto.enums import QCCompareType, QCGraphTypes2
from seqauto.models import EnrichmentKit, QCColumn, QCType, SequencingRun
from snpdb.forms import BaseDeclareForm
from snpdb.models import GenomeBuild


class QCCompareTypeForm(forms.Form):

    def __init__(self, *args, columns, compare_against=None, **kwargs):
        super().__init__(*args, **kwargs)
        column_choices = [(x, x) for x in columns]
        self.fields['column'].choices = column_choices
        if compare_against:
            filtered_choices = [(k, v) for k, v in QCCompareType.choices if k in compare_against]
            self.fields['compare_against'].choices = filtered_choices

    compare_against = forms.ChoiceField(choices=QCCompareType.choices)
    graph_type = forms.ChoiceField(choices=QCGraphTypes2.choices)
    column = forms.ChoiceField()


class SequencingRunForm(forms.ModelForm):

    class Meta:
        model = models.SequencingRun
        fields = ('bad', 'hidden')


class AlignmentFileForm(forms.ModelForm, ROFormMixin):
    class Meta:
        model = models.AlignmentFile
        fields = ('path', 'aligner')
        read_only = ('path', 'aligner')


class QCFileForm(forms.ModelForm, ROFormMixin):
    class Meta:
        model = models.QC
        fields = ('path', 'sequencing_sample', 'vcf_file')
        read_only = ('path', 'sequencing_sample', 'vcf_file')


class QCColumnForm(BaseDeclareForm):
    qc_type = forms.ModelChoiceField(queryset=QCType.objects.all(), label='QC type')
    qc_column = forms.ModelChoiceField(queryset=QCColumn.objects.all(),
                                       label='QC column',
                                       widget=ModelSelect2(url='qc_column_autocomplete',
                                                           forward=['qc_type'],
                                                           attrs={'data-placeholder': 'Column...'}))


class EnrichmentKitForm(forms.Form):
    """ Only returns non-obsolete kits """
    enrichment_kit = forms.ModelChoiceField(queryset=EnrichmentKit.objects.all(),
                                            widget=ModelSelect2(url='enrichment_kit_autocomplete',
                                                                attrs={'data-placeholder': 'Enrichment Kit...'}))


class AllEnrichmentKitForm(forms.Form):
    """ Also returns obsolete kits """
    enrichment_kit = forms.ModelChoiceField(queryset=EnrichmentKit.objects.all(),
                                            widget=ModelSelect2(url='enrichment_kit_autocomplete',
                                                                forward=(forward.Const(True, 'show_obsolete'),),
                                                                attrs={'data-placeholder': 'Enrichment Kit...'}))


class EnrichmentKitSettingsForm(forms.ModelForm):
    class Meta:
        model = EnrichmentKit
        fields = ("enrichment_kit_type", "manufacturer", "gene_list", "canonical_transcript_collection",
                  "min_coverage", "sample_variants_type", "obsolete")
        widgets = {"gene_list": ModelSelect2(url='gene_list_autocomplete',
                                             attrs={'data-placeholder': 'Gene List...'})}
        help_texts = {"min_coverage": "Leave blank for the server default",
                      "sample_variants_type": "Sets the variant origin of samples sequenced with this kit"}

    def __init__(self, *args, user, **kwargs):
        super().__init__(*args, **kwargs)
        readable = Q(pk__in=GeneList.filter_for_user(user).values("pk"))
        self.fields["gene_list"].queryset = GeneList.objects.filter(readable | Q(pk=self.instance.gene_list_id))


class GeneTableUploadForm(forms.Form):
    gene_table = forms.FileField(label="GeneTable",
                                 help_text="TSV with columns: #gene, ChosenTranscript, CanonicalTranscript, AllTranscripts")
    genome_build = forms.ModelChoiceField(queryset=GenomeBuild.builds_with_annotation())
    create_gene_list = forms.BooleanField(required=False, label="Set gene list",
                                          help_text="Also set the kit's gene list to the GeneTable's genes")


class AutocompleteSequencingRunForm(forms.Form):
    sequencing_run = forms.ModelChoiceField(queryset=SequencingRun.objects.all(),
                                            widget=ModelSelect2(url='sequencing_run_autocomplete',
                                                                attrs={'data-placeholder': 'SequencingRun...'}))
