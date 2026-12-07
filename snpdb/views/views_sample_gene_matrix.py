from collections import OrderedDict

from django.conf import settings
from django.contrib.auth.decorators import login_not_required
from django.contrib.auth.models import Group
from django.core.exceptions import ImproperlyConfigured, PermissionDenied
from django.shortcuts import render
from django.urls.base import reverse
from django.utils.html import format_html, format_html_join
from django.views.decorators.cache import cache_page
from django.views.decorators.vary import vary_on_cookie
from guardian.shortcuts import get_objects_for_group

from annotation.gene_count_variants import gene_count_classification_qs, gene_count_variant_queryset
from annotation.models.models_gene_counts import (
    GeneCountType,
    GeneValueCountCollection,
    SampleAnnotationVersionVariantSource,
)
from annotation.models.models_version import VariantAnnotationVersion
from genes.models import GeneList
from library.constants import HOUR_SECS
from library.guardian_utils import DjangoPermission
from library.utils import rgb_invert
from ontology.models import OntologyTerm
from patients.models import Patient
from snpdb.enums import ImportStatus
from snpdb.models import (
    GenomeBuild,
    Sample,
)


@login_not_required
def sample_gene_matrix(request, variant_annotation_version, samples, gene_list,
                       gene_count_type, highlight_gene_symbols=None):
    """ highlight_gene_symbols - put these genes 1st """
    # 19/07/18 - Plotly can't display a categorical color map. See: https://github.com/plotly/plotly.js/issues/1747
    # So just doing as HTML table

    if gene_list:
        genes = gene_list.get_genes(variant_annotation_version.gene_annotation_release)
        gene_symbols = set(gene_list.get_gene_names())
    else:
        # No gene list (used with variant classifications): take the genes of the counted variants
        genes = []
        gene_symbols = []
        qs = gene_count_variant_queryset(gene_count_type, variant_annotation_version)
        GS_PATH = "variantannotation__transcript_version__gene_version__gene_symbol"
        qs = qs.filter(**{GS_PATH + "__isnull": False})
        for gene, gene_symbol in qs.values_list("variantannotation__gene", GS_PATH).distinct():
            genes.append(gene)
            gene_symbols.append(gene_symbol)

    gene_values = list(gene_count_type.genevalue_set.all().order_by("id"))
    default_color = "#d9d9d9"
    default_text = ""
    empty_gene_value = list(filter(lambda x: x.use_as_empty_value, gene_values))
    if len(empty_gene_value) == 1:
        default_color = empty_gene_value[0].rgb

    phenotypes = ["Age", "HPO", "OMIM", "MONDO"]
    highlight_gene_labels = []
    other_gene_labels = []

    gene_links_lookup = OrderedDict()
    for gene_symbol in sorted(gene_symbols):
        gene_classes_list = ["gene-label", gene_symbol]

        highlight = highlight_gene_symbols and gene_symbol in highlight_gene_symbols
        if highlight:
            gene_classes_list.append("highlight-gene")
        gene_classes = ' '.join(gene_classes_list)

        if request.user.is_authenticated:  # Only display links to logged in users
            url = reverse('view_gene_symbol', kwargs={"gene_symbol": gene_symbol})
            gene_symbol_text = format_html('<a class="{}" href="{}">{}</a>', gene_classes, url, gene_symbol)
        else:
            gene_symbol_text = format_html("<span class='{}'>{}</span>", gene_classes, gene_symbol)

        if highlight:
            highlight_gene_labels.append(gene_symbol_text)
        else:
            other_gene_labels.append(gene_symbol_text)
        gene_links_lookup[gene_symbol] = gene_symbol_text

    matrix_rows = phenotypes + highlight_gene_labels + other_gene_labels
    phenotype_color = '#FFFFFF'

    sample_names = []
    used_sample_names = set()
    sample_cells = []  # Per sample: {row label: (text, color)}

    for i, sample in enumerate(samples):
        try:
            can_access = False
            if request.user.is_authenticated:  # Only display links to logged in users
                try:
                    Sample.get_for_user(request.user, sample.pk)  # Throws exception
                    can_access = True
                except (Sample.DoesNotExist, PermissionDenied):
                    pass

            source = SampleAnnotationVersionVariantSource.objects.get(sample=sample,
                                                                      variant_annotation_version=variant_annotation_version)

            gvcc = GeneValueCountCollection.objects.get(source=source,
                                                        gene_count_type=gene_count_type)
            gvc_qs = gvcc.genevaluecount_set.filter(gene__in=genes)

            sample_code = f"{i:03d}"
            if can_access:
                view_sample_url = reverse('view_sample', kwargs={'sample_id': sample.pk})
                sample_name = format_html('<a href="{}">{}</a>', view_sample_url, sample.name)
                if sample_name in used_sample_names:
                    sample_name = format_html('<a href="{}">{}</a>', view_sample_url, f"{sample.name}_{sample_code}")
            else:
                sample_name = "S" + sample_code

            sample_names.append(sample_name)
            used_sample_names.add(sample_name)

            cells = dict.fromkeys(matrix_rows, (default_text, default_color))
            for row in phenotypes:
                cells[row] = (default_text, phenotype_color)

            if sample.patient:
                try:
                    # Check you have Patient permissions
                    patient = Patient.get_for_user(request.user, sample.patient.pk)
                    specimen = sample.specimen
                    age = specimen.age_at_collection_date if specimen else None
                    cells["Age"] = (age or '', phenotype_color)

                    terms_dict = OntologyTerm.split_hpo_omim_mondo_as_dict(patient.get_ontology_term_ids())
                    for ontology_name, terms_qs in terms_dict.items():
                        ontology_text = format_html_join(" ", "<div title='{}'>{}</div>",
                                                         ((term, term.name) for term in terms_qs))
                        cells[ontology_name] = (ontology_text, phenotype_color)
                except PermissionDenied:
                    pass
                except Patient.DoesNotExist:
                    pass

            FIELDS = ["gene__geneversion__gene_symbol", "value__rgb", "value__show_counts", "count"]
            for gene_symbol, rgb, show_counts, count in gvc_qs.values_list(*FIELDS):
                gene_link = gene_links_lookup[gene_symbol]
                cells[gene_link] = (count if show_counts else default_text, rgb)
            sample_cells.append(cells)
        except (SampleAnnotationVersionVariantSource.DoesNotExist, GeneValueCountCollection.DoesNotExist):
            pass

    matrix = []
    for row in matrix_rows:
        row_cells = []
        for cells in sample_cells:
            text, color = cells[row]
            row_cells.append((text, f"color: {rgb_invert(color)}; background-color: {color};"))
        matrix.append((row, row_cells))

    context = {"sample_names": sample_names,
               "matrix": matrix,
               "gene_values": gene_values}
    return render(request, 'snpdb/patients/cohort_gene_counts_matrix.html', context)


@login_not_required
@cache_page(4 * HOUR_SECS)
def public_global_sample_gene_matrix(request):
    # No auth required - rendered w/o links etc
    return global_sample_gene_matrix(request)


@cache_page(HOUR_SECS)
@vary_on_cookie
def user_global_sample_gene_matrix(request):
    # global_sample_gene_matrix is rendered differently for external/logged in users
    # So keep as separate views so we can cache them
    return global_sample_gene_matrix(request)


def global_sample_gene_matrix(request):
    gene_count_type = GeneCountType.objects.get(pk=settings.PUBLIC_SAMPLE_GENE_MATRIX_TYPE)
    gene_list_id = settings.PUBLIC_SAMPLE_GENE_MATRIX_GENE_LIST_ID
    if gene_list_id:
        gene_list = GeneList.objects.get(pk=gene_list_id)
    else:
        gene_list = None
        if gene_count_type.uses_classifications is False:
            raise PermissionDenied("settings.PUBLIC_SAMPLE_GENE_MATRIX_GENE_LIST_ID must be set "
                                   "if GeneCountType.uses_classifications is False")

    if settings.PUBLIC_SAMPLE_GENE_MATRIX_SHOW_PRIVATE_SAMPLES:
        sample_qs = Sample.objects.filter(import_status=ImportStatus.SUCCESS)
    else:
        public = Group.objects.get(name='public')
        read_perm = DjangoPermission.perm(Sample, DjangoPermission.READ)
        sample_qs = get_objects_for_group(public, read_perm, Sample)

    if gene_count_type.uses_classifications:
        vc_qs = gene_count_classification_qs(gene_count_type)
        sample_qs = sample_qs.filter(classification__in=vc_qs)

    genome_build_name = settings.PUBLIC_SAMPLE_GENE_MATRIX_GENOME_BUILD
    if genome_build_name is None:
        try:
            genome_build = GenomeBuild.builds_with_annotation().get()
        except GenomeBuild.MultipleObjectsReturned:
            msg = "settings.PUBLIC_SAMPLE_GENE_MATRIX_GENOME_BUILD must be set when there are multiple genome builds"
            raise ImproperlyConfigured(msg)  # noqa: B904
    else:
        genome_build = GenomeBuild.get_name_or_alias(genome_build_name)

    samples_list = list(sample_qs.filter(vcf__genome_build=genome_build).order_by("name").distinct())
    variant_annotation_version = VariantAnnotationVersion.latest(genome_build)
    highlight_gene_symbols = settings.PUBLIC_SAMPLE_GENE_MATRIX_HIGHLIGHT_GENE_SYMBOLS

    return sample_gene_matrix(request, variant_annotation_version, samples_list, gene_list, gene_count_type,
                              highlight_gene_symbols=highlight_gene_symbols)
