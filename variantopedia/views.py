"""
Variantopedia pages: the dashboard, search, the All Variants page and the variant page. `view_variant` wraps
`variant_details_annotation_version` (the variant at one annotation version) in the site menu; its tabs - tags,
samples, nearby variants, gene coverage, annotation history - are views here, and `variant_grid_row_detail` is the
expanded row under any variant grid. A gene-level variant (fusion, copy number event, splice event) has a gene ID
rather than a locus, so the page and its IGV link resolve it through the `_get_gene_*` helpers.
"""
from collections import defaultdict
from datetime import timedelta
from typing import Optional
from urllib.parse import urlencode

from django.conf import settings
from django.contrib import messages
from django.contrib.auth.models import User
from django.core.exceptions import PermissionDenied
from django.db.utils import OperationalError
from django.forms import model_to_dict
from django.shortcuts import get_object_or_404, redirect, render, resolve_url
from django.urls import reverse
from django.utils.timezone import localtime

from analysis.models import VariantTag
from annotation.column_sources import anonymous_display_columns
from annotation.models import (
    AnnotationVersion,
    ClinVar,
    ClinVarRecordCollection,
    VariantAnnotation,
    VariantTranscriptAnnotation,
)
from annotation.transcripts_annotation_selections import VariantTranscriptSelections
from classification.models.classification import Classification, ClassificationModification
from classification.models.classification_grouping import ClassificationGrouping
from eventlog.middleware import add_view_event_args
from eventlog.models import create_event
from genes.gene_splice import SpliceEventVariant, get_splice_event_variant
from genes.models import (
    CanonicalTranscriptCollection,
    GeneCopyNumberEvent,
    GeneFusion,
    GeneSymbol,
)
from library.django_utils import get_field_counts
from library.django_utils.database_utils import pg_settings, query_was_cancelled
from library.django_utils.shared_page_cache import visitor_page_cache
from library.django_utils.view_utils import public_page
from library.genomics import format_bp
from library.git import Git
from library.log_utils import log_traceback
from seqauto.models import VCFFromSequencingRun, get_20x_gene_coverage
from seqauto.seqauto_stats import get_sample_enrichment_kits_df
from snpdb.forms import TagForm, UserSelectForm, get_settings_form_features
from snpdb.genome_build_manager import GenomeBuildManager
from snpdb.models import GenomeBuild, Sample, Tag, Variant, VariantGridColumn, get_igv_data
from snpdb.models.models_user_settings import UserSettings
from snpdb.search import search_data
from snpdb.serializers import VariantAlleleSerializer
from snpdb.utils import get_genome_build_or_404
from snpdb.variant_filters import (
    get_all_variants_filters,
    get_default_all_variants_filters,
    get_gene_symbol_alias_strs,
    get_variant_type_choices,
    resolve_gene_symbols,
)
from snpdb.variant_links import variant_link_info
from upload.models.models import ModifiedImportedVariant
from variantopedia import forms
from variantopedia.grids import (
    filter_unresolved_variant_tags,
    show_resolved_variant_tags,
    variant_tags_for_user,
)
from variantopedia.interesting_nearby import (
    get_method_summaries,
    get_nearby_qs,
    get_nearby_summaries,
)
from variantopedia.page_metadata import variant_page_metadata
from variantopedia.public_access import public_observations, withhold_annotation
from variantopedia.public_search import EXAMPLES, public_search
from variantopedia.variant_types import (
    get_display_examples,
    get_size_limits,
    get_unsupported,
    get_variant_type_rows,
)


def variants(request, genome_build_name=None):
    genome_build = UserSettings.get_genome_build_or_default(request.user, genome_build_name)
    initial_filters = get_all_variants_filters(request.user, genome_build)

    selected_gene_symbols = resolve_gene_symbols(initial_filters.get("gene_symbols"))
    # Aliases are traversed when querying, so tell the user which extra symbols that brought in
    gene_symbol_aliases = {}
    for gene_symbol in selected_gene_symbols:
        alias_symbol_strs = get_gene_symbol_alias_strs(gene_symbol)
        if extra_symbols := [s for s in alias_symbol_strs if s != gene_symbol.symbol]:
            gene_symbol_aliases[gene_symbol.symbol] = extra_symbols

    gene_symbol_form = forms.AllVariantsGeneSymbolForm(initial={"gene_symbols": selected_gene_symbols})
    # Searching with nothing selected falls back to this chromosome, rather than showing no rows
    default_contig_ids = get_default_all_variants_filters(genome_build)["contig_ids"]
    context = {
        "genome_build": genome_build,
        "standard_contigs": genome_build.standard_contigs,
        "variant_types": get_variant_type_choices(),
        "initial_filters": initial_filters,
        "default_contig_id": default_contig_ids[0] if default_contig_ids else None,
        "gene_symbol_form": gene_symbol_form,
        "gene_symbol_aliases": gene_symbol_aliases,
        "igv_data": get_igv_data(request.user, genome_build=genome_build),
    }
    return render(request, "variantopedia/variants.html", context)


def dashboard(request):
    sample_enrichment_kits_df = None
    latest_sequencing_vcfs = []
    if settings.SEQAUTO_ENABLED:
        NUM_SEQUENCING_PROJECTS = 5
        qs = VCFFromSequencingRun.objects.all().order_by("-sequencing_run__name")
        latest_sequencing_vcfs = qs[:NUM_SEQUENCING_PROJECTS]
        sample_enrichment_kits_df = get_sample_enrichment_kits_df()

    context = {'git': Git(settings.BASE_DIR),
               'sample_enrichment_kits_df': sample_enrichment_kits_df,
               "latest_sequencing_vcfs": latest_sequencing_vcfs,
               "show_tag_stats_graph": settings.VIEW_DASHBOARD_TAG_STATS_GRAPH}
    return render(request, "variantopedia/dashboard.html", context)


def variant_tag_detail(request, variant_id, tag):
    """ Loaded via tags grid on variant page """

    variant = get_object_or_404(Variant, pk=variant_id)
    tag = get_object_or_404(Tag, pk=tag)
    # Same taggings as the counts grid this expands from - the tag may sit on another build of the allele
    if not variant_tags_for_user(variant, request).filter(tag=tag).exists():
        raise PermissionDenied
    context = {
        "variant": variant,
        "tag": tag,
    }
    return render(request, "variantopedia/variant_tag_detail.html", context)


VARIANT_GRID_ROW_DETAIL_MAX_TRANSCRIPTS = 20
VARIANT_GRID_ROW_DETAIL_MAX_CLASSIFICATIONS = 10


def variant_grid_row_detail(request, variant_id: int, annotation_version_id: int):
    """ The expanded row under a variant grid row - identifiers for the grid's annotation version.
        @see variantGridRowDetail in grid.js """
    variant = get_object_or_404(Variant, pk=variant_id)
    annotation_version = get_object_or_404(AnnotationVersion, pk=annotation_version_id)
    vav = annotation_version.variant_annotation_version
    variant_annotation = VariantAnnotation.objects.filter(variant=variant, version=vav).first()
    transcript_annotations = VariantTranscriptAnnotation.objects.filter(variant=variant, version=vav) \
        .exclude(hgvs_c__isnull=True).order_by("hgvs_c").select_related("transcript_version")
    # The representative transcript first, then the rest by accession
    representative_transcript_version_id = variant_annotation.transcript_version_id if variant_annotation else None
    transcript_annotations = sorted(transcript_annotations[:VARIANT_GRID_ROW_DETAIL_MAX_TRANSCRIPTS],
                                    key=lambda ta: (ta.transcript_version_id != representative_transcript_version_id,
                                                    ta.hgvs_c))
    # The records behind the Classifications column's internal chips
    classifications = []
    if allele := variant.allele:
        cm_qs = ClassificationModification.latest_for_user(request.user) \
            .filter(classification__allele=allele) \
            .select_related("classification", "classification__lab").order_by("classification__pk")
        classifications = list(cm_qs[:VARIANT_GRID_ROW_DETAIL_MAX_CLASSIFICATIONS])

    # Structural variants span genes rather than sitting in one, so name what they hit - a short symbolic
    # variant is annotated as a small one, which doesn't record them
    overlapping_symbols = None
    if variant_annotation and variant_annotation.is_structural_variant_annotation:
        overlapping_symbols = variant_annotation.overlapping_symbols

    # What the Classifications column's ClinVar chips summarise
    clinvar = ClinVar.objects.filter(variant=variant, version=annotation_version.clinvar_version).first()

    context = {
        "variant": variant,
        "variant_annotation": variant_annotation,
        "transcript_annotations": transcript_annotations,
        "build_variants": variant.all_build_variants,
        "clingen_allele": variant.allele.clingen_allele if variant.allele else None,
        "classifications": classifications,
        "clinvar": clinvar,
        "overlapping_symbols": overlapping_symbols,
        "gene_fusion": _get_gene_fusion(variant),
        "gene_copy_number_event": _get_gene_copy_number_event(variant),
        "splice_event_variant": _get_splice_event_variant(variant),
        "genome_build": vav.genome_build,
    }
    return render(request, "variantopedia/variant_grid_row_detail.html", context)


def _get_gene_fusion(variant: Variant) -> Optional[GeneFusion]:
    """ A fusion's partners and direction - what a gene-level variant shows in place of the coordinate
        it formats as, so the one place every page shares. @see snpdb.gene_level_variants """
    if not variant.is_gene_level:
        return None
    return GeneFusion.objects.filter(variant=variant).select_related("anchor", "partner").first()


def _get_gene_copy_number_event(variant: Variant) -> Optional[GeneCopyNumberEvent]:
    """ The other kind of gene-level variant - the gene and which way it went """
    if not variant.is_gene_level:
        return None
    return GeneCopyNumberEvent.objects.filter(variant=variant).select_related("gene").first()


def _get_splice_event_variant(variant: Variant) -> Optional[SpliceEventVariant]:
    """ The third kind - the gene and the junction's label, which the alt carries rather than a row
        of its own (@see genes.gene_splice) """
    return get_splice_event_variant(variant)


def _get_gene_level_igv_locus(genome_build: GenomeBuild, gene_fusion: Optional[GeneFusion],
                              gene_copy_number_event: Optional[GeneCopyNumberEvent],
                              splice_event_variant: Optional[SpliceEventVariant]) -> Optional[str]:
    """ What the Quick Links IGV link opens for a gene-level variant, whose own locus is a gene ID
        on a fake contig rather than a coordinate (@see snpdb.gene_level_variants) """
    if gene_fusion:
        return gene_fusion.igv_locus
    if gene_copy_number_event:
        return gene_copy_number_event.igv_locus
    if splice_event_variant:
        return splice_event_variant.junction_locus(genome_build)
    return None


@public_page("variant")
@visitor_page_cache()
def view_variant(request, variant_id, genome_build_name=None):
    """ This is to open it with the normal menu around it (ie via search etc) """
    template = 'variantopedia/view_variant.html'

    variant = get_object_or_404(Variant, pk=variant_id)
    in_multiple_genome_builds = len(variant.genome_builds) > 1
    if genome_build_name:
        genome_build = get_genome_build_or_404(genome_build_name)
        if genome_build not in variant.genome_builds:
            return redirect(reverse('view_variant', kwargs={'variant_id': variant_id}))
    else:
        genome_build = variant.preferred_genome_build(UserSettings.get_genome_build_or_default(request.user))

    GenomeBuildManager.set_current_genome_build(genome_build)

    igv_data = get_igv_data(request.user, genome_build=genome_build) if request.user.is_authenticated else None
    extra_context = {"igv_data": igv_data,
                     "in_multiple_genome_builds": in_multiple_genome_builds,
                     "view_variant": True}

    annotation_version = AnnotationVersion.latest(genome_build)
    return variant_details_annotation_version(request, variant_id, annotation_version.pk,
                                              template=template, extra_context=extra_context)


def view_variant_annotation_history(request, variant_id):
    variant = get_object_or_404(Variant, pk=variant_id)

    annotation_versions = []
    variant_annotation_by_version = {}
    for va in variant.variantannotation_set.order_by("version"):
        annotation_versions.append((va.version.pk, str(va.version)))

        va_dict = model_to_dict(va, exclude=["id", "variant_id"])
        variant_annotation_by_version[va.version.pk] = va_dict

    context = {"variant": variant,
               "annotation_versions": annotation_versions,
               "annotation_by_version": variant_annotation_by_version}
    return render(request, "variantopedia/view_variant_annotation_history.html", context)


def variant_tags(request, genome_build_name=None):
    genome_build = UserSettings.get_genome_build_or_default(request.user, genome_build_name)
    # The counts and the grids below are one work list, so they hide resolved to-dos together
    tags_qs = filter_unresolved_variant_tags(VariantTag.objects.all(), request)
    variant_tags_qs = VariantTag.get_for_build(genome_build, tags_qs=tags_qs)
    tag_counts = sorted(get_field_counts(variant_tags_qs, "tag").items())
    month_ago = localtime() - timedelta(days=30)

    filter_user = None
    if (user_id := request.GET.get("user")) and user_id.isdigit():
        filter_user = User.objects.filter(pk=user_id).first()

    # The grids below show coordinates, so a tag needs a variant in this build to appear in them.
    # get_for_build is what they both start from, so ask it rather than re-deriving the rule - a tag
    # made in this build has its own variant and shows up before liftover assigns it an allele
    without_coordinate_qs = tags_qs.exclude(
        pk__in=variant_tags_qs.values_list("pk", flat=True))
    if filter_user:
        without_coordinate_qs = without_coordinate_qs.filter(user=filter_user)

    context = {"genome_build": genome_build,
               "tag_counts": tag_counts,
               "tag_events": sum(count for _, count in tag_counts),
               "tag_events_last_month": variant_tags_qs.filter(created__gte=month_ago).count(),
               "tags_without_build_coordinate": without_coordinate_qs.count(),
               # Tags to start the grids filtered on - variants must carry all of them
               "initial_tags": request.GET.getlist("tag"),
               # User to start the grids filtered on - @see user page tags card
               "filter_user": filter_user,
               "show_resolved_tags": show_resolved_variant_tags(request),
               "user_form": UserSelectForm()}
    return render(request, 'variantopedia/variant_tags.html', context)


def _visitor_search(request):
    form = forms.SearchForm(request.GET)
    search_string = form.cleaned_data["search"] if form.is_valid() else ""
    results = public_search(search_string)
    add_view_event_args(request, results=len(results.results))
    if results.single_exact_url:
        return redirect(results.single_exact_url)
    context = {
        "search": search_string,
        "results": results,
        "examples": EXAMPLES,
        "sign_in_url": f"{resolve_url(settings.LOGIN_URL)}?{urlencode({'next': request.get_full_path()})}",
    }
    return render(request, "variantopedia/public_search.html", context)


@public_page("search")
def search(request):
    if not request.user.is_authenticated:
        return _visitor_search(request)

    search_string = None

    if request.GET.get('classify') is not None:
        form = forms.SearchAndClassifyForm(request.GET)
    else:
        form = forms.SearchForm(request.GET)

    user_settings = UserSettings.get_for_user(request.user)

    preview_mode = False
    classify = False
    if form.is_valid() and form.cleaned_data['search']:
        search_string = form.cleaned_data['search']
        classify = form.cleaned_data.get('classify')
        if mode := form.cleaned_data.get('mode'):
            preview_mode = mode == "preview"

    # always perform a "search" so we can get told what kind of searches are enabled - every visible receiver
    # returns a response, and as no pattern matches "" those are unmatched responses listing the accepted inputs

    search_results = search_data(user=request.user, search_string=search_string, classify=classify)

    #results, _search_types, _search_errors = search_results.results, search_results.search_types, search_results.search_errors
    details = search_results.summary
    create_event(request.user, 'search', details=details)
    add_view_event_args(request, results=len(search_results.results))

    single_preferred_result = search_results.single_preferred_result()
    if not preview_mode and single_preferred_result:
        return redirect(single_preferred_result.preview.internal_url)

    # Attempt to give hints on why nothing was found
    # for search_error, genome_builds in search_results.search_errors.items():
    #     text = f"{search_error.search_type}: {search_error.error}"
    #     if genome_builds:
    #         genome_builds_str = ", ".join(gb.name for gb in sorted(genome_builds))
    #         text += f" ({genome_builds_str})"
    #     messages.add_message(request, search_error.log_level, text)
    #
    # epk_qs = ExternalPK.objects.values_list("external_type", flat=True)
    # external_codes = list(sorted(epk_qs.distinct()))

    context = {
        "user_settings": user_settings,
        "form": form,
        "classify": classify,
        "search": search_string,
        "search_results": search_results,
        "single_preferred_result": single_preferred_result
        # "external_codes": external_codes,
    }
    return render(request, "variantopedia/search.html", context)


def variant_types(request):
    context = {
        "groups": get_variant_type_rows(),
        "display_examples": get_display_examples(),
        "size_limits": get_size_limits(),
        "unsupported": get_unsupported(),
        "symbolic_alt_size": format_bp(settings.VARIANT_SYMBOLIC_ALT_SIZE),
        "structural_variant_min_size": format_bp(settings.ANNOTATION_STRUCTURAL_VARIANT_MIN_SIZE),
        "vep_sv_max_size": format_bp(settings.ANNOTATION_VEP_SV_MAX_SIZE) if settings.ANNOTATION_VEP_SV_MAX_SIZE else None,
        "annotsv_enabled": settings.ANNOTATION_ANNOTSV_ENABLED,
    }
    return render(request, "variantopedia/variant_types.html", context)


def variant_wiki(request, genome_build_name=None):
    genome_build = UserSettings.get_genome_build_or_default(request.user, genome_build_name)
    context = {
        "genome_build": genome_build,
    }
    return render(request, "variantopedia/variant_wiki.html", context)


def view_allele_from_variant(request, variant_id):
    variant = get_object_or_404(Variant, pk=variant_id)
    allele = variant.allele
    if allele and settings.PREFER_ALLELE_LINKS:
        return redirect(reverse('view_allele', kwargs={"allele_id": allele.id}))
    return redirect(reverse('view_variant', kwargs={"variant_id": variant_id}))


def get_genes_canonical_transcripts(variant, annotation_version):
    """ returns dict of list of (enrichment kit description, original_transcript) """

    vav = annotation_version.variant_annotation_version
    vst_anno = variant.varianttranscriptannotation_set.filter(version=vav)
    default_canonical_transcript_collection = CanonicalTranscriptCollection.get_default()

    genes_canonical_transcripts = defaultdict(list)
    for gene_symbol in GeneSymbol.objects.filter(pk__in=vst_anno.values_list("symbol")):
        for ct in gene_symbol.canonicaltranscript_set.filter(collection__enrichmentkit__isnull=False):
            for enrichment_kit in ct.collection.enrichmentkit_set.order_by("name", "version"):
                description = str(enrichment_kit)
                if ct.collection == default_canonical_transcript_collection:
                    description += " (default)"
                genes_canonical_transcripts[gene_symbol].append((description, ct.original_transcript))

    return dict(genes_canonical_transcripts)


def _get_modified_normalised_variants(variant: Variant) -> list[str]:
    old_variants_qs = variant.modifiedimportedvariant_set.filter(ModifiedImportedVariant.q_normalised())
    old_variants_qs = old_variants_qs.order_by("old_variant_formatted").distinct("old_variant_formatted")
    return [ModifiedImportedVariant.get_variant_coordinate_from_old_variant(ov).format_short()
            for ov in old_variants_qs.values_list("old_variant_formatted", flat=True)]


def variant_details_annotation_version(request, variant_id, annotation_version_id,
                                       template='variantopedia/variant_details.html',
                                       extra_context: dict = None):
    """ Main Variant Details page. A visitor without a login (#1360) gets the same template with only what
        variantopedia/public_access.py allows, and nothing that writes or calls out to another server """
    logged_in = request.user.is_authenticated
    variant = get_object_or_404(Variant, pk=variant_id)
    annotation_version = get_object_or_404(AnnotationVersion, pk=annotation_version_id)
    genome_build = annotation_version.genome_build
    latest_annotation_version = AnnotationVersion.latest(genome_build)
    variant_annotation = None
    vts = None
    genes_canonical_transcripts = None
    num_variant_annotation_versions = variant.variantannotation_set.count() if logged_in else 0
    user_settings = UserSettings.get_for_user(request.user) if logged_in else UserSettings.get_for()
    visitor_warnings = []  # messages are kept in a visitor's cookie

    def add_message(level: int, message: str):
        if logged_in:
            messages.add_message(request, level, message)
        else:
            visitor_warnings.append(message)

    if variant.can_have_annotation:
        try:
            vts = VariantTranscriptSelections(variant, genome_build, annotation_version,
                                              withhold=None if logged_in else withhold_annotation(genome_build))
            variant_annotation = vts.variant_annotation
            for w_msg in vts.warning_messages:
                add_message(messages.WARNING, w_msg)

            for e_msg in vts.error_messages:
                add_message(messages.ERROR, e_msg)

            if logged_in:
                genes_canonical_transcripts = get_genes_canonical_transcripts(variant, annotation_version)

        except Exception as e:
            log_traceback()
            details = f": {e!r}" if logged_in else ""
            add_message(messages.ERROR, f"Could not load this variant's annotation{details}")

    modified_normalised_variants = _get_modified_normalised_variants(variant) if logged_in else []

    variant_allele_data = None
    # We don't really handle very rare case with having multiple VariantAlleles for a variant
    variant_allele = variant.variantallele_set.filter(genome_build=genome_build).first()
    if not logged_in:
        if variant_allele:
            variant_allele_data = VariantAlleleSerializer.data_with_link_data(variant_allele)
        else:
            variant_allele_data = {"allele": None, "link_data": variant_link_info(variant, genome_build)}
    elif variant_allele:
        # If we require a ClinGen call (eg have Allele but no ClinGen, and settings say we can get it then don't
        # provide the data so we will do an async call)
        if not variant_allele.needs_clingen_call():
            variant_allele_data = VariantAlleleSerializer.data_with_link_data(variant_allele)
        ClinVarRecordCollection.set_allele_for_variants(variant_allele.allele)

    annotation_description = {}
    if user_settings.tool_tips:
        annotation_description = VariantGridColumn.get_column_descriptions()
        annotation_description["allele"] = "An Allele is genome build independent - ie GRCh37 and GRCh38 variants for" \
                                           " the same change are linked by an allele"
        annotation_description["gnomad"] = "<a href='https://gnomad.broadinstitute.org/'>gnomAD</a> is the world's largest population frequency database"
        annotation_description["mastermind"] = "Mastermind indexes medical literature for variants and genes, see <a href='https://www.genomenon.com/data'>Mastermind</a>"  # Used for no results
        annotation_description["mave_db"] = "<a href='https://www.mavedb.org/'>MaveDB</a> is a public repository for datasets from Multiplexed Assays of Variant Effect (MAVEs), such as those generated by deep mutational scanning or massively parallel reporter assay experiments."
        annotation_description["maxentscan"] = "<a href='http://hollywood.mit.edu/burgelab/maxent/Xmaxentscan_scoreseq.html'>MaxEntScan</a> scores for human 5 prime splice sites."
        annotation_description["spliceai"] = "Deep Learning splicing predictor - see <a href='https://www.sciencedirect.com/science/article/pii/S0092867418316295?via%3Dihub'>SpliceAI</a>"

    has_tags = logged_in and VariantTag.get_for_build(genome_build, variant_qs=variant.equivalent_variants).exists()
    has_classifications = False
    if allele := variant.allele:
        grouping_qs = ClassificationGrouping.objects.filter(allele_origin_grouping__allele=allele).exclude(classification_count=0)
        has_classifications = ClassificationGrouping.filter_for_user(request.user, grouping_qs).exists()
    gene_fusion = _get_gene_fusion(variant)
    gene_copy_number_event = _get_gene_copy_number_event(variant)
    splice_event_variant = _get_splice_event_variant(variant)
    splice_event = splice_event_variant.splice_event if splice_event_variant else None

    if variant_annotation and variant_annotation.hgvs_g:
        hgvs_g = variant_annotation.hgvs_g
    else:
        hgvs_g = VariantAnnotation.get_hgvs_g(variant)  # Calculate for reference variants
    hgvs_g_missing_reason = None if hgvs_g else VariantAnnotation.get_hgvs_g_missing_reason(variant)

    visible_fields = variant_annotation.visible_columns if variant_annotation else frozenset()
    if not logged_in:
        visible_fields &= anonymous_display_columns(genome_build)

    context = {
        "annotation_description": annotation_description,
        "annotation_version": annotation_version,
        "can_create_classification": logged_in and Classification.can_create_via_web_form(request.user),
        "variant_not_classifiable_reason": Classification.variant_not_classifiable_reason(variant),
        "genes_canonical_transcripts": genes_canonical_transcripts,
        "genome_build": genome_build,
        "has_classifications": has_classifications,
        "has_tags": has_tags,
        "show_resolved_tags": logged_in and show_resolved_variant_tags(request),
        "hgvs_g": hgvs_g,
        "hgvs_g_missing_reason": hgvs_g_missing_reason,
        "latest_annotation_version": latest_annotation_version,
        "logged_in": logged_in,
        "modified_normalised_variants": modified_normalised_variants,
        "num_variant_annotation_versions": num_variant_annotation_versions,
        "tag_form": TagForm(),
        "tool_tips": user_settings.tool_tips,
        "igv_links_enabled": logged_in and get_settings_form_features().igv_links_enabled,
        "public_observations": None if logged_in else public_observations(variant),
        "variant": variant,
        "variant_allele": variant_allele_data,
        "variant_annotation": variant_annotation,
        "gene_fusion": gene_fusion,
        "gene_copy_number_event": gene_copy_number_event,
        "splice_event_variant": splice_event_variant,
        "gene_level_igv_locus": _get_gene_level_igv_locus(genome_build, gene_fusion, gene_copy_number_event,
                                                          splice_event_variant),
        "splice_event_civic_url": splice_event.civic_url if splice_event else None,
        # Names the page and the analysis' variant details tab, which have no room for a transcript.
        # A splice event is called by its name ("AR-V7 splice variant"), not by a c.HGVS it has none of,
        # and a whole chromosome by its ISCN ("+21 GAIN")
        "variant_short_label": splice_event_variant.display if splice_event_variant else
            (variant_annotation.get_short_label() if variant_annotation else
             variant.whole_chromosome_label or hgvs_g or str(variant)),
        "variant_tag_stale_days": user_settings.tag_config.variant_tag_stale_days if user_settings.tag_config else None,
        "visible_fields": visible_fields,
        "visitor_warnings": visitor_warnings,
        "vts": vts,
    }
    if extra_context:
        context.update(extra_context)
    if context.get("view_variant"):  # the page, rather than the analysis' variant details tab
        context["page_metadata"] = variant_page_metadata(variant, annotation_version, context["variant_short_label"],
                                                         variant_annotation, hgvs_g)
    return render(request, template, context)


def variant_sample_information(request, variant_id, genome_build_name):
    """ Shell only - the samples grid, locus counts and multi-allelic list are drawn client side
        from the variant_sample_genotypes API, one request per variant """
    variant = get_object_or_404(Variant, pk=variant_id)
    get_genome_build_or_404(genome_build_name)  # Validate, builds we search come from the variants' contigs

    context = {
        "variant": variant,
        "variant_ids": [v.pk for v in variant.all_build_variants],
        "genome_builds": sorted(variant.all_genome_builds, key=lambda gb: gb.name),
        "has_samples_in_other_builds":
            Sample.objects.exclude(vcf__genome_build__in=variant.all_genome_builds).exists(),
    }
    return render(request, "variantopedia/variant_sample_information.html", context)


def gene_coverage(request, gene_symbol_id):
    gene_symbol = get_object_or_404(GeneSymbol, pk=gene_symbol_id)

    twenty_x_coverage_percent_counts = None
    if settings.SEQAUTO_ENABLED:
        twenty_x_coverage_percent_counts = []
        for min_coverage in [1, 50, 99, 100]:
            count = get_20x_gene_coverage(gene_symbol, min_coverage)
            twenty_x_coverage_percent_counts.append((min_coverage, count))

    context = {"gene_symbol": gene_symbol,
               "twenty_x_coverage_percent_counts": twenty_x_coverage_percent_counts}
    return render(request, "variantopedia/gene_coverage.html", context)


def nearby_variants_tab(request, variant_id, annotation_version_id):
    variant = get_object_or_404(Variant, pk=variant_id)
    annotation_version = get_object_or_404(AnnotationVersion, pk=annotation_version_id)
    distance: int = settings.VARIANT_DETAILS_NEARBY_RANGE
    context = {
        'variant': variant,
        "annotation_version": annotation_version,
        "distance": distance,
        "distance_str": str(distance)
    }
    max_variant_length = settings.VARIANT_DETAILS_NEARBY_MAX_VARIANT_LENGTH
    if max_variant_length and variant.length > max_variant_length:
        # It would only wait out the statement timeout (a whole chromosome, a large SV)
        context["max_variant_length"] = format_bp(max_variant_length)
        return render(request, "variantopedia/nearby_variants_tab.html", context)
    try:
        with pg_settings(statement_timeout=settings.VARIANT_DETAILS_NEARBY_STATEMENT_TIMEOUT_SECONDS * 1000):
            context.update(get_nearby_summaries(request.user, variant, annotation_version,
                                                distance=distance, clinical_significance=True))
    except OperationalError as e:
        if not query_was_cancelled(e):
            raise
        context["timed_out"] = True
    return render(request, "variantopedia/nearby_variants_tab.html", context)


def nearby_variants(request, variant_id, annotation_version_id):
    variant = get_object_or_404(Variant, pk=variant_id)
    annotation_version = get_object_or_404(AnnotationVersion, pk=annotation_version_id)

    variant_annotation_version = annotation_version.variant_annotation_version
    variant_annotation = variant.variantannotation_set.filter(version=variant_annotation_version).first()
    context = {
        "method_summaries": get_method_summaries(variant, annotation_version,
                                                 distance=settings.VARIANT_DETAILS_NEARBY_RANGE),
        "genome_build": annotation_version.genome_build,
        "variant": variant,
        "variant_annotation": variant_annotation
    }
    context.update(get_nearby_qs(variant, annotation_version))
    return render(request, "variantopedia/nearby_variants.html", context)
