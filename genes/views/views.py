from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from typing import Any, Optional

from django.conf import settings
from django.contrib import messages
from django.db.models.aggregates import Count
from django.http import Http404
from django.shortcuts import get_object_or_404, redirect, render
from django.urls import reverse
from django.utils import timezone
from django.utils.datastructures import OrderedSet
from django.views.decorators.cache import cache_page
from django.views.decorators.http import require_POST
from requests import RequestException
from rest_framework.exceptions import NotFound

from annotation.models.models_annotation_version import AnnotationVersion
from classification.views.exports import ClassificationExportFormatterCSV
from classification.views.exports.classification_export_filter import ClassificationFilter
from classification.views.exports.classification_export_formatter_csv import FormatDetailsCSV
from genes.enums import GeneSymbolAliasSource
from genes.forms import (
    GeneAnnotationReleaseGenomeBuildForm,
    GeneListForm,
    GeneSymbolForm,
    NamedCustomGeneListForm,
    PanelAppGeneListForm,
    UserGeneListForm,
)
from genes.gene_matching import GeneSymbolMatcher
from genes.gene_symbol_matching import GENE_NAME_EXAMPLES, explain_gene_names
from genes.gene_symbol_view_info import GeneSymbolViewInfo, VisitorGeneSymbolViewInfo
from genes.graphs.gene_list_chromosome_graph import GeneListChromosomeGraph
from genes.hgvs import HGVSMatcher
from genes.models import (
    CanonicalTranscriptCollection,
    CdotDataVersion,
    Gene,
    GeneList,
    GeneListCategory,
    GeneSymbol,
    GeneSymbolAlias,
    HGNCImport,
    NoTranscript,
    SampleGeneList,
    Transcript,
    TranscriptVersion,
    TranscriptVersionSequenceInfo,
)
from genes.panel_app import create_gene_list_from_panel_app
from genes.sample_gene_lists import get_sample_gene_list_cards
from genes.serializers import SampleGeneListSerializer
from genes.transcript_annotation_releases import get_transcript_annotation_releases
from library.constants import HOUR_SECS, WEEK_SECS
from library.django_utils import add_save_message, get_field_counts
from library.django_utils.shared_page_cache import shared_page_cache, visitor_page_cache
from library.django_utils.view_utils import public_fragment, public_page
from library.utils import LazyAttribute, full_class_name
from library.utils.text_utils import clean_string
from snpdb.genome_build_manager import GenomeBuildManager
from snpdb.graphs import graphcache
from snpdb.models import Sample
from snpdb.models.models_genome import GenomeBuild
from snpdb.models.models_user_settings import UserSettings
from variantgrid.perm_path import url_name_enabled
from variantopedia.page_metadata import gene_page_metadata


def genes(request, genome_build_name=None):
    genome_build = UserSettings.get_genome_build_or_default(request.user, genome_build_name)
    av = AnnotationVersion.latest(genome_build)
    gene_annotation_release = av.gene_annotation_version.gene_annotation_release

    gene_annotation_release_form = GeneAnnotationReleaseGenomeBuildForm(genome_build=genome_build,
                                                                        initial={'release': gene_annotation_release})

    context = {"genome_build": genome_build,
               "gene_symbol_form": GeneSymbolForm(),
               "gene_annotation_release_form": gene_annotation_release_form}
    return render(request, 'genes/genes.html', context)


@shared_page_cache(timeout=HOUR_SECS)  # transcripts arrive with cdot imports, which bump no version
def view_gene(request, gene_id):
    gene = get_object_or_404(Gene, pk=gene_id)
    if gene.is_legacy:
        # Fake genes have nothing to show beyond their symbol - send the user to the symbol page instead
        symbol = gene.identifier[len(Gene.FAKE_GENE_ID_PREFIX):]
        if not symbol:
            raise Http404(f"Legacy gene {gene_id} has no symbol")
        return redirect(get_object_or_404(GeneSymbol, pk=symbol))

    gene_versions_by_build = defaultdict(dict)

    versions = set()
    for gv in gene.geneversion_set.order_by("version"):
        genome_build_id = gv.genome_build.pk
        gene_versions_by_build[genome_build_id][gv.version] = gv
        versions.add(gv.version)

    gene_genome_build_ids = sorted(gene_versions_by_build.keys())
    gene_versions = []
    for version in sorted(versions):
        data = [version]
        for genome_build_id in gene_genome_build_ids:
            gv = gene_versions_by_build.get(genome_build_id, {}).get(version)
            data.append(gv)
        gene_versions.append(data)

    transcript_versions_by_id_and_build = defaultdict(lambda: defaultdict(OrderedSet))
    transcript_genome_build_ids = set()
    transcript_biotype = defaultdict(set)
    transcript_chroms = set()
    for tv in TranscriptVersion.objects.filter(gene_version__gene=gene).order_by("transcript_id", "version"):
        transcript_genome_build_ids.add(tv.genome_build_id)
        transcript_versions_by_id_and_build[tv.transcript_id][tv.genome_build_id].add(tv)
        transcript_biotype[tv.transcript_id].add(tv.biotype)
        transcript_chroms.update(tv.get_chromosomes())

    if len(transcript_chroms) > 1:
        other_chroms_msg = f"Gene has transcripts that maps to multiple chromosomes ({', '.join(transcript_chroms)})"
        messages.add_message(request, messages.WARNING, other_chroms_msg)

    transcript_genome_build_ids = sorted(transcript_genome_build_ids)
    transcript_versions = []  # ID, biotype, [[GRCh37 versions...], [GRCh38 versions]]
    has_biotype = False
    for transcript_id, biotype_set in transcript_biotype.items():
        biotype = ", ".join(sorted(b for b in biotype_set if b is not None))
        if biotype:
            has_biotype = True
        build_versions = []
        for genome_build_id in transcript_genome_build_ids:
            tv_set = transcript_versions_by_id_and_build[transcript_id].get(genome_build_id, [])
            build_versions.append(tv_set)
        transcript_versions.append([transcript_id, biotype, build_versions])

    context = {
        "gene": gene,
        "gene_genome_build_ids": gene_genome_build_ids,
        "gene_versions": gene_versions,
        "has_biotype": has_biotype,
        "transcript_versions": transcript_versions,
        "transcript_genome_build_ids": transcript_genome_build_ids,
    }
    return render(request, "genes/view_gene.html", context)



def export_classifications_gene_symbol(request, gene_symbol: str, genome_build_name: str):
    genome_build = GenomeBuild.get_from_fuzzy_string(genome_build_name)
    gene_symbol_info = GeneSymbolViewInfo(
        gene_symbol=get_object_or_404(GeneSymbol, pk=gene_symbol),
        desired_genome_build=genome_build,
        user=request.user
    )
    return ClassificationExportFormatterCSV(
        ClassificationFilter(
            request=request,
            user=request.user,
            genome_build=genome_build,
            file_prefix=f"classifications_{gene_symbol}",
            starting_query=gene_symbol_info.classifications
        ),
        FormatDetailsCSV()
    ).serve()


@public_page("gene")
@visitor_page_cache()
def view_gene_symbol(request, gene_symbol: str, genome_build_name: Optional[str] = None):
    gene_symbol_obj = get_object_or_404(GeneSymbol, pk=gene_symbol)
    genome_build = GenomeBuildManager.get_current_genome_build()
    logged_in = request.user.is_authenticated
    visitor_warnings = []  # messages are kept in a visitor's cookie
    if logged_in:
        view_info = GeneSymbolViewInfo(gene_symbol=gene_symbol_obj, desired_genome_build=genome_build,
                                       user=request.user)
        for warning in view_info.warnings():
            messages.add_message(request, messages.WARNING, warning)
    else:
        view_info = VisitorGeneSymbolViewInfo(gene_symbol_obj, genome_build)
        visitor_warnings = view_info.warnings()

    context = LazyAttribute.lazy_context(
        view_info,
        [
            "annotation_description",
            "consortium_genes_and_aliases",
            "citations_ids",
            "clinvar_gene_count",
            "dbnsfp_gene_annotation",
            "gene_symbol",
            "gene_external_urls",
            "gene_biotypes",
            "gene_constraint",
            "gene_description",
            "gene_in_gene_lists",
            "gene_location",
            "gene_summary",
            "genome_build",
            "has_classified_variants",
            "has_gene_coverage",
            "has_samples_in_other_builds",
            "hgnc",
            "panel_app_servers",
            "omim_and_hpo_for_gene",
            "has_variants",
            "ideogram_data",
            "show_classifications_hotspot_graph",
            "show_hotspot_graph",
            "unmatched_classifications",
            "unmatched_classifications_title"
        ]
    )
    context["logged_in"] = logged_in
    context["visitor_warnings"] = visitor_warnings
    context["show_wiki"] = settings.VIEW_GENE_WIKI and logged_in
    context["show_annotation"] = settings.VARIANT_DETAILS_SHOW_ANNOTATION
    context["gene_symbol_page_data"] = _gene_symbol_page_data(view_info)
    gene_name = view_info.hgnc.approved_name if view_info.hgnc else view_info.gene_description
    context["page_metadata"] = gene_page_metadata(gene_symbol_obj, genome_build, gene_name, view_info.gene_summary)

    return render(request, "genes/view_gene_symbol.html", context)


def _gene_symbol_page_data(view_info: GeneSymbolViewInfo) -> dict:
    """ The options for view_gene_symbol.js initViewGeneSymbol """
    gene_coverage_url = None
    if view_info.has_gene_coverage and url_name_enabled("gene_symbol_coverage_collection_graphs"):
        gene_coverage_url = reverse("gene_symbol_coverage_collection_graphs",
                                    kwargs={"genome_build_name": view_info.genome_build.name,
                                            "gene_symbol": view_info.gene_symbol.pk})
    return {
        "geneSymbol": view_info.gene_symbol.symbol,
        "genomeBuildName": view_info.genome_build.name,
        "quickLinksAllowList": settings.VARIANT_DETAILS_QUICK_LINKS_ALLOW_LIST,
        "quickLinksBlockList": settings.VARIANT_DETAILS_QUICK_LINKS_BLOCK_LIST,
        "showClassificationsHotspotGraph": view_info.show_classifications_hotspot_graph(),
        "showHotspotGraph": view_info.show_hotspot_graph(),
        "geneCoverageUrl": gene_coverage_url,
        "ideogram": view_info.ideogram_data,
    }


@dataclass(frozen=True)
class GenomeBuildGenes:
    genome_build: GenomeBuild
    genes: list[Gene]


@dataclass(frozen=True)
class TranscriptVersionDetails:
    tv: Optional[TranscriptVersion]
    version: int  # redundant to tv if provided
    genome_build: GenomeBuild  # redundant to tv if provided
    hgvs_method: Any


def _warnings_context(request, warnings: list[str]) -> dict:
    """ Messages are kept in a cookie, which would stop a visitor's page being cached, so theirs go in the page """
    logged_in = request.user.is_authenticated
    if logged_in:
        for warning in warnings:
            messages.add_message(request, messages.WARNING, warning)
    return {"logged_in": logged_in, "visitor_warnings": [] if logged_in else warnings}


@public_page("gene")
@visitor_page_cache()
def view_transcript(request, transcript_id):
    transcript = get_object_or_404(Transcript, pk=transcript_id)

    page_warnings = []
    gene_by_build: dict[GenomeBuild, set[Gene]] = defaultdict(set)
    transcripts_versions_by_build = defaultdict(dict)

    versions: set[int] = set()
    transcript_chroms = set()
    for tv in transcript.transcriptversion_set.order_by("version"):
        gene_by_build[tv.genome_build].add(tv.gene)
        version = tv.version or 0  # 0 = unknown
        transcripts_versions_by_build[tv.genome_build][version] = tv
        versions.add(version)
        transcript_chroms.update(tv.get_chromosomes())

    genome_builds = sorted(gene_by_build.keys())
    genome_build_genes = [GenomeBuildGenes(genome_build, sorted(gene_by_build.get(genome_build))) for genome_build in genome_builds]
    transcript_version_details: list[TranscriptVersionDetails] = []

    for version in sorted(versions):
        transcript_accession = f"{transcript}.{version}"
        for genome_build in genome_builds:
            tv = transcripts_versions_by_build.get(genome_build, {}).get(version)
            matcher = HGVSMatcher.instance(genome_build)
            hgvs_method = matcher.filter_best_transcripts_and_converter_type_by_accession(transcript_accession)

            transcript_version_details.append(
                TranscriptVersionDetails(
                    tv=tv,
                    genome_build=genome_build,
                    version=version,
                    hgvs_method=hgvs_method
                )
            )

    if len(transcript_chroms) > 1:
        other_chroms_msg = f"Transcript maps to multiple chromosomes ({', '.join(transcript_chroms)})"
        page_warnings.append(other_chroms_msg)

    annotation_releases = get_transcript_annotation_releases(transcript)
    builds_with_releases = {release.genome_build for release in annotation_releases}
    context = {
        **_warnings_context(request, page_warnings),
        "transcript": transcript,
        "genome_build_genes": genome_build_genes,
        "transcript_version_details": transcript_version_details,
        "annotation_releases": annotation_releases,
        "builds_without_releases": [gb for gb in genome_builds if gb not in builds_with_releases],
    }
    return render(request, "genes/view_transcript.html", context)


@public_page("gene")
@visitor_page_cache()
def view_transcript_version(request, transcript_id, version):
    transcript = Transcript.objects.filter(pk=transcript_id).first()
    if not transcript:
        return render(request, "genes/view_transcript.html", {'transcript_id': transcript_id,
                                                                     "logged_in": request.user.is_authenticated})

    accession = TranscriptVersion.get_accession(transcript_id, version)
    page_warnings = []
    tv_sequence_info = None
    no_transcript_message = ""
    if not transcript.is_cdot_fake:  # A cdot stand-in has no sequence to fetch (the template says why)
        try:
            # Call this before retrieving TranscriptVersions - as it will retrieve it and set alignment_gap
            # if lengths are different
            tv_sequence_info = TranscriptVersionSequenceInfo.get(accession)
        except (NoTranscript, RequestException) as e:
            no_transcript_message = str(e)

    tv_set = transcript.transcriptversion_set.filter(version=version)
    tv: TranscriptVersion = tv_set.first()
    data = transcript.transcriptversion_set.aggregate(Count("version", distinct=True))
    version_count = data["version__count"]

    context = {"accession": accession,
               "transcript": transcript,
               "tv_sequence_info": tv_sequence_info,
               "no_transcript_message": no_transcript_message,
               "version_count": version_count}

    poly_a_tail = 0
    if tv:
        transcript_versions_by_build = {}
        builds_missing_data = set()
        alignment_gap = False
        transcript_chroms = set()

        for tv in tv_set.order_by("genome_build__name"):
            if tv_sequence_info:
                poly_a_tail = max(poly_a_tail, tv.sequence_poly_a_tail)
            genome_build_id = tv.genome_build.pk
            alignment_gap |= tv.alignment_gap
            transcript_chroms.update(tv.get_chromosomes())
            transcript_versions_by_build[genome_build_id] = tv
            if not tv.has_valid_data:
                builds_missing_data.add(tv.genome_build)

        if len(transcript_chroms) > 1:
            other_chroms_msg = f"Transcript version maps to multiple chromosomes ({', '.join(transcript_chroms)})"
            page_warnings.append(other_chroms_msg)

        differences = []
        if builds_missing_data:
            builds = ', '.join([str(b) for b in builds_missing_data])
            msg = f"Transcripts in builds {builds} missing data, no difference comparison possible"
            page_warnings.append(msg)
        else:
            for a, b in combinations(transcript_versions_by_build.keys(), 2):
                t_a = transcript_versions_by_build[a]
                t_b = transcript_versions_by_build[b]
                diff = t_a.get_differences(t_b)
                if diff:
                    differences.append(((a, b), diff))

        cdot_qs = CdotDataVersion.objects.filter(genome_build__in=transcript_versions_by_build,
                                                 annotation_consortium=transcript.annotation_consortium)
        installed_cdot_by_build = dict(cdot_qs.values_list("genome_build_id", "cdot_version"))
        annotation_releases = [release for release in get_transcript_annotation_releases(transcript)
                               if release.transcript_version in transcript_versions_by_build.values()]
        context = {**context, **{"accession": accession,
                                 "transcript_versions_by_build": transcript_versions_by_build,
                                 "installed_cdot_by_build": installed_cdot_by_build,
                                 "annotation_releases": annotation_releases,
                                 "differences": differences,
                                 "alignment_gap": alignment_gap}}

    if tv_sequence_info:
        if poly_a_tail:
            sequence_length = f"{tv_sequence_info.length - poly_a_tail} (w/{poly_a_tail}bp polyA tail)"
        else:
            sequence_length = tv_sequence_info.length
        context["sequence_length"] = sequence_length
    context.update(_warnings_context(request, page_warnings))
    return render(request, "genes/view_transcript_version.html", context)


@public_page("gene")
@visitor_page_cache()
def view_transcript_accession(request, transcript_accession):
    """ When you don't know whether it has a version or not """

    transcript_id, version = TranscriptVersion.get_transcript_id_and_version(transcript_accession)
    if version:
        return view_transcript_version(request, transcript_id, version)
    return view_transcript(request, transcript_id)


@cache_page(WEEK_SECS)
def gene_symbol_info_tab(request, gene_symbol, tool_tips):
    """ Condensed info about gene symbol, loaded into variants page """

    # We pass tool tips and don't use user/build so that it can be globally cached
    tool_tips = tool_tips == "True"
    return _render_gene_symbol_info_tab(request, GeneSymbolViewInfo(
        gene_symbol=get_object_or_404(GeneSymbol, pk=gene_symbol),
        desired_genome_build=None,
        user=None,
        tool_tips=tool_tips), logged_in=True)


@public_fragment("variant")
@visitor_page_cache()
def public_gene_symbol_info_tab(request, gene_symbol):
    """ gene_symbol_info_tab for the variant page a visitor sees """
    return _render_gene_symbol_info_tab(request, VisitorGeneSymbolViewInfo(
        gene_symbol=get_object_or_404(GeneSymbol, pk=gene_symbol),
        desired_genome_build=None), logged_in=False)


def _render_gene_symbol_info_tab(request, view_info: GeneSymbolViewInfo, logged_in: bool):
    """ logged_in is passed in as gene_symbol_info_tab is shared between users, so must not read request.user """
    context = LazyAttribute.lazy_context(
        view_info,
        [
            "annotation_description",
            "gene_description",
            "gene_summary",
            "gene_symbol",
            "hgnc",
            "panel_app_servers",
        ]
    )
    context["logged_in"] = logged_in
    return render(request, 'genes/gene_symbol_info_tab.html', context=context)


def gene_symbol_matching(request):
    """ Reference page (#2637) for how a gene name a user writes becomes a gene: the rules of GeneSymbol.resolve_names
        shown over worked examples resolved against this database, a name the user typed (?name=), where the
        aliases come from, and where the rule is applied """
    typed_name = clean_string(request.GET.get("name", ""))
    names = [example_name for example_name, _why in GENE_NAME_EXAMPLES]
    if typed_name:
        names.append(typed_name)
    explanations = explain_gene_names(names)
    examples = [(explanations[example_name], why) for example_name, why in GENE_NAME_EXAMPLES]

    alias_source_counts = get_field_counts(GeneSymbolAlias.objects.all(), "source")
    alias_sources = [(GeneSymbolAliasSource(source).label, count)
                     for source, count in sorted(alias_source_counts.items(), key=lambda sc: -sc[1])]
    context = {
        "typed_name": typed_name,
        "typed": explanations.get(typed_name),
        "examples": examples,
        "alias_sources": alias_sources,
        "hgnc_import": HGNCImport.objects.order_by("-pk").first(),
        "gene_level_enabled": settings.VARIANT_GENE_LEVEL_ENABLED,
    }
    return render(request, "genes/gene_symbol_matching.html", context)


def gene_lists(request):
    action = request.POST.get("action")
    create_gene_list_form = NamedCustomGeneListForm(request.POST if action == "custom_text" else None,
                                                    username=request.user)
    panel_app_form = PanelAppGeneListForm(request.POST if action == "panel_app" else None, prefix="panel_app")
    if create_gene_list_form.is_bound and create_gene_list_form.is_valid():
        custom_text_gene_list = create_gene_list_form.save()
        return redirect(reverse('view_gene_list', kwargs={'gene_list_id': custom_text_gene_list.gene_list.pk}))

    if panel_app_form.is_bound and panel_app_form.is_valid():
        try:
            gene_list = create_gene_list_from_panel_app(panel_app_form.cleaned_data["panel_app_panel"],
                                                        panel_app_form.cleaned_data["min_confidence"], request.user)
            return redirect(gene_list)
        except (NotFound, RequestException) as e:
            panel_app_form.add_error(None, f"Could not retrieve panel from PanelApp: {e}")

    context = {
        "create_gene_list_form": create_gene_list_form,
        "panel_app_form": panel_app_form,
        "gene_list_form": UserGeneListForm(),
    }
    return render(request, 'genes/gene_lists.html', context=context)


def add_gene_list_unmatched_genes_message(request, gene_list, instructions=None):
    if unmatched_symbols := list(gene_list.unmatched_gene_symbols):
        if instructions:
            messages.add_message(request, messages.WARNING, instructions)

        for glg in unmatched_symbols:
            msg = f"Unmatched gene symbol: {glg.original_name}"
            messages.add_message(request, messages.WARNING, msg)


def view_gene_list(request, gene_list_id):
    gene_list = GeneList.get_for_user(request.user, gene_list_id, success_only=False)
    gl_form = GeneListForm(request.POST or None, user=request.user, instance=gene_list)
    if request.method == "POST":
        gene_list.check_can_write(request.user)
        valid = gl_form.is_valid()
        if valid:
            gene_list = gl_form.save()

        add_save_message(request, valid, "GeneList")

    add_gene_list_unmatched_genes_message(request, gene_list)

    # Unmatched symbols are shown by the name entered, so they can be removed by editing the text
    symbol_or_name = gene_list.genelistgenesymbol_set.values_list("gene_symbol_id", "original_name")
    gene_symbols = sorted({gene_symbol or original_name for gene_symbol, original_name in symbol_or_name})
    source = gene_list.get_source()
    if source and (panel_app_version := source.panel_app_version) and panel_app_version.has_newer_version:
        panel_app_panel = panel_app_version.panel_app_panel
        msg = (f"{panel_app_panel} is now v{panel_app_panel.current_version} - this list was "
               f"created from v{panel_app_version.version}")
        messages.add_message(request, messages.INFO, msg)
    context = {'gene_list': gene_list,
               'source': source,
               'modifications': source.modifications if source else gene_list.get_modifications(),
               'gene_list_form': gl_form,
               'gene_symbols_text': "\n".join(gene_symbols),
               'num_gene_symbols': len(gene_symbols),
               'has_write_permission': gene_list.can_write(request.user)}
    return render(request, 'genes/view_gene_list.html', context)


@require_POST
def set_gene_list_genes_from_text(request, gene_list_id):
    gene_list = GeneList.get_for_user(request.user, gene_list_id)
    gene_list.check_can_write(request.user)
    modification_info = f"Added manually by {request.user} on {timezone.now()}"
    added, removed = GeneSymbolMatcher().set_gene_list_gene_symbols_from_text(gene_list, request.POST["gene_text"],
                                                                              modification_info=modification_info,
                                                                              user=request.user)
    if added or removed:
        messages.add_message(request, messages.INFO, f"Added {len(added)}, removed {len(removed)} genes")
    else:
        messages.add_message(request, messages.INFO, "No changes to genes")
    return redirect(reverse('view_gene_list', kwargs={'gene_list_id': gene_list.pk}))


@require_POST
def copy_gene_list(request, gene_list_id):
    gene_list = GeneList.get_for_user(request.user, gene_list_id)
    copy = gene_list.copy_for_user(request.user)
    messages.add_message(request, messages.INFO, f"Copied from '{gene_list.name}'")
    return redirect(reverse('view_gene_list', kwargs={'gene_list_id': copy.pk}))


@require_POST
def create_gene_list_from_panel_app_latest(request, gene_list_id):
    """ A new list from the latest version of the panel gene_list was created from - gene_list is unchanged """
    gene_list = GeneList.get_for_user(request.user, gene_list_id)
    source = gene_list.get_source()
    if not (source and (panel_app_version := source.panel_app_version)):
        raise Http404(f"{gene_list} was not created from PanelApp")
    panel_app_panel = panel_app_version.panel_app_panel
    try:
        new_gene_list = create_gene_list_from_panel_app(panel_app_panel, panel_app_version.panel_app_confidence,
                                                        request.user)
    except (NotFound, RequestException) as e:
        messages.add_message(request, messages.ERROR, f"Could not retrieve panel from PanelApp: {e}")
        return redirect(gene_list)
    messages.add_message(request, messages.INFO, f"Created from latest version of {panel_app_panel}")
    return redirect(new_gene_list)


def view_canonical_transcript_collection(request, pk):
    canonical_transcript_collection = CanonicalTranscriptCollection.get_for_user(request.user, pk)

    summary = None
    qs = canonical_transcript_collection.genecoveragecanonicaltranscript_set.all()
    if qs.exists():
        summary = get_field_counts(qs, "gene_coverage_collection__qcgenecoverage__qc__sequencing_sample__enrichment_kit__name")

    is_system_default = pk == str(settings.GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID)
    context = {"canonical_transcript_collection": canonical_transcript_collection,
               "summary": summary,
               "is_system_default": is_system_default}
    return render(request, 'genes/view_canonical_transcript_collection.html', context)


def gene_grid(request, columns_from_url=None):
    # All the work is done in genes.templatetags.gene_grid_tags
    context = {"columns_from_url": columns_from_url}
    return render(request, 'genes/gene_grid.html', context)


def canonical_transcripts(request):

    default_ctc = None
    default_ctc_id = settings.GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID
    if default_ctc_id:
        try:
            default_ctc = CanonicalTranscriptCollection.objects.get(pk=default_ctc_id)
        except CanonicalTranscriptCollection.DoesNotExist:
            message = "Could not load CanonicalTranscriptCollection for " \
                "settings.GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID={default_ctc_id}"
            messages.add_message(request, messages.ERROR, message)
    else:
        message = "Setting 'GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID' not set."
        messages.add_message(request, messages.WARNING, message)

    context = {"default_ctc": default_ctc}
    return render(request, 'genes/canonical_transcripts.html', context)



def sample_gene_lists_tab(request, sample_id):
    sample = Sample.get_for_user(request.user, sample_id)
    has_write_permission = sample.can_write(request.user)

    # A user's GOI is a copy in the hidden sample category, so later edits to the list it came from don't change it
    action = request.POST.get("action")
    create_gene_list_form = NamedCustomGeneListForm(request.POST if action == "custom_text" else None,
                                                    username=request.user,
                                                    initial={"name": "Sample Gene List"})
    apply_gene_list_form = UserGeneListForm(request.POST if action == "apply" else None, prefix="apply")
    if request.method == "POST":
        sample.check_can_write(request.user)
        category = GeneListCategory.get_or_create_category(GeneListCategory.SAMPLE_GENE_LIST, hidden=True)
        gene_list = None
        if create_gene_list_form.is_bound and create_gene_list_form.is_valid():
            gene_list = create_gene_list_form.save().gene_list
            gene_list.category = category
            gene_list.save()
        elif apply_gene_list_form.is_bound and apply_gene_list_form.is_valid():
            source_gene_list = GeneList.get_for_user(request.user, apply_gene_list_form.cleaned_data["gene_list"].pk)
            gene_list = source_gene_list.copy_for_user(request.user, name=source_gene_list.name, category=category)
        if gene_list:
            SampleGeneList.objects.create(sample=sample, gene_list=gene_list)

    sample_gene_list_cards = get_sample_gene_list_cards(sample)
    sample_gene_lists_data = []
    gene_grid_arg_list = []
    for card in sample_gene_list_cards:
        sgl_serializer = SampleGeneListSerializer(card.sample_gene_list)
        sgl_serializer.context["request"] = request
        sample_gene_lists_data.append(sgl_serializer.data)
        gene_grid_arg_list.append(f"gene-list-{card.sample_gene_list.gene_list_id}")

    if gene_grid_arg_list:
        gene_grid_url = reverse("passed_gene_grid", kwargs={"columns_from_url": "/".join(gene_grid_arg_list)})
    else:
        gene_grid_url = None

    context = {"sample": sample,
               "has_write_permission": has_write_permission,
               "gene_grid_url": gene_grid_url,
               "create_gene_list_form": create_gene_list_form,
               "apply_gene_list_form": apply_gene_list_form,
               "sample_gene_list_cards": sample_gene_list_cards,
               "has_sample_qc_tab": bool(sample.sequencing_run) and url_name_enabled("view_sample_qc_tab"),
               "sample_gene_lists_data": sample_gene_lists_data}
    return render(request, 'genes/sample_gene_lists_tab.html', context)


def gene_wiki(request):
    return render(request, "genes/gene_wiki.html")


def gene_list_graphs_tab(request, gene_list_id):
    gene_list = GeneList.get_for_user(request.user, gene_list_id, success_only=False)
    context = {'gene_list': gene_list}
    return render(request, 'genes/gene_list_graphs_tab.html', context)


def gene_list_chromosome_graph(request, gene_list_id):
    GeneList.get_for_user(request.user, gene_list_id)  # permission check
    graph_class_name = full_class_name(GeneListChromosomeGraph)
    cached_graph = graphcache.async_graph(graph_class_name, gene_list_id)
    return redirect(cached_graph)
