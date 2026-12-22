from typing import Optional

import cdot
from django.conf import settings
from django.http.response import HttpResponse, HttpResponseBadRequest
from django.shortcuts import get_object_or_404, redirect, render
from django.views.decorators.http import require_POST

from annotation.annotation_versions import vav_diff_vs_kwargs
from annotation.clinvar_fetch_request import ClinVarFetchRequest
from annotation.enums import VariantAnnotationPipelineType
from annotation.manual_variant_entry import create_manual_variants
from annotation.models import (
    AnnotationVersion,
    VariantAnnotationVersion,
)
from annotation.models.models_annotation_run import AnnotationPipelineVersion
from annotation.models.models_gene_annotation import (
    DBNSFPGeneAnnotationVersion,
    HumanProteinAtlasAnnotation,
    HumanProteinAtlasAnnotationVersion,
)
from annotation.pathogenicity_predictions import COLOUR_BANDS, EFFECT_NODE_FILTERS, TOOLS
from annotation.pipelines import (
    get_pipeline,
    get_runner,
    vep_pipeline_types,
    versioned_pipeline_types,
)
from annotation.vep_annotation import (
    get_cached_vep_variant_annotation_version_kwargs,
    get_vep_command,
)
from annotation.vep_plugin_backfill import vep_mismatch_fix
from genes.enums import AnnotationConsortium, GeneSymbolAliasSource
from genes.models import (
    CdotDataVersion,
    GeneAnnotationImport,
    GeneListCategory,
    GeneSymbolAlias,
)
from library.django_utils import get_field_counts, require_superuser
from library.django_utils.shared_page_cache import shared_page_cache
from library.django_utils.view_utils import is_visitor, public_fragment
from ontology.enums import OntologyService
from ontology.models import OntologyImport, OntologyTerm, OntologyVersion
from snpdb.models import (
    VCF,
    GenomeBuild,
    SomalierConfig,
    VariantGridColumn,
)
from snpdb.models.models_cached_web_resource import CachedWebResource
from variantgrid.deployment_validation.somalier_check import verify_somalier_config


def get_build_contigs():
    # TODO: We know what build we have when we call this - so could only retrieve for that
    build_contigs = {}
    for genome_build in GenomeBuild.objects.all():
        contigs_list = list(genome_build.contigs.values_list("name", flat=True))
        # Only report build if contigs inserted
        if contigs_list:
            contigs = ', '.join(contigs_list)
            data = {"num_contigs": len(contigs_list),
                    "contigs": contigs}
            build_contigs[genome_build.name] = data
    return build_contigs


def _get_gene_and_transcript_stats(genome_build: GenomeBuild, annotation_consortium):
    """ Counted at cdot import - or here, the first time, on a deployment last imported before that """
    cdot_data_version = CdotDataVersion.objects.filter(genome_build=genome_build,
                                                       annotation_consortium=annotation_consortium).first()
    if cdot_data_version is None:
        transcript_stats = CdotDataVersion.count_transcript_stats(genome_build, annotation_consortium)
    else:
        if cdot_data_version.transcript_stats is None:
            cdot_data_version.update_transcript_stats()
        transcript_stats = cdot_data_version.transcript_stats

    genes_and_transcripts = {}
    if transcript_stats:
        transcripts_by_url = transcript_stats["import_sources"]
        import_sources = {}
        for import_source in GeneAnnotationImport.objects.filter(url__in=transcripts_by_url).order_by("created"):
            import_sources[import_source.url] = {"transcripts": transcripts_by_url[import_source.url],
                                                 "created": import_source.created}
        genes_and_transcripts = {"genes": transcript_stats["genes"],
                                 "transcripts": transcript_stats["transcripts"],
                                 "import_sources": import_sources,
                                 "latest_cdot": cdot_data_version and cdot_data_version.cdot_version}
    return genes_and_transcripts


def annotation_build_detail(request, genome_build_name):
    genome_build = GenomeBuild.get_name_or_alias(genome_build_name)
    build_contigs = get_build_contigs()

    annotation_details = {
        "contigs": build_contigs.get(genome_build.name),
        "annotation_consortium": genome_build.settings["annotation_consortium"],
    }

    expected_somalier_sites_name = None
    reference_ok = False
    try:
        annotation_details["reference_fasta"] = genome_build.reference_fasta
        reference_ok = True
    except Exception as e:
        annotation_details["reference_fasta_error"] = str(e)

    # Show the latest annotation version regardless of status (NEW while being built, or ACTIVE once
    # promoted) - otherwise on a working deployment (ACTIVE) av would be None and every install-instructions
    # block below would render as "not installed"
    latest_av_qs = AnnotationVersion.objects.filter(genome_build=genome_build).order_by("annotation_date")
    if av := latest_av_qs.last():
        annotation_details["latest"] = av

        sync_with_current_vep = False
        out_of_sync_with_current_vep = None
        if av.variant_annotation_version is None:
            out_of_sync_with_current_vep = "Not created"
        else:
            vav = av.variant_annotation_version
            try:
                vep_vav_kwargs = get_cached_vep_variant_annotation_version_kwargs(vav.genome_build)
                if diff := vav_diff_vs_kwargs(vav, vep_vav_kwargs):
                    out_of_sync_with_current_vep = f"Latest is out of sync with current VEP: {diff}"
                    annotation_details["vep_sync_fix"] = vep_mismatch_fix(vav, vep_vav_kwargs)
                else:
                    sync_with_current_vep = "In sync with current VEP"
            except Exception as e:
                out_of_sync_with_current_vep = f"Couldn't read the installed VEP's version: {e}"

        annotation_details["sync_with_current_vep"] = sync_with_current_vep
        annotation_details["out_of_sync_with_current_vep"] = out_of_sync_with_current_vep
        genes_and_transcripts = None
        try:
            genes_and_transcripts = _get_gene_and_transcript_stats(genome_build, genome_build.annotation_consortium)
            annotation_details["genes_and_transcripts"] = genes_and_transcripts

            annotation_consortia = dict(AnnotationConsortium.choices)
            other_consortia = set(annotation_consortia.keys()) - {genome_build.annotation_consortium}
            other_gene_annotation = {}
            for other_ac in other_consortia:
                annotation_consortium_display = annotation_consortia[other_ac]
                other_gene_annotation[annotation_consortium_display] = _get_gene_and_transcript_stats(genome_build,
                                                                                                      other_ac)
            annotation_details["other_consortia"] = other_gene_annotation
        except Exception:
            pass

        gene_annotation_release = None
        if av.variant_annotation_version:
            if gene_annotation_release := av.variant_annotation_version.gene_annotation_release:
                annotation_details["gene_annotation_release"] = {
                    "name": str(gene_annotation_release),
                    "gene_annotation_import": str(gene_annotation_release.gene_annotation_import),
                }

        if gene_annotation_counts := av.get_gene_annotation().count():
            annotation_details["gene_level_annotation"] = f"{gene_annotation_counts} gene annotations."

        clinvar_counts = av.get_clinvar().count()
        if clinvar_counts:
            annotation_details["clinvar"] = f"{clinvar_counts} ClinVar records"

        annotation_sub_components = [sync_with_current_vep, reference_ok,
                                     genes_and_transcripts, gene_annotation_release, clinvar_counts]
        if settings.ANNOTATION_GENE_ANNOTATION_VERSION_ENABLED:
            annotation_sub_components.append(gene_annotation_counts)

        if settings.SOMALIER.get("enabled"):
            somalier_cfg = SomalierConfig()
            try:
                expected_somalier_sites_name = somalier_cfg.get_sites_vcf_name(genome_build)
                vcf = somalier_cfg.get_sites_vcf(genome_build)
                annotation_details["somalier"] = f"Sites VCF: {vcf.name}"
                somalier = True
            except VCF.DoesNotExist:
                somalier = None
            annotation_sub_components.append(somalier)

        annotation_details["ok"] = all(annotation_sub_components)

    context = {
        "build_name": genome_build.name,
        "details": annotation_details,
        "cdot_version": cdot.__version__,
        "expected_somalier_sites_name": expected_somalier_sites_name,
    }
    return render(request, "annotation/annotation_build_detail.html", context)


def annotation(request):
    context = {
        "genome_build_list": GenomeBuild.builds_with_annotation(),
    }
    return render(request, "annotation/annotation.html", context)


def annotation_detail(request):
    # Set Variables to None for uninstalled components, the template will show installation instructions
    ensembl_biomart_transcript_genes = None
    diagnostic_gene_list = None

    gene_symbol_alias_counts = get_field_counts(GeneSymbolAlias.objects.all(), "source")
    if gene_symbol_alias_counts:
        gene_symbol_alias_counts = {GeneSymbolAliasSource(k).label: v for k, v in gene_symbol_alias_counts.items()}

    all_ontologies_accounted_for = True
    ontology_counts = []
    for service in [OntologyService.MONDO, OntologyService.OMIM, OntologyService.HPO, OntologyService.HGNC]:
        # don't report HGNC as it's just there as a stub for other items to relate to
        count = OntologyTerm.objects.filter(ontology_service=service).count()
        ontology_counts.append({"service": service, "count": count})

    ontology_relationship_counts = {}
    ontology_services = [OntologyService.MONDO, OntologyService.OMIM, OntologyService.HPO, OntologyService.HGNC]
    if ontology_version := OntologyVersion.latest(validate=False):
        otr_qs = ontology_version.get_ontology_term_relations()
        for first_index, first_service in enumerate(ontology_services):
            for second_service in ontology_services[first_index:]:
                join_count = otr_qs.filter(source_term__ontology_service=first_service,
                                           dest_term__ontology_service=second_service).count()
                if first_service != second_service:
                    reverse_count = otr_qs.filter(source_term__ontology_service=second_service,
                                                  dest_term__ontology_service=first_service).count()
                    join_count += reverse_count
                ontology_relationship_counts[f"{first_service}{second_service}"] = join_count
                ontology_relationship_counts[f"{second_service}{first_service}"] = join_count

    ontology_imports = []
    for context in ["mondo_file", "gencc_file", "hpo_file", "omim_file", "biomart_omim_aliases", "phenotype_to_genes"]:
        last_import = OntologyImport.objects.filter(context=context).order_by('-created').first()
        if not last_import and context != "omim_file":  # don't complain about omim_file not being imported as not available to environments without license
            all_ontologies_accounted_for = False
        ontology_imports.append({"context": context, "last_import": last_import})

    diagnostic = GeneListCategory.get_or_create_category(category_name='Diagnostic')
    diagnostic_gene_list_count = diagnostic.genelist_set.count()
    if diagnostic_gene_list_count:
        diagnostic_gene_list = f"{diagnostic_gene_list_count} diagnostic gene lists"

    hpa_version = HumanProteinAtlasAnnotationVersion.objects.order_by("-annotation_date").first()
    hpa_counts = HumanProteinAtlasAnnotation.objects.filter(version=hpa_version).count()

    if dbnsfp_gene_annotation := DBNSFPGeneAnnotationVersion.latest():
        num_records = dbnsfp_gene_annotation.dbnsfpgeneannotation_set.count()
        dbnsfp_gene_annotation = f"dbNSFP gene - version: {dbnsfp_gene_annotation.version}, {num_records} records"

    somalier = None
    if somalier_enabled := settings.SOMALIER.get("enabled"):
        somalier = verify_somalier_config()

    # These are empty/None if not set.
    annotations_ok = [all_ontologies_accounted_for,
                      hpa_counts > 0,
                      gene_symbol_alias_counts,
                      dbnsfp_gene_annotation]
    if somalier_enabled:
        annotations_ok.append(somalier)
    annotations_all_imported = all(annotations_ok)  # Any unset will show instructions header

    cached_web_resources = []
    disabled_cwr = settings.DISABLED_CACHED_WEB_RESOURCES
    for cwr_name in settings.ANNOTATION_CACHED_WEB_RESOURCES:
        cwr, _ = CachedWebResource.objects.get_or_create(name=cwr_name)
        cwr.disabled_url = disabled_cwr.get(cwr_name)
        cached_web_resources.append(cwr)

    context = {
        "annotations_all_imported": annotations_all_imported,
        "all_ontologies_accounted_for": all_ontologies_accounted_for,
        "ensembl_biomart_transcript_genes": ensembl_biomart_transcript_genes,
        "ontology_services": ontology_services,
        "ontology_counts": ontology_counts,
        "ontology_relationship_counts": ontology_relationship_counts,
        "ontology_imports": ontology_imports,
        "gene_symbol_alias_counts": gene_symbol_alias_counts,
        "diagnostic_gene_list": diagnostic_gene_list,
        "hpa_version": hpa_version,
        "hpa_counts": hpa_counts,
        "dbnsfp_gene_annotation": dbnsfp_gene_annotation,
        "num_annotation_columns": VariantGridColumn.objects.count(),
        "cached_web_resources": cached_web_resources,
        "somalier": somalier,
    }
    return render(request, "annotation/annotation_detail.html", context)


@require_POST
@require_superuser
def load_cached_web_resource(request, pk):
    """ Deletes it and creates a new one """
    cwr = get_object_or_404(CachedWebResource, pk=pk)
    cwr.delete()

    # this will call post_save signal handlers - which populate things appropriately
    CachedWebResource.objects.create(name=pk)
    return HttpResponse()


def view_cached_web_resource(request, pk):
    """ One CachedWebResource's status block on the annotation page, polled while it imports """
    cwr = get_object_or_404(CachedWebResource, pk=pk)
    cwr.disabled_url = settings.DISABLED_CACHED_WEB_RESOURCES.get(cwr.name)
    return render(request, "annotation/cached_web_resource.html", {"cwr": cwr})


@shared_page_cache()
def annotation_versions(request):
    anno_versions = {}
    for genome_build in GenomeBuild.builds_with_annotation():
        try:
            latest = AnnotationVersion.latest(genome_build, validate=False)
        except AnnotationVersion.DoesNotExist:
            latest = None
        qs = AnnotationVersion.objects.filter(genome_build=genome_build).order_by("-annotation_date")
        has_annotation = qs.exists()
        has_active = qs.filter(variant_annotation_version__status=VariantAnnotationVersion.Status.ACTIVE).exists()
        latest_vav = VariantAnnotationVersion.objects.filter(
            genome_build=genome_build,
            status=VariantAnnotationVersion.Status.ACTIVE,
        ).first()
        vep_commands = {}
        for pt in vep_pipeline_types():
            vep_command = get_vep_command("in.vcf", "out.vcf", genome_build,
                                          genome_build.annotation_consortium, pt,
                                          variant_annotation_version=latest_vav)
            vep_command = " ".join(vep_command).replace(" -", "\n")
            vep_commands[pt.value] = vep_command

        # #2849: the versioned pipelines (AnnotSV) have no VAV, so show their registered versions and command here
        pipeline_versions = []
        for pipeline_type in versioned_pipeline_types():
            runner = get_runner(pipeline_type)
            if not runner.supports_genome_build(genome_build):
                continue
            versions_qs = AnnotationPipelineVersion.objects.filter(
                pipeline_type=pipeline_type, genome_build=genome_build,
            ).order_by("-created")
            enabled = get_pipeline(pipeline_type).enabled
            if not (enabled or versions_qs.exists()):
                continue
            command = None
            if enabled and (command_args := runner.get_example_command(genome_build)):
                command = " ".join(command_args).replace(" -", "\n-")
            pipeline_versions.append({
                "label": VariantAnnotationPipelineType(pipeline_type).label,
                "slug": f"{genome_build.name}-{pipeline_type}",
                "enabled": enabled,
                "command": command,
                "versions": versions_qs,
            })

        anno_versions[genome_build.name] = (vep_commands, qs, latest, has_annotation, has_active, pipeline_versions)

    context = {
        "annotation_versions": anno_versions,
        "pipeline_types": VariantAnnotationPipelineType,
    }
    return render(request, "annotation/annotation_versions.html", context)


def view_pathogenicity_thresholds(request):
    """ Reference page for every cutoff that colours a number on the variant details page: the
    ClinGen-calibrated PP3/BP4 raw-score cutoffs DamageNode also filters on (TOOLS) with the Effect node's rules
    over categorical or uncalibrated annotations (EFFECT_NODE_FILTERS) in the same table, the rankscore bands,
    and the conservation / splicing / amino acid bands (COLOUR_BANDS). Each source links to its numbered
    reference at the foot of the page, which links out to the paper. """
    # One reference per paper (keyed by URL, so a paper cited with different detail text appears once),
    # numbered in the order the page first cites it
    references: dict[str, tuple[str, str, str]] = {}

    def reference_anchor(source_detail: str, source_url: str) -> Optional[str]:
        if not source_detail:
            return None
        key = source_url or source_detail
        if key not in references:
            references[key] = (f"ref-{len(references) + 1}", source_detail, source_url)
        return references[key][0]

    tools = [(t, reference_anchor(t.source_detail, t.source_url)) for t in TOOLS if t.raw_field]
    effect_node_filters = [
        (f, reference_anchor(f.source_detail, f.source_url),
         [(source, reference_anchor(detail, url)) for source, detail, url in f.references])
        for f in EFFECT_NODE_FILTERS
    ]
    colour_bands = [(b, reference_anchor(b.source_detail, b.source_url)) for b in COLOUR_BANDS]
    rankscore_tools = [t for t in TOOLS if t.rankscore_field]
    for t in rankscore_tools:
        reference_anchor(t.source_detail, t.source_url)
    context = {
        "tools": tools,
        "rankscore_tools": rankscore_tools,
        "colour_bands": colour_bands,
        "effect_node_filters": effect_node_filters,
        "max_benign_rankscore": settings.ANNOTATION_MAX_BENIGN_RANKSCORE,
        "min_pathogenic_rankscore": settings.ANNOTATION_MIN_PATHOGENIC_RANKSCORE,
        "references": references.values(),
    }
    return render(request, "annotation/view_pathogenicity_thresholds.html", context)


def view_annotation_version_details(request, annotation_version_id):
    annotation_version = get_object_or_404(AnnotationVersion, pk=annotation_version_id)

    context = {"annotation_version": annotation_version}
    return render(request, "annotation/view_annotation_version_details.html", context)


@require_POST
def create_manual_variant_entry_from_text(request, genome_build_name, variants_text):
    """ Search offers to create a variant it didn't find, as a form posting here """
    genome_build = GenomeBuild.get_name_or_alias(genome_build_name)
    variants_text = variants_text.strip()
    if "\n" in variants_text:
        return HttpResponseBadRequest("Only one variant can be created from search")

    mvec = create_manual_variants(request.user, genome_build, variants_text)
    return redirect('watch_manual_variant_entry', pk=mvec.pk)


@public_fragment("variant")
def view_clinvar_records_detail(request, clinvar_variation_id: int, min_stars: int):
    clinvar_record_collection = ClinVarFetchRequest(
        clinvar_variation_id=clinvar_variation_id,
    ).fetch()
    return render(request, "annotation/clinvar_records_detail.html", {
        "clinvar_record_collection": clinvar_record_collection,
        "records": clinvar_record_collection.records_with_min_stars(min_stars),
        "visitor": is_visitor(request),
    })
