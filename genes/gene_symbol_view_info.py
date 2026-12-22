import operator
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from datetime import timedelta
from functools import cached_property, reduce
from typing import Optional, Union

from django.conf import settings
from django.db.models import Exists, F, OuterRef, QuerySet, Sum
from django.db.models.query_utils import Q
from django.urls import reverse
from django.utils import timezone
from django.utils.http import urlencode

from analysis.models import VariantTag
from annotation.models import Citation, ClinVarGeneCount, ClinVarVersion
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.models.models_gene_annotation import (
    DBNSFPGeneAnnotation,
    DBNSFPGeneAnnotationVersion,
)
from annotation.source_terms import DBNSFP, OMIM
from classification.models import ClassificationModification
from classification.models.classification_utils import classification_gene_symbol_filter
from genes.enums import AnnotationConsortium
from genes.models import (
    HGNC,
    Gene,
    GeneCoverage,
    GeneCoverageCanonicalTranscript,
    GeneList,
    GeneSymbol,
    GeneVersion,
    GnomADGeneConstraint,
    PanelAppServer,
    TranscriptVersion,
)
from library.utils import defaultdict_to_dict
from ontology.enums import OntologyService
from ontology.models import OntologySnake, OntologyTerm
from snpdb.models import Sample, VariantGridColumn, VariantZygosityCountCollection
from snpdb.models.models_genome import Contig, Cytoband, GenomeBuild
from snpdb.models.models_user_settings import UserSettings
from snpdb.serializers import ContigSerializer, CytobandSerializer
from snpdb.variant_queries import get_has_classifications_q, get_variant_queryset_for_gene_symbol
from variantopedia.public_access import public_gene_variants


def _get_omim_and_hpo_for_gene_symbol(gene_symbol: GeneSymbol) -> list[tuple[OntologyTerm, list[OntologyTerm]]]:
    omim_and_hpo_for_gene = []
    # max_depth = 0 for direct links only
    for omim in OntologySnake.terms_for_gene_symbol(gene_symbol, OntologyService.OMIM, max_depth=0).leafs():
        hpo_list = OntologySnake.snake_from(omim, OntologyService.HPO, max_depth=0).leafs()
        omim_and_hpo_for_gene.append((omim, hpo_list))

    return omim_and_hpo_for_gene


@dataclass(frozen=True)
class HasVariants:
    has_tagged_variants: bool
    has_observed_variants: bool
    has_classified_variants: bool
    has_clinvar_variants: bool

    @property
    def has_internal_variants(self) -> bool:
        return self.has_tagged_variants or self.has_observed_variants or self.has_classified_variants

    @property
    def has_variants(self) -> bool:
        return self.has_internal_variants or self.has_clinvar_variants

    def __bool__(self):
        return self.has_variants


@dataclass
class GeneLocation:
    """ Where a symbol's transcripts are in one build: start/end 1-based inclusive """
    genome_build: GenomeBuild
    contig: Contig
    start: int
    end: int
    contig_cytobands: list[Cytoband]  # the file's bands, in position order

    @cached_property
    def cytobands(self) -> list[Cytoband]:
        """ The bands the transcripts overlap """
        return [c for c in self.contig_cytobands if c.start <= self.end and c.end >= self.start]

    @property
    def band(self) -> Optional[str]:
        """ eg 'q21.1-q21.2' """
        return Cytoband.get_band_range_name(self.cytobands)

    @property
    def cytoband_label(self) -> Optional[str]:
        """ eg '1q21.1-q21.2' """
        if band := self.band:
            return f"{self.contig.name}{band}"
        return None

    @property
    def coordinates_label(self) -> str:
        return f"{self.contig.ucsc_name or self.contig.name}:{self.start:,}-{self.end:,}"

    @property
    def contig_url(self) -> str:
        url = reverse("view_contig", kwargs={"contig_accession": self.contig.refseq_accession})
        if band := self.band:
            url += "?" + urlencode({"band": band})
        return url

    def ideogram_data(self) -> dict:
        """ For view_gene_symbol.js - the gene's contig and all its file bands """
        return {
            "contig": ContigSerializer(self.contig).data,
            "contigUrl": reverse("view_contig", kwargs={"contig_accession": self.contig.refseq_accession}),
            "cytobands": CytobandSerializer(self.contig_cytobands, many=True).data,
            "marker": {"start": self.start, "end": self.end, "label": self.coordinates_label},
        }


class GeneSymbolViewInfo:

    def __init__(self, gene_symbol: GeneSymbol, desired_genome_build: Optional[GenomeBuild], user,
                 tool_tips=None):
        self.gene_symbol = gene_symbol
        self.desired_genome_build = desired_genome_build
        self.tool_tips = tool_tips
        if user is not None:
            self.user = user
            if self.tool_tips is None:
                user_settings = UserSettings.get_for_user(user)
                self.tool_tips = user_settings.tool_tips

    @cached_property
    def omim_and_hpo_for_gene(self) -> list[tuple[OntologyTerm, list[OntologyTerm]]]:
        return _get_omim_and_hpo_for_gene_symbol(self.gene_symbol)

    @cached_property
    def hgnc(self) -> Optional[HGNC]:
        return self.gene_symbol.hgnc_set.order_by("status").first()

    @cached_property
    def citations_ids(self) -> list[str]:
        return sorted(set(Citation.objects.filter(genesymbolcitation__gene_symbol=self.gene_symbol).values_list('id', flat=True)))

    @cached_property
    def dbnsfp_gene_annotation(self) -> Optional[DBNSFPGeneAnnotation]:
        dga = None
        if dbnsfp_gene_version := DBNSFPGeneAnnotationVersion.latest():
            dga = self.gene_symbol.dbnsfpgeneannotation_set.filter(version=dbnsfp_gene_version).first()
        return dga

    @cached_property
    def gene_constraint(self) -> Optional[GnomADGeneConstraint]:
        return GnomADGeneConstraint.objects.filter(gene_symbol=self.gene_symbol).order_by("-mane_select").first()

    @cached_property
    def clinvar_gene_count(self) -> Optional[dict]:
        """ Summed over the symbol's genes, from the latest ClinVar version counted for the page's build """
        has_counts = Exists(ClinVarGeneCount.objects.filter(clinvar_version=OuterRef("pk")))
        counted_versions = ClinVarVersion.objects.filter(has_counts, genome_build=self.genome_build)
        clinvar_version = counted_versions.order_by("annotation_date").last()
        gene_counts = ClinVarGeneCount.objects.filter(clinvar_version=clinvar_version,
                                                      gene__in=self.gene_symbol.genes)
        totals = gene_counts.aggregate(pathogenic=Sum(F("pathogenic") + F("likely_pathogenic")),
                                       uncertain=Sum("uncertain"),
                                       benign=Sum(F("benign") + F("likely_benign")),
                                       conflicting=Sum("conflicting"))
        if totals["pathogenic"] is None:  # No rows
            return None
        return {"clinvar_version": clinvar_version, **totals}

    @cached_property
    def gene_summary(self) -> Optional[str]:
        refseq_gene: Gene
        if refseq_gene := Gene.objects.filter(annotation_consortium=AnnotationConsortium.REFSEQ,
                                              geneversion__gene_symbol=self.gene_symbol).first():
            return refseq_gene.summary
        return None

    @cached_property
    def gene_description(self) -> Optional[str]:
        """ The gene annotation's description (eg 'putative protein FAM90A9P') - the name for a non-HGNC gene """
        gv_qs = self.gene_symbol.geneversion_set.exclude(description__isnull=True).exclude(description="")
        gv_qs = gv_qs.order_by("-version")
        gene_version = None
        if self.desired_genome_build:
            gene_version = gv_qs.filter(genome_build=self.desired_genome_build).first()
        if gene_version is None:
            gene_version = gv_qs.first()
        return gene_version.description if gene_version else None

    @cached_property
    def gene_biotypes(self) -> list[str]:
        """ GeneVersion.biotype is a comma separated list, eg 'lncRNA, lnc_RNA, ncRNA' """
        gv_qs = self.gene_symbol.geneversion_set.filter(genome_build=self.genome_build, biotype__isnull=False)
        biotypes = set()
        for biotype in gv_qs.values_list("biotype", flat=True).distinct():
            biotypes.update(b.strip() for b in biotype.split(","))
        return sorted(biotypes)

    @cached_property
    def gene_location(self) -> Optional[GeneLocation]:
        if not self.gene_version:
            return None
        if span := TranscriptVersion.get_gene_symbol_span(self.genome_build, self.gene_symbol):
            contig, start, end = span
            return GeneLocation(genome_build=self.genome_build, contig=contig, start=start, end=end,
                                contig_cytobands=list(Cytoband.get_file_bands(contig)))
        return None

    @cached_property
    def ideogram_data(self) -> Optional[dict]:
        if self.gene_location and self.gene_location.cytobands:
            return self.gene_location.ideogram_data()
        return None

    @cached_property
    def gene_version(self) -> Optional[GeneVersion]:
        gene_versions = self.gene_symbol.geneversion_set.all()
        if gene_versions.exists():
            # This page is shown using the users default genome build
            # However - it's possible the gene doesn't exist for a particular genome build.
            # If gene has a version for a build in user settings, use that and show a warning message
            gene_version = gene_versions.filter(genome_build=self.desired_genome_build).first()
            if not gene_version:
                gene_version = gene_versions.first()  # Try another build
            return gene_version
        return None

    @cached_property
    def genome_build(self) -> GenomeBuild:
        if gene_version := self.gene_version:
            return gene_version.genome_build
        return self.desired_genome_build

    def warnings(self) -> list[str]:
        warnings = []
        if self.gene_version:
            # This page is shown using the users default genome build
            # However - it's possible the gene doesn't exist for a particular genome build.
            # If gene has a version for a build in user settings, use that and show a warning message
            if self.genome_build != self.desired_genome_build:
                warnings.append(f"This symbol is not associated with any genes in build {self.desired_genome_build}, viewing in build {self.genome_build}")
        else:
            warnings.append("There are no genes linked against this symbol")
        return warnings

    @cached_property
    def has_variants(self) -> HasVariants:

        has_tagged_variants = False
        has_observed_variants = False
        has_classified_variants = False
        has_clinvar_variants = False

        if self.gene_version:
            annotation_version = AnnotationVersion.latest(self.genome_build)
            gene_variant_qs = get_variant_queryset_for_gene_symbol(self.gene_symbol, annotation_version,
                                                                   traverse_aliases=True)
            gene_variant_qs, vzcc = VariantZygosityCountCollection.annotate_global_germline_counts(gene_variant_qs)
            has_observed_variants = gene_variant_qs.filter(**{f"{vzcc.non_ref_call_alias}__gt": 0}).exists()

            has_tagged_variants = VariantTag.get_for_build(self.genome_build, variant_qs=gene_variant_qs).exists()

            # has classifications isn't 100% in sync with the classification table: this code looks at VariantAlleles
            # wheras the classification table will filter on gene symbol and transcript evidence keys
            q = get_has_classifications_q(self.genome_build)
            has_classified_variants = gene_variant_qs.filter(q).exists()

            if clinvar_version := annotation_version.clinvar_version:
                has_clinvar_variants = gene_variant_qs.filter(clinvar__version=clinvar_version).exists()

        return HasVariants(
            has_tagged_variants=has_tagged_variants,
            has_observed_variants=has_observed_variants,
            has_classified_variants=has_classified_variants,
            has_clinvar_variants=has_clinvar_variants)

    @property
    def has_classified_variants(self):
        return self.has_variants.has_classified_variants

    @cached_property
    def consortium_genes_and_aliases(self) -> dict[str, set[str]]:
        consortium_genes_and_aliases = defaultdict(lambda: defaultdict(set))
        gene: Gene
        for gene in self.gene_symbol.genes:
            aliases = consortium_genes_and_aliases[gene.get_annotation_consortium_display()][gene.identifier]
            aliases.update(gene.get_symbols().exclude(symbol=self.gene_symbol))
        return defaultdict_to_dict(consortium_genes_and_aliases)

    @cached_property
    def gene_external_urls(self) -> dict[str, str]:
        gene_external_urls: dict[str, str] = {}
        for gene in self.gene_symbol.genes:
            gene_external_urls[gene.identifier] = gene.get_external_url()
        return gene_external_urls

    @cached_property
    def annotation_description(self):
        descriptions = {}
        if self.tool_tips:
            descriptions = VariantGridColumn.get_column_descriptions()
            descriptions["gnomad_gene_constraint"] = """
            constraint score shown in gnomAD is the ratio of the observed / expected (oe) number of loss-of-function
            variants in that gene. The expected counts are based on a mutational model that takes sequence context,
            coverage and methylation into account. Low oe values are indicative of strong intolerance. Range is 90%
            confidence interval. <a href='http://gnomad-sg.org/help/constraint'>Details at gnomAD</a> """
            descriptions["essential_gene"] = f"""
                <p><b>CRISPR:</b> {descriptions['essential_gene_crispr']}</p>
                <p><b>CRISPR2:</b>{descriptions['essential_gene_crispr2']}</p>
                <p><b>Gene Trap:</b>{descriptions['essential_gene_gene_trap']}</p>
            """
        return descriptions

    @cached_property
    def has_gene_coverage(self) -> bool:
        if not settings.VIEW_GENE_SYMBOL_SHOW_GENE_COVERAGE:
            return False
        has_gene_coverage = GeneCoverage.get_for_symbol(self.genome_build, self.gene_symbol).exists()
        if has_gene_coverage:
            return True
        has_canonical_gene_coverage = GeneCoverageCanonicalTranscript.get_for_symbol(self.genome_build, self.gene_symbol).exists()
        return has_canonical_gene_coverage

    @property
    def has_samples_in_other_builds(self) -> bool:
        return Sample.objects.exclude(vcf__genome_build=self.genome_build).exists()

    @cached_property
    def gene_in_gene_lists(self) -> bool:
        gene_lists_qs = GeneList.filter_for_user(self.user)
        gene_in_gene_lists = GeneList.visible_gene_lists_containing_gene_symbol(gene_lists_qs, self.gene_symbol).exists()
        return gene_in_gene_lists

    @cached_property
    def classifications(self) -> QuerySet[ClassificationModification]:
        # Note this is loaded in Ajax
        classifications_qs = ClassificationModification.objects.none()
        if filters := classification_gene_symbol_filter(self.gene_symbol):
            classifications = ClassificationModification.objects.filter(filters).filter(
                is_last_published=True).exclude(classification__withdrawn=True)
            classifications_qs = ClassificationModification.filter_for_user(user=self.user, queryset=classifications)

        classifications_qs = classifications_qs.select_related('classification', 'classification__lab', 'classification__allele', 'classification__allele__clingen_allele')
        return classifications_qs

    @cached_property
    def unmatched_classifications(self) -> QuerySet[ClassificationModification]:
        "Only return classifications with no grouping"
        evidence_q_list = []
        for symbol in self.gene_symbol.alias_meta.alias_symbol_strs:
            evidence_q_list.append(Q(published_evidence__gene_symbol__value__iexact=symbol))
        classifications_qs = ClassificationModification.objects.filter(
            classification__allele_info__allele__isnull=True,
            classification__withdrawn=False,
            is_last_published=True,
            classification__created__lte=timezone.now() - timedelta(minutes=1),
        ).filter(reduce(operator.or_, evidence_q_list))
        classifications_qs = ClassificationModification.filter_for_user(user=self.user, queryset=classifications_qs)
        classifications_qs = classifications_qs.select_related('classification', 'classification__lab')
        return sorted(classifications_qs[0:100], key=lambda c: c.curated_date_check, reverse=True)

    @cached_property
    def unmatched_classifications_title(self):
        if count := len(self.unmatched_classifications):
            return f"{count} Unmatched Classification{'s' if count > 1 else ''} for {self.gene_symbol}"

    def panel_app_servers(self) -> Union[QuerySet, Iterable[PanelAppServer]]:
        return PanelAppServer.objects.order_by("pk")

    def show_classifications_hotspot_graph(self) -> bool:
        return settings.VIEW_GENE_HOTSPOT_GRAPH_CLASSIFICATIONS and self.has_variants.has_classified_variants

    def show_hotspot_graph(self) -> bool:
        return settings.VIEW_GENE_HOTSPOT_GRAPH and self.has_variants.has_observed_variants


class VisitorGeneSymbolViewInfo(GeneSymbolViewInfo):
    """ What a visitor without a login sees of a gene (#1360): reference data whose source's terms allow it, and
        only variants and classifications that are public (variantopedia/public_access.py) """

    def __init__(self, gene_symbol: GeneSymbol, desired_genome_build: GenomeBuild):
        super().__init__(gene_symbol, desired_genome_build, user=None, tool_tips=True)

    @cached_property
    def dbnsfp_gene_annotation(self) -> Optional[DBNSFPGeneAnnotation]:
        return super().dbnsfp_gene_annotation if DBNSFP.anonymous else None

    @cached_property
    def omim_and_hpo_for_gene(self) -> list[tuple[OntologyTerm, list[OntologyTerm]]]:
        return super().omim_and_hpo_for_gene if OMIM.anonymous else []

    def panel_app_servers(self) -> Iterable[PanelAppServer]:
        """ The evidence is requested from PanelApp's server as the page is viewed """
        return []

    @cached_property
    def has_variants(self) -> HasVariants:
        """ Doesn't say whether private samples, classifications or tags have variants in the gene """
        has_classified_variants = has_clinvar_variants = False
        if self.gene_version:
            annotation_version = AnnotationVersion.latest(self.genome_build)
            gene_variant_qs = get_variant_queryset_for_gene_symbol(self.gene_symbol, annotation_version)
            has_classified_variants = public_gene_variants(gene_variant_qs, annotation_version,
                                                           clinvar=False).exists()
            if clinvar_version := annotation_version.clinvar_version:
                has_clinvar_variants = gene_variant_qs.filter(clinvar__version=clinvar_version).exists()
        return HasVariants(has_tagged_variants=False, has_observed_variants=False,
                           has_classified_variants=has_classified_variants,
                           has_clinvar_variants=has_clinvar_variants)

    @property
    def has_gene_coverage(self) -> bool:
        return False

    @property
    def has_samples_in_other_builds(self) -> bool:
        return False

    @property
    def gene_in_gene_lists(self) -> bool:
        return False

    @cached_property
    def ideogram_data(self) -> Optional[dict]:
        """ The contig page its bands link to needs a login """
        ideogram_data = super().ideogram_data
        return {**ideogram_data, "contigUrl": None} if ideogram_data else None

    @property
    def unmatched_classifications(self) -> list[ClassificationModification]:
        return []

    def show_classifications_hotspot_graph(self) -> bool:
        return False

    def show_hotspot_graph(self) -> bool:
        return False
