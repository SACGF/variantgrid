import logging
import re
from collections import defaultdict
from collections.abc import Callable, Iterable
from typing import Optional, Union

from django.conf import settings
from django.contrib.auth.models import User
from django.db.models import Q, QuerySet
from django.db.models.functions import Length
from django.urls import reverse

from annotation.annotation_version_querysets import get_variant_queryset_for_annotation_version
from annotation.cosmic import CosmicAPI
from annotation.manual_variant_entry import CreateManualVariantForbidden, check_can_create_variants
from annotation.models import AnnotationVersion
from classification.models import Classification, CreateNoClassificationForbidden
from genes.gene_copy_number import (
    COPY_NUMBER_STRING_PATTERN,
    find_gene_copy_number_events_for_string,
)
from genes.gene_fusions import FUSION_STRING_SEPARATOR, find_gene_fusions_for_string
from genes.gene_splice import SPLICE_STRING_PATTERN, find_splice_events_for_string
from genes.hgvs import (
    HGVSException,
    HGVSMatcher,
)
from library.enums.log_level import LogLevel
from library.genomics import format_chrom
from library.genomics.vcf_enums import WHOLE_CHROMOSOME_ALTS, VCFSymbolicAllele
from library.preview_request import PreviewData
from snpdb.clingen_allele import get_clingen_allele
from snpdb.models import (
    DBSNP_PATTERN,
    LOCUS_NO_REF_PATTERN,
    LOCUS_PATTERN,
    VARIANT_GNOMAD_PATTERN,
    VARIANT_PATTERN,
    VARIANT_SYMBOLIC_PATTERN,
    VARIANT_VCF_PATTERN,
    Allele,
    ClinGenAllele,
    DbSNP,
    GenomeBuild,
    Sequence,
    Variant,
    VariantCoordinate,
)
from snpdb.models.models_variant import abbreviate_variant_coordinate
from snpdb.search import (
    SearchExample,
    SearchInputInstance,
    SearchMessage,
    SearchMessageOverall,
    SearchResult,
    search_receiver,
)
from snpdb.variant_coordinate_search import get_results_from_variant_coordinate
from snpdb.whole_chromosome_variants import (
    WHOLE_CHROMOSOME_SEARCH_PATTERN,
    parse_whole_chromosome_search,
)
from upload.models.models import ModifiedImportedVariant

COSMIC_PATTERN = re.compile(r"^(COS[VM])[0-9]{3,}$", re.IGNORECASE)


def get_visible_variants(search_input: SearchInputInstance, genome_build: GenomeBuild) -> QuerySet[Variant]:
    """ The build's variants, restricted on Shariant to those with a classification published to a non-admin user """
    # Search receivers filter Variants by locus/position/pk/alt and don't join to annotation
    # partitions, so a plain queryset returns identical results without the partition transformer.
    if annotation_version := AnnotationVersion.latest_or_none(genome_build, context="Search"):
        variant_qs = get_variant_queryset_for_annotation_version(annotation_version)
    else:
        variant_qs = Variant.objects.all()
    variant_qs = variant_qs.filter(Variant.get_contigs_q(genome_build))  # restrict to build
    if settings.SEARCH_VARIANT_REQUIRE_CLASSIFICATION_FOR_NON_ADMIN and not search_input.user.is_superuser:
        variant_qs = variant_qs.filter(Classification.objects.published_variant_q(search_input.user, genome_build))

    return variant_qs


def get_search_hgvs_matcher(user: User, genome_build: GenomeBuild) -> HGVSMatcher:
    """ A visitor's search resolves from what is loaded, without asking ClinGen or fetching transcripts """
    if user.is_authenticated:
        return HGVSMatcher.instance(genome_build)
    return HGVSMatcher.local_instance(genome_build)


def _not_looked_up_message(search_string: str) -> SearchMessageOverall:
    return SearchMessageOverall(f'We have not looked up "{search_string}" before. Sign in to look it up, or search by '
                                f'HGVS or coordinates.', severity=LogLevel.INFO)


class VariantExtra:

    @staticmethod
    def create_manual_variant(for_user: User, genome_build: GenomeBuild, variant_string: str) -> Optional['PreviewData']:
        try:
            check_can_create_variants(for_user)
        except CreateManualVariantForbidden:
            return None

        kwargs = {"genome_build_name": genome_build.pk, "variants_text": variant_string}
        internal_url = reverse('create_manual_variant_entry_from_text', kwargs=kwargs)
        identifier = abbreviate_variant_coordinate(variant_string)
        return PreviewData(
            category="Variant",
            identifier=identifier,
            identifier_tooltip=variant_string if identifier != variant_string else None,
            icon="fa-solid fa-circle-plus",
            title="Click to create and annotate this variant",
            internal_url=internal_url,
            genome_builds={genome_build},
            is_operation=True,
            internal_url_post=True,
        )

    @staticmethod
    def classify_variant(variant: Variant, genome_build) -> Optional[PreviewData]:
        kwargs = {"variant_id": variant.pk, "genome_build_name": genome_build.name}
        name = "create_classification_for_variant"
        internal_url = reverse(name, kwargs=kwargs)
        return PreviewData(
            category="Variant",
            identifier=variant.abbreviated_string,
            identifier_tooltip=variant.abbreviated_string_tooltip,
            icon="fa-solid fa-circle-plus",
            title="Click to classify variant",
            internal_url=internal_url,
            genome_builds=variant.genome_builds,
            obj=variant,
            is_operation=True
        )

    @staticmethod
    def classify_no_variant_hgvs(for_user: User, genome_build: GenomeBuild, hgvs_string: str) -> Optional[PreviewData]:
        try:
            Classification.check_can_create_no_classification_via_web_form(for_user)
        except CreateNoClassificationForbidden:
            return None
        kwargs = {"genome_build_name": genome_build.pk, "hgvs_string": hgvs_string}
        internal_url = reverse('create_classification_from_hgvs', kwargs=kwargs)
        return PreviewData(
            category="Variant",
            identifier=hgvs_string,
            icon="fa-solid fa-circle-plus",
            title=f"Click to classify from unvalidated HGVS: '{hgvs_string}'",
            internal_url=internal_url,
            genome_builds={genome_build},
            is_operation=True
        )


@search_receiver(
    search_type=Variant,
    pattern=COSMIC_PATTERN,
    sub_name="COSMIC",
    example=SearchExample(
        note="Provide the COSMIC ID",
        examples=["COSV53567516", "COSM7659094"]
    ),
    enabled=settings.SEARCH_COSMIC_ENABLED,
)
def variant_cosmic_search(search_input: SearchInputInstance):
    # Do via API as a full table scan takes way too long with big data
    unsupported_builds = []
    supported_builds = []
    for genome_build in search_input.genome_builds:
        if CosmicAPI.supports_genome_build(genome_build):
            supported_builds.append(genome_build)
        else:
            unsupported_builds.append(genome_build)

    if unsupported_builds and not supported_builds:
        build_names = ", ".join(sorted(str(gb) for gb in unsupported_builds))
        msg = f"COSMIC search is only available for GRCh37/GRCh38, not {build_names}"
        yield SearchMessageOverall(msg, severity=LogLevel.WARNING, genome_builds=unsupported_builds)

    for genome_build in supported_builds:
        matcher = HGVSMatcher.instance(genome_build)
        cosmic = CosmicAPI(search_input.search_string, genome_build)
        results_by_variant_identifier: dict[str, list[SearchResult]] = defaultdict(list)
        hgvs_by_variant_identifier: dict[str, list[str]] = defaultdict(list)

        for hgvs_string in cosmic.get_hgvs_list():
            for result in _yield_results_from_hgvs(search_input, genome_build, matcher, hgvs_string):
                if result.preview.category == "Variant":
                    variant_identifier = result.preview.identifier
                    results_by_variant_identifier[variant_identifier].append(result)
                    hgvs_by_variant_identifier[variant_identifier].append(hgvs_string)

        for variant_identifier, results_for_record in results_by_variant_identifier.items():
            # A variant at the same position with another alt keeps its "No results for ..." ERROR, which stops
            # search opening it as the match - unless another of the COSMIC HGVS resolved to it exactly
            exact_results = [r for r in results_for_record if not _is_alt_substitution(r)]
            messages = list(dict.fromkeys(m for r in (exact_results or results_for_record) for m in r.messages))
            if settings.SEARCH_COSMIC_TRANSCRIPT_MESSAGES:
                transcript_hgvs = ', '.join(hgvs_by_variant_identifier[variant_identifier])
                messages.append(SearchMessage(f"COSMIC {search_input.search_string} resolved to: {transcript_hgvs}",
                                              severity=LogLevel.INFO))
            preview = results_for_record[0].preview  # These will all be the same
            yield SearchResult(preview=preview, messages=messages)


def _yield_variants_normalised_from_locus(variants_qs: QuerySet[Variant], found_qs: QuerySet[Variant], chrom: str,
                                          position: str, ref: Optional[str] = None) -> Iterable[SearchResult]:
    """ Variants imported at the searched locus that bcftools moved elsewhere (eg trimming a padding base),
        other than those already found there """
    locus = f"{chrom}:{position}"
    if ref:
        locus += f" {ref}"
    message = SearchMessage(f'A VCF record at "{locus}" was normalised to this variant during import',
                            LogLevel.WARNING, substituted=True)
    normalised_qs = ModifiedImportedVariant.get_variants_for_unnormalized_locus(variants_qs, chrom, position, ref)
    for variant in normalised_qs.exclude(pk__in=found_qs.values("pk")):
        yield SearchResult(variant.preview, messages=[message])


@search_receiver(
    search_type=Variant,
    pattern=LOCUS_NO_REF_PATTERN,
    sub_name="Locus w/out Ref",
    example=SearchExample(
        note="Provide chromosome and position",
        examples=["chr1:169519049"]
    ),
    public=True,
)
def search_variant_locus_no_ref(search_input: SearchInputInstance):
    for genome_build in search_input.genome_builds:
        chrom, position = search_input.match.groups()
        chrom = format_chrom(chrom, genome_build.reference_fasta_has_chr)
        variants_qs = get_visible_variants(search_input, genome_build)
        position_qs = variants_qs.filter(
            locus__contig__name=chrom,
            locus__position=position
        )
        yield position_qs
        yield from _yield_variants_normalised_from_locus(variants_qs, position_qs, chrom, position)


@search_receiver(
    search_type=Variant,
    pattern=LOCUS_PATTERN,
    sub_name="Locus with Ref",
    example=SearchExample(
        note="Provide chromosome and position and a reference",
        examples=["chr1:169519049 A"]
    ),
    public=True,
)
def search_variant_locus_with_ref(search_input: SearchInputInstance):
    for genome_build in search_input.genome_builds:
        chrom, position, ref = search_input.match.groups()
        chrom = format_chrom(chrom, genome_build.reference_fasta_has_chr)
        variants_qs = get_visible_variants(search_input, genome_build)
        position_qs = variants_qs.filter(
            locus__contig__name=chrom,
            locus__position=position,
        )
        ref_qs = position_qs.filter(locus__ref__seq=ref)
        normalised_from_locus = list(_yield_variants_normalised_from_locus(variants_qs, ref_qs, chrom, position, ref))
        if normalised_from_locus or ref_qs.exists():
            yield from ref_qs
            yield from normalised_from_locus
        else:
            for v in position_qs:
                ref_messages = [
                    SearchMessage(f'No results for ref "{ref}", but found this using ref "{v.locus.ref}"',
                                  severity=LogLevel.WARNING, substituted=True)
                ]
                yield SearchResult(v.preview, messages=ref_messages)


@search_receiver(
    search_type=Variant,
    pattern=ClinGenAllele.CLINGEN_ALLELE_CODE_PATTERN,
    sub_name="ClinGen Allele ID",
    example=SearchExample(note="ClinGen Allele ID", examples=["CA285410130"]),
    public=True,
)
def allele_search(search_input: SearchInputInstance):
    search_string = search_input.search_string
    if ClinGenAllele.looks_like_id(search_string):
        if search_input.is_visitor:
            clingen_allele_id = ClinGenAllele.get_id_from_code(search_string)
            allele = Allele.objects.filter(clingen_allele_id=clingen_allele_id).first()
            if allele is None:
                yield _not_looked_up_message(search_string)
                return
            clingen_allele = allele.clingen_allele
        else:
            clingen_allele = get_clingen_allele(search_string)
            allele = clingen_allele.allele
        for genome_build in search_input.genome_builds:
            # This ensures we retrieve using correct permissions
            visible_variants_qs = get_visible_variants(search_input, genome_build)
            if variant := allele.variant_for_build_optional(genome_build):
                yield from visible_variants_qs.filter(pk=variant.pk)
                continue
            # if here then No variant found

            # If we are non-admin we don't want to see anything else (eg ClinGen not in our build)
            if settings.SEARCH_VARIANT_REQUIRE_CLASSIFICATION_FOR_NON_ADMIN and not search_input.user.is_superuser:
                continue

            try:
                variant_coordinate = clingen_allele.get_variant_coordinate(genome_build)
                yield from yield_no_results_for_variant_coordinate(search_input.user, genome_build, visible_variants_qs,
                                                                   variant_coordinate, [])
            except ValueError as e:
                yield SearchMessageOverall(str(e), severity=LogLevel.ERROR, genome_builds=[genome_build])


def _sv_alt_description(v: Union[Variant, VariantCoordinate]) -> str:
    return f"{v.alt}/SVLEN={v.svlen}"


def _alt_description(v: Union[Variant, VariantCoordinate]) -> str:
    """Describe the alt of a Variant or VariantCoordinate. Handles both Variant.alt (a Sequence) and
       VariantCoordinate.alt (a str) - str() abbreviates a Sequence, while Sequence.abbreviate handles the str."""
    if v.is_symbolic:
        return _sv_alt_description(v)
    return Sequence.abbreviate(str(v.alt))


def _is_alt_substitution(result: SearchResult) -> bool:
    """ A variant found at the searched position with another alt, rather than the variant searched for """
    return any(m.substituted and m.severity == LogLevel.ERROR for m in result.messages)


def _alt_mismatch_message(variant_coordinate: VariantCoordinate, alternative_variant: Variant,
                          hgvs_matcher: Optional[HGVSMatcher]) -> str:
    """ Alts alone ("AC" vs "AT") are hard to compare for indels, so an HGVS search names both as g.HGVS """
    if hgvs_matcher:
        try:
            searched_g_hgvs = hgvs_matcher.variant_coordinate_to_g_hgvs(variant_coordinate)
            found_g_hgvs = hgvs_matcher.variant_to_g_hgvs(alternative_variant)
            return f'No results for "{searched_g_hgvs}", but found "{found_g_hgvs}" at the same position'
        except HGVSException:
            pass
    original_alt_desc = _alt_description(variant_coordinate)
    alt_alt_desc = _alt_description(alternative_variant)
    return f'No results for alt "{original_alt_desc}", but found this using alt "{alt_alt_desc}"'


def yield_no_results_for_variant_coordinate(user, genome_build: GenomeBuild, variant_qs,
                                            variant_coordinate: VariantCoordinate,
                                            search_messages: list[SearchMessage],
                                            hgvs_matcher: Optional[HGVSMatcher] = None) -> Iterable[Union[SearchResult, SearchMessageOverall]]:
    # manual variants
    variant_string = variant_coordinate.format()
    if cmv := VariantExtra.create_manual_variant(for_user=user, genome_build=genome_build,
                                                 variant_string=variant_string):
        yield SearchResult(cmv, messages=search_messages)
    elif not user.is_authenticated:
        yield SearchMessageOverall(f"{abbreviate_variant_coordinate(variant_string)} is not in our database",
                                   severity=LogLevel.INFO, genome_builds=[genome_build])

    # search for alt alts
    alts = get_results_from_variant_coordinate(genome_build, variant_qs, variant_coordinate, any_alt=True)
    for alternative_variant in alts:
        message = _alt_mismatch_message(variant_coordinate, alternative_variant, hgvs_matcher)
        alt_messages = [*search_messages, SearchMessage(message, severity=LogLevel.ERROR, substituted=True)]
        yield SearchResult(alternative_variant.preview, messages=alt_messages)


def yield_search_variant_match(search_input: SearchInputInstance, get_variant_coordinate: Callable):
    """ get_variant_coordinate is passed a match with chrom and position as its first 2 groups """
    for genome_build in search_input.genome_builds:
        # Before converting, which looks the contig up and raises on one the build doesn't have (MT on T2T)
        chrom = format_chrom(search_input.match.group(1), genome_build.reference_fasta_has_chr)
        if errors := Variant.validate(genome_build, chrom, search_input.match.group(2)):
            yield SearchMessageOverall(", ".join(errors), genome_builds=[genome_build])
            continue
        # Coordinate is explicit/symbolic according to length
        variant_coordinate = get_variant_coordinate(search_input.match, genome_build)
        if message := variant_coordinate.unsupported_symbolic_alt_message:
            yield SearchMessageOverall(message, genome_builds=[genome_build])
            continue

        search_messages = []
        if not variant_coordinate.is_symbolic:
            # Only check refs if explicit, non-symbolic refs
            calculated_ref = variant_coordinate.calculated_reference(genome_build)
            logging.info("calc ref: %s, provided ref: %s", calculated_ref, variant_coordinate.ref)
            if calculated_ref != variant_coordinate.ref:
                provided_ref = variant_coordinate.ref
                sm = SearchMessage(f'Using genomic reference "{calculated_ref}" from our build, in place of provided reference "{provided_ref}"',
                                   LogLevel.WARNING, substituted=True)
                search_messages.append(sm)
                variant_coordinate.ref = calculated_ref

        yield from yield_results_for_variant_coordinate(search_input, genome_build, variant_coordinate,
                                                        search_messages)


def yield_results_for_variant_coordinate(search_input: SearchInputInstance, genome_build: GenomeBuild,
                                         variant_coordinate: VariantCoordinate, search_messages: list[SearchMessage],
                                         hgvs_matcher: Optional[HGVSMatcher] = None) -> Iterable[SearchResult]:
    """ Every search that names one variant ends here: the visible variants at variant_coordinate, or if there
        are none, the offer to create it and the variants at its locus with another alt """
    visible_variants_qs = get_visible_variants(search_input, genome_build)
    results = get_results_from_variant_coordinate(genome_build, visible_variants_qs, variant_coordinate)
    if results.exists():
        search_coordinate = variant_coordinate.as_contig_accession(genome_build)
        for v in results:
            messages = search_messages
            if v.coordinate.as_contig_accession(genome_build) != search_coordinate:  # found via ModifiedImportedVariant
                msg = f'"{variant_coordinate.format_short()}" was normalised to this variant during VCF import'
                messages = [*search_messages, SearchMessage(msg, LogLevel.WARNING, substituted=True)]
            yield SearchResult(v.preview, messages=messages)
    else:
        yield from yield_no_results_for_variant_coordinate(search_input.user, genome_build, visible_variants_qs,
                                                           variant_coordinate, search_messages,
                                                           hgvs_matcher=hgvs_matcher)


@search_receiver(
    search_type=Variant,
    pattern=VARIANT_VCF_PATTERN,
    sub_name="VCF Format",
    example=SearchExample(
        note="Variant coordinate as found in a VCF (across multiple columns)",
        examples=["1 169519049 T C"]
    ),
    public=True,
)
def variant_search_vcf(search_input: SearchInputInstance):
    return yield_search_variant_match(search_input, VariantCoordinate.from_variant_match)


@search_receiver(
    search_type=Variant,
    pattern=VARIANT_GNOMAD_PATTERN,
    sub_name="gnomAD Format",
    example=SearchExample(
        note="A variant coordinate as formatted by gnomAD",
        examples=["1-169519049-T-C"]
    ),
    public=True,
)
def search_variant_gnomad(search_input: SearchInputInstance):
    return yield_search_variant_match(search_input, VariantCoordinate.from_variant_match)


@search_receiver(
    search_type=Variant,
    pattern=VARIANT_PATTERN,
    sub_name="IGV Format",
    example=SearchExample(
        note="Variant coordinate as seen in IGV",
        examples=["1:169519049 T>C"]
    ),
    public=True,
)
def search_variant_variant(search_input: SearchInputInstance):
    return yield_search_variant_match(search_input, VariantCoordinate.from_variant_match)


@search_receiver(
    search_type=Variant,
    pattern=VARIANT_SYMBOLIC_PATTERN,
    sub_name="Variant format (symbolic)",
    example=SearchExample(
        note="A whole chromosome's alts are searched by name - see Whole chromosome",
        examples=[f"1:169519049-169520049 {alt}"
                  for alt in sorted(set(settings.VARIANT_SYMBOLIC_ALT_VALID_TYPES) - set(WHOLE_CHROMOSOME_ALTS))]
    ),
    public=True,
)
def search_variant_symbolic(search_input: SearchInputInstance):
    return yield_search_variant_match(search_input, VariantCoordinate.from_symbolic_match)


_WHOLE_CHROMOSOME_SEARCH_MESSAGES = {
    VCFSymbolicAllele.DUP_CHROM: "Whole chromosome gain of chr{chrom}",
    VCFSymbolicAllele.DEL_CHROM: "Whole chromosome loss of chr{chrom}",
    VCFSymbolicAllele.CNV_CHROM: "chr{chrom} at the expected copy number",
}


@search_receiver(
    search_type=Variant,
    pattern=WHOLE_CHROMOSOME_SEARCH_PATTERN,
    sub_name="Whole chromosome",
    example=SearchExample(
        note="A whole chromosome gained or lost - its samples are everyone with it",
        examples=["trisomy 21", "monosomy X", "chr21 gain", "loss of chrX", "chr21 normal"]
    ),
    public=True,
)
def search_variant_whole_chromosome(search_input: SearchInputInstance):
    """ @see snpdb.whole_chromosome_variants """
    chrom, alt = parse_whole_chromosome_search(search_input.search_string)
    message = SearchMessage(_WHOLE_CHROMOSOME_SEARCH_MESSAGES[alt].format(chrom=chrom), severity=LogLevel.INFO)
    for genome_build in search_input.genome_builds:
        contig = genome_build.chrom_contig_mappings.get(chrom) or genome_build.chrom_contig_mappings.get(f"chr{chrom}")
        if contig is None:
            continue
        variant_coordinate = VariantCoordinate.whole_chromosome(genome_build, contig.name, alt)
        yield from yield_results_for_variant_coordinate(search_input, genome_build, variant_coordinate, [message])


# What the Variant column writes for a variant (VariantGridFormat.representativeVariantLabel in
# variantgrid_formats.js), so a label read off a grid finds that variant again. An SV is led by the genes it
# spans ("FGF3", "FGF3, FGF4", "FGF3 +4 genes") or by its contig and a count ("chr11 +5 genes"), or with
# neither a pick nor a contig to lead, the count alone ("5 genes")
VARIANT_LABEL_NAMED_LEAD = r"[\w.\-]+(?:,\s*[\w.\-]+)*(?:\s+\+\d+\s+genes)?"
VARIANT_LABEL_LEAD = rf"(?:\d+\s+genes|{VARIANT_LABEL_NAMED_LEAD})"
_LABEL_CHROM = r"((?:chr)?(?:MT|[XYM]|\d+))"
_LABEL_ALLELE = r"([GATC]+|\[\d+bp\])"
_ABBREVIATED_ALLELE_PATTERN = re.compile(r"^\[(\d+)bp\]$", re.IGNORECASE)
# An allele over 10 bases is written as its length: "chr1:44827846 A>[23bp]"
VARIANT_LABEL_ABBREVIATED_PATTERN = re.compile(
    rf"^(?=.*\[\d+bp\]){_LABEL_CHROM}\s*:\s*(\d+)\s*{_LABEL_ALLELE}>{_LABEL_ALLELE}$", re.IGNORECASE)
# A symbolic variant is written as its span (position to position + |SVLEN|), its kind on a badge beside it
VARIANT_LABEL_SPAN_PATTERN = re.compile(
    rf"^(?:{VARIANT_LABEL_LEAD}\s+)?{_LABEL_CHROM}\s*:\s*(\d+)\s*-\s*(\d+)$", re.IGNORECASE)


def _label_allele_q(seq_path: str, length_path: str, allele: str) -> Q:
    if m := _ABBREVIATED_ALLELE_PATTERN.match(allele):
        return Q(**{length_path: int(m.group(1))})
    return Q(**{seq_path: allele.upper()})


@search_receiver(
    search_type=Variant,
    pattern=VARIANT_LABEL_ABBREVIATED_PATTERN,
    sub_name="Variant label (allele length)",
    example=SearchExample(
        note="A long allele given by its length, as the Variant column writes it",
        examples=["1:44827846 A>[23bp]"]
    ),
    public=True,
)
def search_variant_label_abbreviated(search_input: SearchInputInstance):
    label_chrom, position, ref, alt = search_input.match.groups()
    for genome_build in search_input.genome_builds:
        chrom = format_chrom(label_chrom, genome_build.reference_fasta_has_chr)
        yield get_visible_variants(search_input, genome_build).filter(
            Variant.get_chrom_q(chrom), locus__position=position,
        ).annotate(
            ref_length=Length("locus__ref__seq"), alt_length=Length("alt__seq"),
        ).filter(
            _label_allele_q("locus__ref__seq", "ref_length", ref),
            _label_allele_q("alt__seq", "alt_length", alt),
        )


@search_receiver(
    search_type=Variant,
    pattern=VARIANT_LABEL_SPAN_PATTERN,
    sub_name="Variant label (structural variant span)",
    example=SearchExample(
        note="A structural variant's span, as the Variant column writes it",
        examples=["chr7:107690218-107715442", "SLC26A4 chr7:107690218-107715442"]
    ),
    public=True,
)
def search_variant_label_span(search_input: SearchInputInstance):
    label_chrom, start, end = search_input.match.groups()
    size = int(end) - int(start)
    for genome_build in search_input.genome_builds:
        chrom = format_chrom(label_chrom, genome_build.reference_fasta_has_chr)
        yield get_visible_variants(search_input, genome_build).filter(
            Variant.get_chrom_q(chrom), locus__position=start, alt__seq__startswith="<", svlen__in=[size, -size],
        )


@search_receiver(
    search_type=Variant,
    pattern=DBSNP_PATTERN,
    sub_name="dbSNP ID",
    example=SearchExample(
        note="Provide the variant's dbSNP ID",
        examples=["rs6025"]
    ),
    public=True,
)
def search_variant_db_snp(search_input: SearchInputInstance):
    # Do via API as a full table scan takes way too long with big data
    dbsnp = DbSNP.get(search_input.search_string, retrieve=not search_input.is_visitor)
    if dbsnp is None:
        yield _not_looked_up_message(search_input.search_string)
        return

    for genome_build in search_input.genome_builds:
        matcher = get_search_hgvs_matcher(search_input.user, genome_build)
        results = []
        for data in dbsnp.get_alleles_for_genome_build(genome_build):
            if hgvs_string := data.get("hgvs"):
                search_message = SearchMessage(f'dbSNP "{search_input.search_string}" resolved to "{hgvs_string}"',
                                               severity=LogLevel.INFO)
                try:
                    results.extend((r, search_message)
                                   for r in _yield_results_from_hgvs(search_input, genome_build, matcher, hgvs_string))
                except (ValueError, HGVSException) as e:
                    yield SearchMessageOverall(f'dbSNP "{search_input.search_string}" resolved to "{hgvs_string}": {e}',
                                               severity=LogLevel.ERROR, genome_builds=[genome_build])
        # A multi-allelic rsID's alleles share a position, so each one found would also be offered as the "other alt"
        # of every allele that isn't
        exact_previews = {r.preview for r, _ in results if not _is_alt_substitution(r)}
        for r, search_message in results:
            if not (_is_alt_substitution(r) and r.preview in exact_previews):
                yield r, search_message


def _yield_results_from_hgvs(search_input, genome_build, matcher, hgvs_string) -> Iterable[SearchResult]:
    variant_coordinate = matcher.get_variant_coordinate(hgvs_string)
    results = yield_results_for_variant_coordinate(search_input, genome_build, variant_coordinate, [],
                                                   hgvs_matcher=matcher)
    # An rsID or COSMIC ID has several HGVS, so one we don't have isn't worth a message
    yield from (r for r in results if isinstance(r, SearchResult))


DB_PREFIX_PATTERN = re.compile(fr"^(v|{settings.VARIANT_VCF_DB_PREFIX})\s*(\d+)$")


@search_receiver(
    search_type=Variant,
    pattern=DB_PREFIX_PATTERN,
    sub_name="VCF ID",
    example=SearchExample(
        note="Provide the variant ID as it appears in VCF exports",
        examples=["v42", "v 42", f"{settings.VARIANT_VCF_DB_PREFIX}4638674"]
    ),
    public=True,
)
def search_variant_id(search_input: SearchInputInstance):
    variant_id = search_input.match.group(2)
    if settings.SEARCH_VARIANT_REQUIRE_CLASSIFICATION_FOR_NON_ADMIN and not search_input.user.is_superuser:
        for genome_build in search_input.genome_builds:
            yield get_visible_variants(search_input, genome_build).filter(pk=variant_id)
    else:
        yield Variant.objects.filter(pk=variant_id)


ALLELE_ID_SEARCH_PATTERN = re.compile(r"^a(\d+)$")

@search_receiver(
    search_type=Allele,
    pattern=ALLELE_ID_SEARCH_PATTERN,
    sub_name="Internal Allele ID",
    example=SearchExample(
        note="Provide the Allele ID as it appears in URLs prefixed with \"a\"",
        examples=["a42", "a256"]
    ),
    public=True,
)
def search_allele_id(search_input: SearchInputInstance):
    allele_qs = Allele.objects.filter(pk=search_input.match.group(1))
    if settings.SEARCH_VARIANT_REQUIRE_CLASSIFICATION_FOR_NON_ADMIN and not search_input.user.is_superuser:
        published_qs = Classification.objects.published_for_user(search_input.user)
        allele_qs = allele_qs.filter(pk__in=published_qs.values("allele"))
    yield allele_qs


# The separators classification import accepts - never a single hyphen, which gene names contain (HLA-A)
GENE_FUSION_PATTERN = re.compile(rf"^([A-Za-z0-9.\-]+?)\s*(?:{FUSION_STRING_SEPARATOR.pattern})\s*([A-Za-z0-9.\-]+)$")


@search_receiver(
    search_type=Variant,
    pattern=GENE_FUSION_PATTERN,
    sub_name="Gene Fusion",
    example=SearchExample(
        note="A gene fusion, named by its gene pair",
        examples=["BCR::ABL1", "CD74--ROS1"]
    ),
    enabled=settings.VARIANT_GENE_LEVEL_ENABLED,
    public=True,
)
def search_variant_gene_fusion(search_input: SearchInputInstance):
    """ Lookup only - searching must never mint a fusion identity.

        A fusion Variant sits on the contig every build shares, so it is found once rather than per
        build, and get_visible_variants still applies each build's permissions. """
    events = find_gene_fusions_for_string(search_input.search_string)
    yield from _yield_gene_level_results(search_input, events, "Gene fusion")


@search_receiver(
    search_type=Variant,
    pattern=COPY_NUMBER_STRING_PATTERN,
    sub_name="Gene Copy Number",
    example=SearchExample(
        note="A whole-gene copy number event, named by its gene",
        examples=["EGFR amplification", "PTEN loss"]
    ),
    enabled=settings.VARIANT_GENE_LEVEL_ENABLED,
    public=True,
)
def search_variant_gene_copy_number(search_input: SearchInputInstance):
    """ Lookup only - searching must never mint a copy number identity. 'amp', 'gain', 'deletion'
        and 'del' all find what is written out as 'amplification' / 'loss' """
    events = find_gene_copy_number_events_for_string(search_input.search_string)
    yield from _yield_gene_level_results(search_input, events, "Gene copy number")


@search_receiver(
    search_type=Variant,
    pattern=SPLICE_STRING_PATTERN,
    sub_name="Splice Event",
    example=SearchExample(
        note="A splice event, named by its gene and the junction's label",
        examples=["AR V7", "MET exon 14 skipping"]
    ),
    enabled=settings.VARIANT_GENE_LEVEL_ENABLED,
    public=True,
)
def search_variant_splice_event(search_input: SearchInputInstance):
    """ Lookup only - searching must never mint a splice identity. A label shape not in
        SPLICE_STRING_PATTERN never reaches this, so widen the pattern when a new one is accepted.
        A junction named by its breakpoints is a different junction in each build, so each build the
        search covers is asked for its own label """
    events = []
    for genome_build in search_input.genome_builds:
        events.extend(find_splice_events_for_string(search_input.search_string, genome_build=genome_build))
    yield from _yield_gene_level_results(search_input, events, "Splice event")


def _yield_gene_level_results(search_input: SearchInputInstance, events, label: str):
    """ A gene-level Variant sits on the contig every build shares, so it is found once rather than
        per build, and get_visible_variants still applies each build's permissions. """
    seen = set()
    for event in events:
        if event.variant_id in seen:
            continue
        seen.add(event.variant_id)
        for genome_build in search_input.genome_builds:
            visible_variants_qs = get_visible_variants(search_input, genome_build)
            if variant := visible_variants_qs.filter(pk=event.variant_id).first():
                yield SearchResult(variant.preview,
                                   messages=[SearchMessage(f"{label} {event.canonical_str}",
                                                           severity=LogLevel.INFO)])
                break
