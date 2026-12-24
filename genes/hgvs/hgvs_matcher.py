import logging
import re
import sys
from dataclasses import dataclass
from functools import lru_cache
from typing import Optional, Union

from cdot.hgvs import (
    HGVSFixCode,
    HGVSInputError,
    VersionStrategy,
    fix_hgvs,
    rank_transcript_versions,
    rank_transcripts_for_gene,
    warning_messages,
)
from cdot.hgvs import clean_hgvs as cdot_clean_hgvs
from django.conf import settings
from django.core.cache import cache
from django.db.models import Max, Min
from django.utils.timezone import now

from genes.hgvs.biocommons_hgvs.data_provider import DjangoTranscriptDataProvider
from genes.hgvs.biocommons_hgvs.hgvs_converter_biocommons import BioCommonsHGVSConverter
from genes.hgvs.hgvs import HGVSComponents
from genes.hgvs.hgvs_converter import (
    HGVSConverterType,
    HGVSImplementationException,
    HgvsMatchRefAllele,
    HGVSNomenclatureException,
    HGVSNoRepresentationException,
    HgvsOriginallyNormalized,
)
from genes.hgvs.hgvs_variant import HGVSVariant
from genes.models import (
    BadTranscript,
    CdotDataVersion,
    LRGRefSeqGene,
    MissingTranscript,
    NoTranscript,
    Transcript,
    TranscriptParts,
    TranscriptVersion,
    TranscriptVersionSequenceInfo,
)
from genes.transcripts_utils import get_refseq_type, transcript_is_lrg
from library.cache import timed_cache
from library.constants import MINUTE_SECS, WEEK_SECS
from library.log_utils import report_exc_info
from snpdb.clingen_allele import (
    ClinGenAlleleServerException,
    clingen_check_variant_length,
    get_clingen_allele_for_variant_coordinate,
    get_clingen_allele_from_hgvs,
)
from snpdb.clingen_allele_api import (
    ClinGenAlleleRegistryAPI,
    ClinGenAlleleRegistryUnavailableException,
    ClinGenAlleleTooLargeException,
)
from snpdb.enums import AssemblyMoleculeType
from snpdb.models import ClinGenAllele, Variant
from snpdb.models.models_genome import GenomeBuild
from snpdb.models.models_variant import VariantCoordinate


@dataclass
class FakeTranscriptVersion:
    transcript_id: str
    version: int
    hgvs_ok: bool = False
    gene_symbol = None

    @property
    def accession(self) -> str:
        return f"{self.transcript_id}.{self.version}"


@dataclass(frozen=True)
class HGVSConverterInfo:
    """ Describes how an HGVS conversion was performed: converter type, method, and data version used """
    used_converter_type: HGVSConverterType
    method: str
    hgvs_converter_data_version: str = ''
    """ cdot data version string, today's ISO date for ClinGen, or '' if unavailable (g.HGVS, LRG via ClinGen) """


@dataclass
class HGVSConverterResult:
    """ Return type of variant_coordinate_to_hgvs_used_converter_type_and_method """
    hgvs_variant: HGVSVariant
    converter_info: HGVSConverterInfo


@dataclass(frozen=True)
class VariantCoordinateAndDetails:
    variant_coordinate: VariantCoordinate
    transcript_accession: str
    kind: str
    converter_info: HGVSConverterInfo
    matches_reference: Union[bool, HgvsMatchRefAllele]
    originally_normalized: Union[bool, HgvsOriginallyNormalized]

    def get_substitution_messages(self) -> list[str]:
        """ What was changed about the HGVS to get the coordinate: its reference bases, or where it was placed """
        messages = []
        # reporting on the "provided" reference is slightly problematic as it's not always provided directly
        if not self.matches_reference and isinstance(self.matches_reference, HgvsMatchRefAllele) and self.matches_reference.provided_ref:
            messages.append(self.matches_reference.get_message())
        if not self.originally_normalized and isinstance(self.originally_normalized, HgvsOriginallyNormalized):
            if msg := self.originally_normalized.get_message():
                messages.append(msg)
        return messages

    def get_transcript_version_change_message(self, hgvs_string: str) -> Optional[str]:
        """ None when hgvs_string's transcript version was used, or it didn't have one """
        return transcript_version_change_message(hgvs_string, self.transcript_accession)


class ClinGenHGVSConverter(BioCommonsHGVSConverter):
    @classmethod
    def build_supported(cls, genome_build) -> bool:
        return genome_build in cls.supported_builds()

    @classmethod
    def supported_builds(cls) -> list[GenomeBuild]:
        return [GenomeBuild.grch37(), GenomeBuild.grch38()]

    def __init__(self, genome_build, local_resolution=False, clingen_resolution=True):
        if not self.build_supported(genome_build):
            supported_builds = ", ".join([str(gb) for gb in self.supported_builds()])
            raise ValueError(f"ClinGen: unsupported {genome_build=}, {supported_builds=}")

        super().__init__(genome_build,
                         local_resolution=local_resolution, clingen_resolution=clingen_resolution)

    def get_hgvs_converter_type(self) -> HGVSConverterType:
        return HGVSConverterType.CLINGEN_ALLELE_REGISTRY

    def get_version(self) -> str:
        return f"From (cached) API, uses {super().get_hgvs_converter_type().name} models)"


class HGVSConverterFactory:
    """
    HGVS conversion is done by BioCommons HGVS @see https://github.com/SACGF/variantgrid/issues/839
    """

    @staticmethod
    def factory(genome_build: GenomeBuild, hgvs_converter_type: Optional[HGVSConverterType] = None,
                local_resolution=True, clingen_resolution=True,
                retrieve_transcripts: Optional[bool] = None) -> BioCommonsHGVSConverter:
        if hgvs_converter_type is None:
            hgvs_converter_type = HGVSConverterType.BIOCOMMONS_HGVS

        if clingen_resolution and not ClinGenHGVSConverter.build_supported(genome_build):
            logging.warning("ClinGen does not support build %s", genome_build)
            clingen_resolution = False

        if hgvs_converter_type == HGVSConverterType.BIOCOMMONS_HGVS:
            return BioCommonsHGVSConverter(genome_build, local_resolution=local_resolution,
                                           clingen_resolution=clingen_resolution,
                                           retrieve_transcripts=retrieve_transcripts)
        elif hgvs_converter_type == HGVSConverterType.CLINGEN_ALLELE_REGISTRY:
            return ClinGenHGVSConverter(genome_build)

        raise HGVSImplementationException(f"HGVSConverter type {hgvs_converter_type} not supported")


def transcript_version_change_message(hgvs_string: str, used_transcript_accession: Optional[str]) -> Optional[str]:
    """ None when the transcript version written in hgvs_string was used, or it didn't have one """
    if not used_transcript_accession or used_transcript_accession in hgvs_string or '.' not in used_transcript_accession:
        return None
    used_transcript, used_version = used_transcript_accession.split('.')[:2]
    if match := re.search(rf"{re.escape(used_transcript)}\.(\d*)", hgvs_string):
        return f'Using transcript "{used_transcript}" version "{used_version}" instead of provided version "{match.group(1)}"'
    return None


class VariantResolvingError(ValueError):

    def __init__(self, message: str, technical_message: Optional[str] = None):
        self.technical_message = technical_message
        super().__init__(message)


def clingen_allele_c_hgvs_variant(clingen_allele: ClinGenAllele, hgvs_converter, transcript_accession) -> Optional[HGVSVariant]:
    """ ClinGen's c.HGVS for this transcript, with reference bases from our transcript sequence (ClinGen's are wrong, #493) """
    hgvs_variant = None
    raw_hgvs_string, t_data = clingen_allele.get_raw_hgvs_and_data(transcript_accession)
    if raw_hgvs_string:  # Has for this transcript version
        hgvs_variant = hgvs_converter.create_hgvs_variant(raw_hgvs_string)
        # Sometimes ClinGen return "n." on NM transcripts - reported as a bug 22/9/21
        if hgvs_variant.kind == "n":
            if transcript_accession.startswith("NM_") or "proteinEffect" in t_data:
                hgvs_variant.kind = 'c'

        if not hgvs_variant.gene:  # Ref/Ens HGVSs have transcript no gene, LRG is set as gene
            hgvs_variant.gene = t_data.get("geneSymbol")

        if hgvs_variant.mutation_type in {"dup", "del", "delins"}:
            # We want to add reference bases onto HGVS but ClinGen reference sequence is wrong (see issue #493)
            coord = t_data["coordinates"][0]
            if "startIntronOffset" in coord:
                # We have to accept these - as we get so many but we can't add on the bases
                msg = "A coding DNA reference sequence does not contain intron or 5' and 3' gene "\
                      "flanking sequences and can therefore not be used as a reference to describe " \
                      "variants in these regions"
                if settings.CLINGEN_ALLELE_REGISTRY_REQUIRE_REF_ALLELE:
                    raise ClinGenAllele.ClinGenHGVSReferenceBaseUnavailableError(msg)
                else:
                    logging.warning(msg)
            elif transcript_accession.startswith("LRG_"):
                logging.warning("Don't have sequence for LRGs, relying on ClinGenAlleleRegistry reference "
                                "bases which may be wrong")
            else:
                try:
                    if tvsi := TranscriptVersionSequenceInfo.get(transcript_accession):
                        if hgvs_variant.mutation_type == "dup":
                            ref_end = coord["end"]
                            ref_start = ref_end - len(coord["allele"])
                        else:
                            ref_start = coord["start"]
                            ref_end = coord["end"]
                        hgvs_variant.ref_allele = tvsi.sequence[ref_start:ref_end]
                    else:
                        msg = f"Could not retrieve reference allele for '{transcript_accession}'"
                        if settings.CLINGEN_ALLELE_REGISTRY_REQUIRE_REF_ALLELE:
                            raise ClinGenAllele.ClinGenHGVSReferenceBaseUnavailableError(msg)
                        else:
                            logging.warning(msg)
                except NoTranscript as e_no_transcript:
                    if settings.CLINGEN_ALLELE_REGISTRY_REQUIRE_REF_ALLELE:
                        raise ClinGenAllele.ClinGenHGVSReferenceBaseUnavailableError() from e_no_transcript
                    else:
                        logging.warning(e_no_transcript)

    return hgvs_variant


class HGVSMatcher:
    # "NR", "NM", "NC", "ENST", "LRG_", "XR"}

    # Lenient pattern used by hgvs_search.py to extract the c./g. allele from an
    # unparseable HGVS string for error reporting. The transcript is optional.
    HGVS_CLEAN_PATTERN_OPTIONAL_TRANSCRIPT = re.compile(
        r"^((?P<transcript_prefix>NR|NM|NC|ENST|LRG|XR)(?P<transcript_value>[0-9_]*(t[0-9]+)?)(\.(?P<transcript_version>[0-9]+))?)?([(]?(?P<gene_symbol>[^):\.]{2,8})[)]?)?:?(?P<letter>c|g|n|p)[.]?(?P<nomen>[^:\.]*)$",
        re.IGNORECASE
    )

    HGVS_METHOD_INTERNAL_LIBRARY = "Internally converted using library"
    # External calls to ClinGen
    HGVS_METHOD_CLINGEN_ALLELE_REGISTRY = "ClinGen Allele Registry"

    class TranscriptContigMismatchError(ValueError):
        pass

    def __init__(self, genome_build: GenomeBuild, hgvs_converter_type=None,
                 local_resolution=True, clingen_resolution=True, allow_alternative_transcript_version=True,
                 retrieve_transcripts: Optional[bool] = None):
        """ retrieve_transcripts: fetch missing transcript sequences (default settings.HGVS_RETRIEVE_TRANSCRIPT_SEQUENCE) """
        self.genome_build = genome_build
        self.allow_alternative_transcript_version = allow_alternative_transcript_version
        self.hgvs_converter = HGVSConverterFactory.factory(genome_build, hgvs_converter_type,
                                                           local_resolution=local_resolution,
                                                           clingen_resolution=clingen_resolution,
                                                           retrieve_transcripts=retrieve_transcripts)

    @classmethod
    def local_instance(cls, genome_build: GenomeBuild) -> 'HGVSMatcher':
        """ Shared matcher that resolves from what is loaded, without asking ClinGen or fetching sequences. A transcript
            we don't have is still looked up (TranscriptVersion.raise_bad_or_missing_transcript), so call
            raise_if_transcript_not_loaded first """
        return _cached_hgvs_matcher(genome_build, None, True, False, True, retrieve_transcripts=False)

    @classmethod
    def instance(cls, genome_build: GenomeBuild, hgvs_converter_type=None,
                 local_resolution=True, clingen_resolution=True,
                 allow_alternative_transcript_version=True) -> 'HGVSMatcher':
        """ Shared matcher - constructing one opens the genome fasta, so don't do it per record """
        return _cached_hgvs_matcher(genome_build, hgvs_converter_type, local_resolution, clingen_resolution,
                                    allow_alternative_transcript_version)

    def raise_if_transcript_not_loaded(self, hgvs_string: str):
        """ MissingTranscript for a transcript with no version in the build, without asking RefSeq / Ensembl if it's real """
        accession = self.get_transcript_accession(hgvs_string)
        if accession and get_refseq_type(accession) != "genomic":
            transcript_id, _ = TranscriptVersion.get_transcript_id_and_version(accession)
            if not TranscriptVersion.objects.filter(transcript_id=transcript_id, genome_build=self.genome_build).exists():
                raise MissingTranscript(f"Transcript '{accession}' is not in our database for {self.genome_build}")

    def _clingen_get_variant_coordinate_matches_reference_and_normalized(self, hgvs_string: str, match_ref_allele=None) -> tuple[VariantCoordinate, bool, Union[HgvsOriginallyNormalized, bool]]:
        hgvs_name = self.create_hgvs_variant(hgvs_string)
        if hgvs_name.kind == 'g':
            clingen_check_variant_length(hgvs_string, hgvs_name.length, is_dup=hgvs_name.mutation_type == 'dup')
        cleaned_hgvs = self.hgvs_converter.c_hgvs_remove_gene_symbol(hgvs_string)

        try:
            ca = get_clingen_allele_from_hgvs(cleaned_hgvs, require_allele_id=False)
            variant_coord = ca.get_variant_coordinate(self.genome_build)
            # Was converted to internal, need to return raw strings so standard base validation is OK
            if variant_coord.alt == Variant.REFERENCE_ALT:
                variant_coord = VariantCoordinate(chrom=variant_coord.chrom,
                                                  start=variant_coord.start,
                                                  ref=variant_coord.ref,
                                                  alt=variant_coord.ref)  # ref == alt
            if match_ref_allele is None:
                match_ref_allele = True

            transcript_accession = self.get_transcript_accession(cleaned_hgvs)
            normalized_hgvs = clingen_allele_c_hgvs_variant(ca, self.hgvs_converter, transcript_accession)
            no_gene_generated = self.hgvs_converter.c_hgvs_remove_gene_symbol(str(normalized_hgvs))
            originally_normalized = HgvsOriginallyNormalized(original_hgvs=self.create_hgvs_variant(cleaned_hgvs),
                                                             normalized_hgvs=self.create_hgvs_variant(no_gene_generated))
            return variant_coord, match_ref_allele, originally_normalized
        except ClinGenAlleleServerException as cga_se:
            # If it's unknown reference we can just retry with another version, other errors are fatal
            if cga_se.is_unknown_reference:
                transcript_accession = self.hgvs_converter.get_transcript_accession(hgvs_string)
                self._set_clingen_allele_registry_missing_transcript(transcript_accession)
            else:
                if settings.CLINGEN_ALLELE_REGISTRY_REATTEMPT_WITH_ACTUAL_REF and match_ref_allele is None:
                    # Don't do if already swapped (stop infinite recursion)
                    rjson = cga_se.response_json
                    if rjson.get("errorType") == 'IncorrectReferenceAllele':
                        actual_allele = rjson['actualAllele']
                        given_allele = rjson['givenAllele']
                        transcript_reference_sequence = rjson["referenceSequence"]
                        hgvs_variant = self.create_hgvs_variant(cleaned_hgvs)
                        if hgvs_variant.ref_allele == given_allele:
                            hgvs_variant.ref_allele = actual_allele
                            hgvs_swapped_ref = hgvs_variant.format()
                            match_ref_allele = HgvsMatchRefAllele(provided_ref=given_allele,
                                                                  calculated_ref=actual_allele,
                                                                  ref_type=f"transcript {transcript_reference_sequence}",
                                                                  ref_source="ClinGen Allele Registry")
                            return self._clingen_get_variant_coordinate_matches_reference_and_normalized(hgvs_swapped_ref, match_ref_allele=match_ref_allele)
            raise

    @staticmethod
    def _get_renamed_lrg_transcript_hgvs_variant_and_transcript_version(genome_build: GenomeBuild, hgvs_variant: HGVSVariant):
        lrg_identifier = hgvs_variant.transcript

        if transcript_version := LRGRefSeqGene.get_transcript_version(genome_build, lrg_identifier):
            if transcript_version.hgvs_ok:
                # Replace LRG transcript with local RefSeq
                hgvs_variant.transcript = transcript_version.accession
                return hgvs_variant, transcript_version
        return None, None

    def _lrg_get_variant_coordinate_used_transcript_method_and_matches_reference(self, hgvs_variant: HGVSVariant) -> tuple[VariantCoordinate, str, HGVSConverterType, str, Union[bool, HgvsMatchRefAllele], Union[bool, HgvsOriginallyNormalized]]:
        lrg_transcript_accession = hgvs_variant.transcript
        new_hgvs_variant, transcript_version = self._get_renamed_lrg_transcript_hgvs_variant_and_transcript_version(self.genome_build, hgvs_variant)
        if new_hgvs_variant:
            new_hgvs_string = new_hgvs_variant.format()
            method = f"{self.hgvs_converter.description(describe_fallback=False)} as '{new_hgvs_string}' (from LRG_RefSeqGene)"
            variant_coordinate, matches_reference, originally_normalized = self.hgvs_converter.hgvs_to_variant_coordinate_reference_match_and_normalized(new_hgvs_string, transcript_version)
            internal_converter_type = self.hgvs_converter.get_hgvs_converter_type()
            return variant_coordinate, lrg_transcript_accession, internal_converter_type, method, matches_reference, originally_normalized

        hgvs_string = hgvs_variant.format()
        try:
            method = HGVSConverterType.CLINGEN_ALLELE_REGISTRY.name
            variant_coordinate, matches_reference, originally_normalized = self._clingen_get_variant_coordinate_matches_reference_and_normalized(hgvs_string)
            return variant_coordinate, lrg_transcript_accession, HGVSConverterType.CLINGEN_ALLELE_REGISTRY, method, matches_reference, originally_normalized
        except ClinGenAllele.ClinGenAlleleRegistryException as cga_re:
            raise HGVSImplementationException(f"Could not retrieve {hgvs_string} from ClinGen Allele Registry") from cga_re

    @staticmethod
    def _get_clingen_allele_registry_key(transcript_accession: str) -> str:
        return f"clingen_allele_registry_unknown_reference_{transcript_accession}"

    def _clingen_allele_registry_ok(self, transcript_accession: str) -> bool:
        """ So we don't keep hammering their server for the same transcript they don't have, we store in Redis
            cache that they don't have that transcript - this expires over time so we'll check again in case
            they updated their references and now have it """
        key = HGVSMatcher._get_clingen_allele_registry_key(transcript_accession)
        return not cache.get(key)

    @staticmethod
    def _set_clingen_allele_registry_missing_transcript(transcript_accession: str):
        key = HGVSMatcher._get_clingen_allele_registry_key(transcript_accession)
        cache.set(key, True, timeout=WEEK_SECS)

    def get_variant_coordinate(self, hgvs_string: str) -> VariantCoordinate:
        vcd = self.get_variant_coordinate_and_details(hgvs_string)
        return vcd.variant_coordinate

    @staticmethod
    def _version_strategy(version, closest=False) -> VersionStrategy:
        """ Map VG's version/closest flags onto cdot's VersionStrategy. """
        if not version:
            return VersionStrategy.LATEST
        return VersionStrategy.CLOSEST if closest else VersionStrategy.UP_THEN_DOWN

    def create_hgvs_variant(self, hgvs_string) -> HGVSVariant:
        return self.hgvs_converter.create_hgvs_variant(hgvs_string)

    def filter_best_transcripts_and_converter_type_by_accession(self, transcript_accession, prefer_local=True, closest=False) -> list[tuple[TranscriptVersion, HGVSConverterType]]:
        """ Get the best transcripts you'd want to match a HGVS against - assuming you will try multiple in order """

        transcript_id: str
        version: int
        try:
            transcript_id, version = TranscriptVersion.get_transcript_id_and_version(transcript_accession)
        except ValueError as exc:
            raise HGVSNomenclatureException(f"Error parsing transcript version from \"{transcript_accession}\"") from exc

        tv_qs = TranscriptVersion.objects.filter(genome_build=self.genome_build, transcript_id=transcript_id)
        tv_by_version = {tv.version: tv for tv in tv_qs}
        if not tv_by_version:
            # If we don't have any in DB - we should check that it's actually real
            try:
                # The only thing we care about is BadTranscript - otherwise can carry on
                TranscriptVersion.raise_bad_or_missing_transcript(transcript_accession)
            except BadTranscript:
                raise  # RefSeq/Ensembl def don't have this transcript
            except NoTranscript:
                pass  # ok

        # When looking at the range of versions to check, we'll use the lowest/highest we've seen in any build
        data = Transcript.objects.filter(pk=transcript_id).aggregate(min_tv=Min("transcriptversion__version"),
                                                                     max_tv=Max("transcriptversion__version"),
                                                                     min_tvsi=Min("transcriptversionsequenceinfo__version"),
                                                                     max_tvsi=Max("transcriptversionsequenceinfo__version"))
        # If we have no local transcript versions we'll just try 1
        version_if_no_local = version or 1
        min_versions = [v for v in [version_if_no_local, data.get("min_tv"), data.get("min_tvsi")] if v is not None]
        max_versions = [v for v in [version_if_no_local, data.get("max_tv"), data.get("max_tvsi")] if v is not None]

        if self.allow_alternative_transcript_version:
            min_version = min(min_versions)
            max_version = max(max_versions)
        else:
            if not version:
                raise HGVSNomenclatureException(f"{transcript_accession=} must have version when allow_alternative_transcript_version=False")
            min_version = version
            max_version = version

        local_converter_type = self.hgvs_converter.get_hgvs_converter_type()
        tv_and_converter_type = []
        for v in range(min_version, max_version+1):
            transcript_version = tv_by_version.get(v)
            if not transcript_version:
                transcript_version = FakeTranscriptVersion(transcript_id=transcript_id, version=v)
            if transcript_version.hgvs_ok and self.hgvs_converter.local_resolution:
                tv_and_converter_type.append((transcript_version, local_converter_type))
            if self.hgvs_converter.clingen_resolution:
                tv_and_converter_type.append((transcript_version, HGVSConverterType.CLINGEN_ALLELE_REGISTRY))

        # TODO: Maybe we should filter transcript versions that have the same length
        return self._sort_transcript_converter_types(tv_and_converter_type, version,
                                                     prefer_local=prefer_local, closest=closest)

    def _has_transcript_in_build(self, transcript_accession: str) -> bool:
        transcript_id, _ = TranscriptVersion.get_transcript_id_and_version(transcript_accession)
        return TranscriptVersion.objects.filter(genome_build=self.genome_build, transcript_id=transcript_id).exists()

    @staticmethod
    def _sort_transcript_converter_types(tv_and_converter_type, version, prefer_local=True, closest=False):
        """ Order (TranscriptVersion, HGVSConverterType) candidates best-first.

            Version-distance ordering is delegated to cdot.rank_transcript_versions (it
            was ported from this function); VG layers its converter-type (method)
            priority on top - internal/local resolution before the external ClinGen
            Allele Registry. """
        candidate_versions = sorted({tv.version for tv, _ in tv_and_converter_type})
        strategy = HGVSMatcher._version_strategy(version, closest=closest)
        ranked_versions = rank_transcript_versions(version or 0, candidate_versions, strategy)
        rank_by_version = {v: i for i, v in enumerate(ranked_versions)}

        def sort_key(item):
            tv, method = item
            method_sort = 2 if method == HGVSConverterType.CLINGEN_ALLELE_REGISTRY else 1
            version_rank = rank_by_version[tv.version]
            # prefer_local -> method dominates, version breaks ties (old insert(0, ...))
            # else         -> version dominates, method breaks ties (old append(...))
            return (method_sort, version_rank) if prefer_local else (version_rank, method_sort)

        return sorted(tv_and_converter_type, key=sort_key)

    @timed_cache(ttl=10 * MINUTE_SECS)
    def get_latest_cdot_data_version(self) -> str:
        """ Fallback: cdot data version of this genome build's most recent import
            The ttl is about the length of an import, which runs in its own process """
        cdot_qs = CdotDataVersion.objects.filter(genome_build=self.genome_build).order_by("-modified")
        return cdot_qs.values_list("cdot_version", flat=True).first() or ''

    def get_variant_coordinate_and_details(self, hgvs_string: str) -> VariantCoordinateAndDetails:
        """ Returns variant_coordinate and method for HGVS resolution = """

        transcript_accession = self.hgvs_converter.get_transcript_accession(hgvs_string)
        used_transcript_accession = None
        converter_info = None
        method = None
        matches_reference = None
        originally_normalized = None
        hgvs_variant = self.create_hgvs_variant(hgvs_string)
        kind = hgvs_variant.kind
        error_messages: list[str] = []
        combined_error_message = None

        if transcript_is_lrg(transcript_accession):
            variant_coordinate, used_transcript_accession, hgvs_converter_type, method, matches_reference, originally_normalized = self._lrg_get_variant_coordinate_used_transcript_method_and_matches_reference(hgvs_variant)
            converter_info = HGVSConverterInfo(used_converter_type=hgvs_converter_type, method=method)
        elif hgvs_variant.kind in ('c', 'n'):
            if not transcript_accession:
                msg = f"Could not parse \"{hgvs_string}\" c.HGVS requires a transcript or LRG."
                if hgvs_variant.gene:
                    # We should only be here if gene based HGVS searching is disabled
                    msg += f"\nGene appears to be \"{hgvs_variant.gene}\""
                raise ValueError(msg)

            self._raise_cdot_errors(hgvs_string)
            variant_coordinate = None
            hgvs_methods = []
            clingen_unavailable = False
            for tv, potential_converter_type in self.filter_best_transcripts_and_converter_type_by_accession(transcript_accession):
                method = None
                clingen_skipped = False
                used_transcript_accession = tv.accession
                hgvs_variant.transcript = tv.accession
                # Ensure that ref is always present so we can give warning about provided reference
                hgvs_string_for_version = hgvs_variant.format(max_ref_length=sys.maxsize)
                if potential_converter_type.is_internal_type:
                    method = self.hgvs_converter.description(describe_fallback=False)
                    variant_coordinate, matches_reference, originally_normalized = self.hgvs_converter.hgvs_to_variant_coordinate_reference_match_and_normalized(hgvs_string_for_version, tv)
                elif potential_converter_type == HGVSConverterType.CLINGEN_ALLELE_REGISTRY:
                    method = HGVSConverterType.CLINGEN_ALLELE_REGISTRY.name
                    if clingen_unavailable or not self._clingen_allele_registry_ok(tv.accession):
                        clingen_skipped = True
                    else:
                        error_message = f"Could not convert \"{hgvs_string}\" using ClinGenAllele Registry"
                        try:
                            variant_coordinate, matches_reference, originally_normalized = self._clingen_get_variant_coordinate_matches_reference_and_normalized(hgvs_string_for_version)
                        except ClinGenAlleleServerException as cga_se:
                            # If it's unknown reference we can just retry with another version, other errors are fatal
                            if cga_se.is_unknown_reference:
                                self._set_clingen_allele_registry_missing_transcript(tv.accession)
                            else:
                                msg = f"{error_message} : {cga_se}"
                                logging.error(msg)
                                error_messages.append(msg)
                        except ClinGenAlleleRegistryUnavailableException as cgaue:
                            # Fail fast rather than wait on the registry again for each transcript version
                            clingen_unavailable = True
                            logging.error("%s : %s", error_message, cgaue)
                            error_messages.append(str(cgaue))
                        except ClinGenAllele.ClinGenAlleleRegistryException as cgare:
                            # API or other recoverable error - try again w/another transcript
                            msg = f"{error_message} : {cgare}"
                            logging.error(msg)
                            error_messages.append(msg)

                if method:
                    if hgvs_string != hgvs_string_for_version:
                        method += f" as \"{hgvs_string_for_version}\""
                    if clingen_skipped:
                        method += " - not tried (registry unavailable or doesn't have this transcript)"
                    hgvs_methods.append(method)

                if variant_coordinate:
                    if potential_converter_type == HGVSConverterType.CLINGEN_ALLELE_REGISTRY:
                        data_version = now().date().isoformat()
                    elif isinstance(tv, TranscriptVersion):
                        data_version = tv.modified_cdot_version or ''
                    else:
                        data_version = ''
                    converter_info = HGVSConverterInfo(used_converter_type=potential_converter_type,
                                                       method=method,
                                                       hgvs_converter_data_version=data_version)
                    break

            if variant_coordinate is None:
                if error_messages:
                    combined_error_message = "\n".join(sorted(set(error_messages)))
                elif not self._has_transcript_in_build(transcript_accession):
                    # Neither we nor ClinGen have it for this build - expected when a transcript isn't in every
                    # build (eg Ensembl in T2T), so not an error to report
                    raise MissingTranscript(f"{transcript_accession} is not available for {self.genome_build}")

                if hgvs_methods:
                    attempts = "\n".join(hgvs_methods)
                    raise VariantResolvingError(f"Could not convert \"{hgvs_string}\" - tried:\n{attempts}", technical_message=combined_error_message)
                else:
                    raise ValueError(f"\"{transcript_accession}\": No transcripts found")
        else:
            # g. / m. HGVS
            self._validate_genomic_kind(hgvs_variant)
            method = self.hgvs_converter.description(describe_fallback=False)
            variant_coordinate, matches_reference, originally_normalized = self.hgvs_converter.hgvs_to_variant_coordinate_reference_match_and_normalized(hgvs_string, None)
            converter_info = HGVSConverterInfo(used_converter_type=self.hgvs_converter.get_hgvs_converter_type(),
                                               method=method)

        return VariantCoordinateAndDetails(
            variant_coordinate=variant_coordinate.as_internal_symbolic(self.genome_build),
            transcript_accession=used_transcript_accession,
            kind=kind,
            converter_info=converter_info,
            matches_reference=matches_reference,
            originally_normalized=originally_normalized,
        )

    def _validate_genomic_kind(self, hgvs_variant: HGVSVariant):
        """ 'm.' (mitochondrial) HGVS is only valid on the mitochondrial contig.

            biocommons treats the 'm' kind like 'g' (coordinates resolved against
            whichever reference the accession names), so without this an m. on a nuclear
            contig is silently resolved as g. - see SACGF/variantgrid#1632.
            A contig not in this build is left to Contig.ContigNotInBuildError like any g. (#2365) """
        if hgvs_variant.kind != 'm':
            return
        contig_accession = hgvs_variant.contig_accession
        contig = self.genome_build.chrom_contig_mappings.get(contig_accession)
        if contig is not None and contig.molecule_type != AssemblyMoleculeType.MITOCHONDRION:
            raise HGVSNomenclatureException(
                f"'m.' (mitochondrial) HGVS requires the mitochondrial reference, "
                f"but '{contig_accession}' is not the mitochondrion for {self.genome_build}")

    def _raise_cdot_errors(self, hgvs_string: str):
        """ Raises cdot's ERROR fixes, such as KIND_REFERENCE_MISMATCH: c. counts from the start codon and n. from
            the transcript start, so a c. on a non-coding transcript or an n. on a coding one would resolve to
            another variant (#1946) """
        try:
            fix_hgvs(hgvs_string, data_provider=self.hgvs_converter.hdp, raise_on_errors=True)
        except HGVSInputError as e:
            raise HGVSNomenclatureException(str(e)) from e

    def get_transcript_accession(self, hgvs_string: str) -> str:
        return self.hgvs_converter.get_transcript_accession(hgvs_string)

    def get_transcript_parts(self, hgvs_string: str) -> TranscriptParts:
        accession = self.hgvs_converter.get_transcript_accession(hgvs_string)
        return TranscriptVersion.get_transcript_id_and_version(accession)

    def _lrg_variant_coordinate_to_hgvs(self, variant_coordinate: VariantCoordinate, lrg_identifier: str = None) -> HGVSConverterResult:
        if transcript_version := LRGRefSeqGene.get_transcript_version(self.genome_build, lrg_identifier):
            if transcript_version.hgvs_ok:
                result = self.variant_coordinate_to_hgvs_used_converter_type_and_method(variant_coordinate, transcript_version.accession)
                if result.hgvs_variant.transcript != transcript_version.accession:
                    msg = f"Error creating HGVS for {variant_coordinate.format_short()}, LRG '{lrg_identifier}' asked for HGVS " \
                          f"'{transcript_version.accession}' but got '{result.hgvs_variant.transcript}'"
                    raise ValueError(msg)
                # Replace with our LRG
                result.hgvs_variant.transcript = lrg_identifier
                result.hgvs_variant.gene = str(transcript_version.gene_symbol)
                return result

        problems = ["No transcript via LRGRefSeqGene"]

        # Use ClinGen - will raise exception if it can't get it
        if ca := get_clingen_allele_for_variant_coordinate(self.genome_build, variant_coordinate, self, require_allele_id=False):
            if hgvs_variant := clingen_allele_c_hgvs_variant(ca, self.hgvs_converter, lrg_identifier):
                return HGVSConverterResult(hgvs_variant=hgvs_variant,
                                           converter_info=HGVSConverterInfo(
                                               used_converter_type=HGVSConverterType.CLINGEN_ALLELE_REGISTRY,
                                               method=self.HGVS_METHOD_CLINGEN_ALLELE_REGISTRY,
                                               hgvs_converter_data_version=now().date().isoformat()))
            else:
                problems.append(f"{ca} didn't contain HGVS for '{lrg_identifier}'")

        problem_str = ", ".join(problems)
        raise HGVSImplementationException(f"Could not convert {variant_coordinate.format_short()} to HGVS using '{lrg_identifier}': {problem_str}")

    def variant_coordinate_to_hgvs_used_converter_type_and_method(self, variant_coordinate: VariantCoordinate,
                                                                  transcript_accession: str = None) -> HGVSConverterResult:
        """
            returns HGVSConverterResult - hgvs is c.HGVS if transcript provided, g.HGVS if not

            This handles using different methods (eg local/ClinGen allele registry)
            We always generate the HGVS with full-length reference bases etc, as we adjust that in HGVSExtra.format()
        """

        self._check_has_hgvs_representation(variant_coordinate)

        hgvs_variant = None
        hgvs_converter_type = None
        hgvs_method = None
        data_version = ''
        if transcript_accession:
            if transcript_is_lrg(transcript_accession):
                return self._lrg_variant_coordinate_to_hgvs(variant_coordinate, transcript_accession)

            hgvs_methods = {}
            # Called while rendering pages, so fail fast rather than retry
            clingen_api = ClinGenAlleleRegistryAPI.instance(max_attempts=1)
            clingen_unavailable = False
            for transcript_version, potential_converter_type in self.filter_best_transcripts_and_converter_type_by_accession(transcript_accession):
                hgvs_method = f"{potential_converter_type}: {transcript_version}"
                hgvs_methods[hgvs_method] = None
                if potential_converter_type.is_internal_type:
                    # Sanity Check - make sure contig is the same
                    vc_contig = self.genome_build.chrom_contig_mappings[variant_coordinate.chrom]
                    if vc_contig != transcript_version.contig:
                        contig_msg = f"Variant contig={vc_contig} while Transcript " \
                                     f"{transcript_version.accession} contig={transcript_version.contig}"
                        raise self.TranscriptContigMismatchError(contig_msg)

                    hgvs_variant = self.hgvs_converter.variant_coordinate_to_c_hgvs(variant_coordinate, transcript_version)
                elif potential_converter_type == HGVSConverterType.CLINGEN_ALLELE_REGISTRY:
                    if not clingen_unavailable and self._clingen_allele_registry_ok(transcript_version.accession):
                        error_message = f"Could not convert '{variant_coordinate.format_short()}' ({transcript_version}) using {potential_converter_type}: %s"
                        # TODO: We could also use VEP then add reference bases on our HGVSs
                        try:
                            if ca := get_clingen_allele_for_variant_coordinate(self.genome_build, variant_coordinate, self,
                                                                               require_allele_id=False,
                                                                               clingen_api=clingen_api):
                                if hgvs_variant := clingen_allele_c_hgvs_variant(ca, self.hgvs_converter, transcript_version.accession):
                                    # Use our latest symbol as ClinGen can be out of date, and this keeps it consistent
                                    # regardless of whether we use biocommons or ClinGen to resolve
                                    if gene_symbol := transcript_version.gene_symbol:
                                        hgvs_variant.gene = str(gene_symbol)
                                    hgvs_method = self.HGVS_METHOD_CLINGEN_ALLELE_REGISTRY
                        except ClinGenAlleleServerException as cga_se:
                            # If it's unknown reference we can just retry with another version, other errors are fatal
                            if cga_se.is_unknown_reference:
                                self._set_clingen_allele_registry_missing_transcript(transcript_version.accession)
                            else:
                                logging.error(error_message, cga_se)
                                hgvs_methods[hgvs_method] = str(cga_se)
                        except ClinGenAlleleRegistryUnavailableException as cgaue:
                            clingen_unavailable = True
                            logging.error(error_message, cgaue)
                            hgvs_methods[hgvs_method] = str(cgaue)
                        except ClinGenAlleleTooLargeException as cgatle:
                            hgvs_methods[hgvs_method] = str(cgatle)  # Expected for large SVs, so not logged
                        except ClinGenAllele.ClinGenAlleleRegistryException as cgare:
                            # API or other recoverable error - try again w/another transcript
                            logging.error(error_message, cgare)
                            hgvs_methods[hgvs_method] = str(cgare)

                if hgvs_variant:
                    hgvs_converter_type = potential_converter_type
                    if potential_converter_type == HGVSConverterType.CLINGEN_ALLELE_REGISTRY:
                        data_version = now().date().isoformat()
                    elif isinstance(transcript_version, TranscriptVersion):
                        data_version = transcript_version.modified_cdot_version or ''
                    break

            if hgvs_methods:
                if hgvs_variant is None:
                    method_and_errors = []
                    for method, errors in hgvs_methods.items():
                        if errors:
                            method += ": " + errors
                        method_and_errors.append(method)
                    attempts = ", ".join(method_and_errors)
                    raise HGVSImplementationException(f"Could not convert {variant_coordinate.format_short()} to HGVS - tried: {attempts}")
            else:
                # No methods tried, mustn't have had any transcripts
                TranscriptVersion.raise_bad_or_missing_transcript(transcript_accession)
        else:
            # No transcript = convert to Genomic HGVS
            # We need to return a HGVSVariant - self.variant_coordinate_to_g_hgvs may go down fast path returns a str
            hgvs_variant = self.hgvs_converter.variant_coordinate_to_g_hgvs(variant_coordinate)
            hgvs_converter_type = self.hgvs_converter.get_hgvs_converter_type()
            hgvs_method = self.hgvs_converter.description(describe_fallback=False)

        return HGVSConverterResult(hgvs_variant=hgvs_variant,
                                   converter_info=HGVSConverterInfo(used_converter_type=hgvs_converter_type,
                                                                    method=hgvs_method,
                                                                    hgvs_converter_data_version=data_version))

    def variant_to_hgvs_variant_used_converter_type_and_method(self, variant: Variant, transcript_name=None) -> HGVSConverterResult:
        return self.variant_coordinate_to_hgvs_used_converter_type_and_method(variant.coordinate, transcript_name)

    def variant_to_hgvs_variant(self, variant: Variant, transcript_name=None) -> HGVSVariant:
        """ returns c.HGVS is transcript provided, g.HGVS if no transcript"""
        return self.variant_coordinate_to_hgvs_variant(variant.coordinate, transcript_name=transcript_name)

    @staticmethod
    def _check_has_hgvs_representation(variant_coordinate: VariantCoordinate):
        """ <CNV>/<INS> have neither a ranged HGVS form nor an explicit expansion - there is no HGVS
            to write, which is a fact about the variant rather than a converter failure (#1574) """
        if variant_coordinate.symbolic_hgvs_interval is None and not variant_coordinate.can_be_made_explicit:
            raise HGVSNoRepresentationException(f"{variant_coordinate.alt} has no HGVS representation")

    def variant_coordinate_to_hgvs_variant(self, variant_coordinate: VariantCoordinate, transcript_name=None) -> HGVSVariant:
        self._check_has_hgvs_representation(variant_coordinate)
        # Symbolic DEL/DUP/INV go to the converter as coordinates - no reference read at all (#1571)
        if variant_coordinate.symbolic_hgvs_interval is None:
            variant_coordinate = variant_coordinate.as_external_explicit(self.genome_build)
        return self.variant_coordinate_to_hgvs_used_converter_type_and_method(variant_coordinate, transcript_name).hgvs_variant

    def variant_coordinate_to_hgvs_variant_for_transcript_version(self, variant_coordinate: VariantCoordinate,
                                                                  transcript_version: TranscriptVersion) -> HGVSVariant:
        """ For callers already holding the TranscriptVersion: the local conversion it would rank first anyway,
            without the queries spent finding the best version of its accession. A transcript local
            resolution can't use goes the long way, to other versions and ClinGen """
        if not (self.hgvs_converter.local_resolution and transcript_version.hgvs_ok):
            return self.variant_coordinate_to_hgvs_variant(variant_coordinate, transcript_version.accession)

        self._check_has_hgvs_representation(variant_coordinate)
        if variant_coordinate.symbolic_hgvs_interval is None:
            variant_coordinate = variant_coordinate.as_external_explicit(self.genome_build)
        vc_contig = self.genome_build.chrom_contig_mappings[variant_coordinate.chrom]
        if vc_contig != transcript_version.contig:
            raise self.TranscriptContigMismatchError(f"Variant contig={vc_contig} while Transcript "
                                                     f"{transcript_version.accession} contig={transcript_version.contig}")
        return self.hgvs_converter.variant_coordinate_to_c_hgvs(variant_coordinate, transcript_version)

    def _fast_variant_coordinate_to_g_hgvs(self, refseq_accession, offset, ref, alt) -> str:
        """ This only works for SNPs (ie not indels etc) """
        if ref == alt:
            hgvs_allele = f"{ref}="
        else:
            hgvs_allele = f"{ref}>{alt}"

        if refseq_accession == self.genome_build.mitochondria_accession:
            kind = 'm'
        else:
            kind = 'g'
        return f"{refseq_accession}:{kind}.{offset}{hgvs_allele}"

    def variant_to_g_hgvs(self, variant: Variant) -> str:
        return self.variant_coordinate_to_g_hgvs(variant.coordinate)

    def variant_coordinate_to_g_hgvs(self, variant_coordinate: VariantCoordinate) -> str:
        self._check_has_hgvs_representation(variant_coordinate)
        symbolic = variant_coordinate.symbolic_hgvs_interval is not None
        if not symbolic:
            variant_coordinate = variant_coordinate.as_external_explicit(self.genome_build)
        (chrom, position, ref, alt, _svlen) = variant_coordinate
        if not symbolic and len(alt) == 1 and len(ref) == 1:
            contig = self.genome_build.chrom_contig_mappings[chrom]
            hgvs_str = self._fast_variant_coordinate_to_g_hgvs(contig.refseq_accession, position, ref, alt)
        else:
            hgvs_variant = self.hgvs_converter.variant_coordinate_to_g_hgvs(variant_coordinate)
            hgvs_str = str(hgvs_variant)
        return hgvs_str

    def variant_to_c_hgvs_parts(self, variant: Variant, transcript: Optional[str], throw_on_issue: bool = False) -> Optional[HGVSComponents]:
        try:
            hgvs_variant = self.variant_to_hgvs_variant(variant, transcript)
            if hgvs_variant:
                return HGVSComponents(hgvs_variant.format(), transcript)
        except HGVSNoRepresentationException:
            # Symbolic <CNV>/<INS> and gene-level alts have no HGVS to write - expected, not reportable (#1574)
            if throw_on_issue:
                raise
        except Exception:
            if throw_on_issue:
                raise
            report_exc_info()
        return None

    @staticmethod
    def clean_hgvs(hgvs_string: str) -> tuple[str, list[str]]:
        """ Thin wrapper over cdot.hgvs.clean_hgvs().

            cdot returns (cleaned_str, list[HGVSFix]); we keep VG's historical
            (cleaned_str, list[str]) signature. We surface only WARNING fixes as
            messages (the "what we changed" notes); ERROR-level fixes are left for
            downstream resolution to raise with a more specific message, matching
            today's best-effort behaviour where clean_hgvs never raises. """
        cleaned, fixes = cdot_clean_hgvs(hgvs_string)
        return cleaned, warning_messages(fixes)

    @property
    def _gene_symbol_data_provider(self) -> DjangoTranscriptDataProvider:
        """ cdot data provider used for gene-symbol -> transcript resolution. """
        return self.hgvs_converter.hdp

    def rank_gene_symbol_transcripts(self, gene_symbol: str) -> tuple[list[tuple[str, list[str], Optional[str]]], list[str]]:
        """ Rank a gene symbol's transcripts best-first via cdot (MANE/canonical tags).

            Returns (ranked, warning_messages) where ranked is
            [(tx_ac, tags, matched_tag_or_None), ...] best-first. tx_ac is a
            versionless transcript accession (VG stores versions separately).
            prefer_consortium=None considers both RefSeq and Ensembl, matching VG. """
        ranked, fixes = rank_transcripts_for_gene(
            gene_symbol, self._gene_symbol_data_provider, self.genome_build.name,
            prefer_consortium=None)
        return ranked, warning_messages(fixes)

    def is_gene_without_transcript(self, hgvs_string: str) -> bool:
        """ eg 'CFTR:c.1438G>T'. Quick, as cdot isn't given a build so doesn't look up the gene's transcripts.
            Pass the text as entered: cdot rebuilds 'chr1 169519049 T C' into an r. HGVS on a gene 'ch', and only
            its fixes say so """
        _, fixes = fix_hgvs(hgvs_string, data_provider=self._gene_symbol_data_provider)
        codes = {fix.code for fix in fixes}
        return HGVSFixCode.SKIPPED_GENE_RESOLUTION in codes and HGVSFixCode.RECONSTRUCTED_STRUCTURE not in codes

    def raise_if_gene_without_transcript(self, hgvs_string: str):
        """ For callers that need the one variant meant: cdot can choose a transcript for the gene, but that is a
            guess, so it is only suggested. Slow for a gene, as cdot loads all of its transcripts """
        resolved_hgvs, fixes = fix_hgvs(hgvs_string, data_provider=self._gene_symbol_data_provider,
                                        genome_build=self.genome_build.name, annotation_consortium=None,
                                        fallback_to_longest=True)
        for fix in fixes:
            if fix.code == HGVSFixCode.NO_TRANSCRIPT_FOR_GENE:
                raise HGVSNomenclatureException(fix.message)
            if fix.code == HGVSFixCode.RESOLVED_GENE_TO_PROTEIN:
                raise HGVSNomenclatureException(
                    f"'{hgvs_string}' is ambiguous: different DNA changes can cause the same protein change. "
                    f"Enter the c. or g. HGVS instead")
            if fix.code == HGVSFixCode.RESOLVED_GENE_TO_TRANSCRIPT:
                transcript_accession = resolved_hgvs.split(":")[0]
                raise HGVSNomenclatureException(
                    f"'{hgvs_string}' is ambiguous: it has a gene but no transcript. "
                    f"If you meant {transcript_accession}, enter '{resolved_hgvs}'")

    def get_gene_symbol_if_no_transcript(self, hgvs_string: str) -> Optional[str]:
        """ If HGVS uses gene symbol instead of transcript, return symbol """
        hgvs_variant = self.create_hgvs_variant(hgvs_string)
        return hgvs_variant.get_gene_symbol_if_no_transcript()


@lru_cache(maxsize=None)
def _cached_hgvs_matcher(genome_build: GenomeBuild, hgvs_converter_type, local_resolution: bool,
                         clingen_resolution: bool, allow_alternative_transcript_version: bool,
                         retrieve_transcripts: Optional[bool] = None) -> HGVSMatcher:
    return HGVSMatcher(genome_build, hgvs_converter_type=hgvs_converter_type,
                       local_resolution=local_resolution, clingen_resolution=clingen_resolution,
                       allow_alternative_transcript_version=allow_alternative_transcript_version,
                       retrieve_transcripts=retrieve_transcripts)


def get_hgvs_variant_coordinate(hgvs_string: str, genome_build: GenomeBuild) -> VariantCoordinate:
    """ Convenience method for 1 off HGVS - for batches use HGVSMatcher """
    matcher = HGVSMatcher.instance(genome_build)
    return matcher.get_variant_coordinate(hgvs_string)


