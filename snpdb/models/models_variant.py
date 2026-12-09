"""
Variant identity. Sequence (unique by sha256 - save through the model), Locus (contig, position,
ref: one per VCF line), Variant (locus, alt, svlen - build-specific, no build FK; builds come from
the locus contig) and the build-independent Allele linked per build by VariantAllele. VariantCoordinate
is the value object between HGVS, VCF and the database - canonicalise with as_internal_canonical_form
before lookup or insert. Also the liftover records (LiftoverRun, AlleleLiftover, the AlleleSource
family) and VariantCollection (a partitioned set of variants used as a cache). Gene-level variants
are a declared hack: read snpdb/gene_level_variants.py before touching get_gene_level_q; a whole chromosome
gained or lost has one canonical form, @see snpdb/whole_chromosome_variants.py. Bulk
insert goes through snpdb/variant_pk_lookup.py, not this module.
"""
import logging
import re
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from functools import cached_property, lru_cache
from typing import Any, Optional, Union

import django
import pydantic
from django.conf import settings
from django.contrib.auth.models import User
from django.db import IntegrityError, models, transaction
from django.db.models import Exists, OuterRef, QuerySet, Value
from django.db.models.deletion import CASCADE, DO_NOTHING
from django.db.models.fields import TextField
from django.db.models.functions import Abs, Greatest
from django.db.models.functions.text import Concat, Length
from django.db.models.query_utils import FilteredRelation, Q
from django.dispatch import receiver
from django.urls.base import reverse
from django.utils.text import slugify
from hgvs.extras.babelfish import VCFCoordinate
from model_utils.managers import InheritanceManager
from model_utils.models import TimeStampedModel
from pydantic import field_validator

from flags.models import FlagCollection, FlagInfos, flag_collection_extra_info_signal
from flags.models.models import FlagsMixin, FlagTypeContext
from library.django_utils.data_archive_mixin import DataArchivedError, DataArchiveMixin
from library.django_utils.django_object_managers import ObjectManagerCachingRequest
from library.django_utils.django_partition import RelatedModelsPartitionModel
from library.genomics import format_chrom
from library.genomics.vcf_enums import (
    GENE_LEVEL_ALT_PATTERN,
    INFO_LIFTOVER_SWAPPED_REF_ALT,
    WHOLE_CHROMOSOME_ALTS,
    GeneLevelSymbolicAlt,
    VCFSymbolicAllele,
)
from library.guardian_utils import admin_bot
from library.preview_request import PreviewData, PreviewKeyValue, PreviewModelMixin
from library.utils import FormerTuple, sha256sum_str
from snpdb.babelfish import get_genome_babelfish
from snpdb.enums import AlleleConversionTool, AlleleOrigin, ProcessingStatus, SequenceRole
from snpdb.gene_level_variants import GENE_LEVEL_CONTIG_NAME, GENE_LEVEL_REF, GENE_LEVEL_SVLEN
from snpdb.models.models import Wiki
from snpdb.models.models_clingen_allele import ClinGenAllele
from snpdb.models.models_genome import Contig, Cytoband, GenomeBuild, GenomeBuildContig
from snpdb.whole_chromosome_variants import (
    WHOLE_CHROMOSOME_ALT_FOR_SV_ALT,
    WHOLE_CHROMOSOME_POSITION,
    is_whole_chromosome_near_miss,
    whole_chromosome_alt,
    whole_chromosome_iscn,
    whole_chromosome_label,
    whole_chromosome_svlen,
)

# VCF spec's reference alt (our Variant.REFERENCE_ALT is "=")
VCF_REFERENCE_ALT = "."
# The symbolic alts hgvs's VCFCoordinate represents
VCF_COORDINATE_SYMBOLIC_ALTS = {VCFSymbolicAllele.DEL, VCFSymbolicAllele.DUP, VCFSymbolicAllele.INV}

HGVS_TOO_LONG_MESSAGE = "HGVS not calculated due to length"


LOCUS_PATTERN = re.compile(r"^([^:]+)\s*:\s*(\d+)[,\s]*([GATC]+)$", re.IGNORECASE)
LOCUS_NO_REF_PATTERN = re.compile(r"^([^:]+)\s*:\s*(\d+)$")
VARIANT_PATTERN = re.compile(r"^((?:chr)?(?:MT|[XYM]|\d+))\s*:\s*(\d+)[,\s]*([GATC]+)>(=|[GATC]+)$", re.IGNORECASE)
# Across a VCF's columns: "1 169519049 . T C"
VARIANT_VCF_PATTERN = re.compile(r"((?:chr)?\S*)\s+(\d+)\s+\.?\s*([GATC]+)\s+([GATC]+)", re.IGNORECASE)
# As gnomAD formats it: "1-169519049-T-C"
VARIANT_GNOMAD_PATTERN = re.compile(r"(?:chr)?(\S*)\s*-\s*(\d+)\s*-\s*([GATC]+)\s*-\s*([GATC]+)", re.IGNORECASE)
# This is our internal format for symbolic (ie <DEL>/<DUP> etc)
VARIANT_SYMBOLIC_PATTERN = re.compile(r"^((?:chr)?(?:MT|[XYM]|\d+))\s*:\s*(\d+)\s*-\s*(\d+)\s*<(DEL|DUP|INS|INV|CNV|DUP:CHROM|DEL:CHROM|CNV:CHROM)>$", re.IGNORECASE)
# Gene-level - the position is a gene id and the alt carries the partner. @see snpdb.gene_level_variants
VARIANT_GENE_LEVEL_PATTERN = re.compile(
    rf"^{GENE_LEVEL_CONTIG_NAME}\s*:\s*(\d+)\s*-\s*\d+\s*({GENE_LEVEL_ALT_PATTERN.pattern})$")
# matches anything hgvs-like before any fixes
HGVS_UNCLEANED_PATTERN = re.compile(r"(^(N[MC]_|ENST)\d+.*:|[cnmg]\.|[^:]:[cnmg]).*\d+", re.IGNORECASE)


# kwargs: old_allele, new_allele - sent after Allele.merge() moves everything across
allele_merged_signal = django.dispatch.Signal()


class Allele(FlagsMixin, PreviewModelMixin, models.Model):
    """ Genome build independent - ie GRCh37 and GRCh38 variants for same change point to same allele
        This is generally done via ClinGen Allele Registry, but sometimes that can fail.
        Linked against Variant with VariantAllele below """

    clingen_allele = models.OneToOneField(ClinGenAllele, null=True, on_delete=CASCADE)

    objects = ObjectManagerCachingRequest()

    class Meta:
        base_manager_name = 'objects'

    @classmethod
    def preview_icon(cls) -> str:
        return "fa-solid fa-a p-1 text-light border rounded bg-dark"

    @classmethod
    def preview_can_liftover(cls) -> bool:
        return True

    @property
    def preview(self) -> 'PreviewData':
        return self.preview_with(
            identifier=f"Allele ({self.pk})",
            summary_extra=[PreviewKeyValue("ClinGenAllele ID", str(self.clingen_allele) if self.clingen_allele else "Unknown")]
        )

    def get_absolute_url(self):
        # will show allele if there is one, otherwise go to variant page
        return reverse('view_allele', kwargs={"allele_id": self.id})

    def flag_type_context(self) -> FlagTypeContext:
        return FlagTypeContext.objects.get(pk="allele")

    @property
    def compact_str(self):
        if clingen := self.clingen_allele:
            return str(clingen)
        else:
            return str(self)

    @property
    def metrics_logging_key(self):
        return "allele_id", self.pk

    @cached_property
    def clingen_error(self):
        error = None
        if va := self.variantallele_set.filter(clingen_error__isnull=False).first():
            error = va.clingen_error
        return error

    def variant_alleles(self) -> QuerySet['VariantAllele']:
        return self.variantallele_set.select_related('variant__locus', 'variant__locus__contig', 'variant__locus__ref', 'variant__alt').order_by("genome_build__name")

    @cached_property
    def grch37(self) -> Optional['Variant']:
        return self.variant_for_build_optional(genome_build=GenomeBuild.grch37())

    @cached_property
    def grch38(self) -> Optional['Variant']:
        return self.variant_for_build_optional(genome_build=GenomeBuild.grch38())

    @cached_property
    def variants(self):
        return Variant.objects.filter(pk__in=self.variant_alleles().values_list('variant', flat=True))

    def variant_for_any_build(self, preferred_genome_build: GenomeBuild, best_attempt=True) -> 'Variant':
        vas = self.variant_alleles()
        va = None
        if preferred_genome_build:
            va = vas.filter(genome_build=preferred_genome_build).first()
            if not va and not best_attempt:
                raise ValueError(f'Could not find a variant in allele {self.id} for build {preferred_genome_build}')
        if not va:
            va = vas.first()
        if va:
            return va.variant
        raise ValueError(f'Could not find any variants in allele {self.id}')

    def variant_for_build_optional(self, genome_build: GenomeBuild) -> Optional['Variant']:
        if va := self.variant_alleles().filter(genome_build=genome_build).first():
            return va.variant

    def variant_for_build(self, genome_build: GenomeBuild) -> 'Variant':
        v = self.variant_for_build_optional(genome_build)
        if v is None:
            raise ValueError(f'Could not find a variant in allele {self.id} for build {genome_build}')
        return v

    def builds_with_different_variants(self, other_allele: "Allele") -> list[str]:
        """ Names of the builds where other_allele has a variant that isn't one of ours. An Allele is one
            variant per build, so these two can't be the same Allele """
        our_build_variants = set(self.variantallele_set.values_list("genome_build_id", "variant_id"))
        our_builds = {genome_build_id for genome_build_id, _ in our_build_variants}
        other_build_variants = other_allele.variantallele_set.values_list("genome_build_id", "variant_id")
        return sorted({genome_build_id for genome_build_id, variant_id in other_build_variants
                       if genome_build_id in our_builds and (genome_build_id, variant_id) not in our_build_variants})

    def merge(self, allele_linking_tool, other_allele: "Allele") -> bool:
        """ Merge other_allele into this allele. Refused when they have different variants in the same build """

        if self == other_allele:
            raise ValueError(f"Attempt to merge {self} to itself!")

        merge_log_message = f"{other_allele} merge into {self}"
        other_clingen_allele = other_allele.clingen_allele
        conflicting_builds = self.builds_with_different_variants(other_allele)
        can_merge = not conflicting_builds
        if conflicting_builds:
            merge_log_message = (f"Error performing {merge_log_message}: different variants in "
                                 f"{', '.join(conflicting_builds)}")
        elif other_clingen_allele and self.clingen_allele:
            # ClinGen has 2 IDs where it places one build's copy on an alt/patch contig, or on a paralog (#2954)
            merge_log_message += f": kept {self.clingen_allele}, {other_clingen_allele} stays on the merged allele"

        AlleleMergeLog.objects.create(old_allele=other_allele,
                                      new_allele=self,
                                      allele_linking_tool=allele_linking_tool,
                                      success=can_merge,
                                      message=merge_log_message)

        if can_merge:
            if other_clingen_allele and self.clingen_allele is None:
                # Move across ClinGen Allele (may not have been possible to retrieve in all builds)
                other_allele.clingen_allele = None
                other_allele.save()

                self.clingen_allele = other_clingen_allele
                self.save()

            if other_fc := other_allele.flag_collection:
                other_fc.flag_set.update(collection=self.flag_collection_safe)
                existing_fc_cc_names = self.flag_collection.clinicalcontext_set.values_list("name", flat=True)
                other_fc.clinicalcontext_set.exclude(name__in=existing_fc_cc_names).update(flag_collection=self.flag_collection)
                other_fc.classification_set.update(flag_collection=self.flag_collection)
            existing_allele_cc_names = self.clinicalcontext_set.values_list("name", flat=True)
            other_allele.clinicalcontext_set.exclude(name__in=existing_allele_cc_names).update(allele=self)
            # Everything else pointing at the allele we're merging away - left behind these become records
            # against an Allele with no variants (eg a tag that then can't be seen in either build - #1361)
            other_allele.varianttag_set.update(allele=self)
            other_allele.classification_set.update(allele=self)
            other_allele.importedalleleinfo_set.update(allele=self)
            other_allele.clinvarrecordcollection_set.update(allele=self)
            # AlleleLiftover is unique on (liftover, allele) - if both were in a run, ours is the record of it
            existing_liftover_ids = self.alleleliftover_set.values_list("liftover_id", flat=True)
            other_allele.alleleliftover_set.exclude(liftover_id__in=existing_liftover_ids).update(allele=self)
            for va in other_allele.variantallele_set.all():
                try:
                    # Savepoint - both alleles linking the same variant/build is normal, and an IntegrityError
                    # that isn't rolled back aborts any transaction we're running inside
                    with transaction.atomic():
                        va.allele = self
                        va.clingen_error = None  # clear any errors
                        va.allele_linking_tool = allele_linking_tool
                        va.save()
                except IntegrityError:
                    logging.warning("VariantAllele exists with allele/build/variant of %s/%s/%s - deleting this one",
                                    va.allele, va.genome_build, va.variant)
                    va.delete()

            allele_merged_signal.send_robust(sender=Allele, old_allele=other_allele, new_allele=self)

        return can_merge

    @property
    def build_names(self) -> str:
        return ", ".join(sorted(self.variantallele_set.values_list("genome_build__name", flat=True)))

    @property
    def variant_ids(self) -> list[int]:
        """ The same mutation as a variant in each build it's been linked to """
        return list(self.variantallele_set.order_by("genome_build__name").values_list("variant_id", flat=True))

    @cached_property
    def all_genome_builds(self) -> set['GenomeBuild']:
        """ Every build this allele's variants are in. Wider than the builds it's been lifted over to -
            builds that share a contig (MT, unplaced scaffolds) share the one variant """
        gbc_qs = GenomeBuildContig.objects.filter(genome_build__in=GenomeBuild.builds_with_annotation(),
                                                  contig__locus__variant__variantallele__allele=self)
        return {gbc.genome_build for gbc in gbc_qs}

    @staticmethod
    def missing_variants_for_build(genome_build) -> QuerySet['Allele']:
        alleles_with_variants_qs = Allele.objects.filter(variantallele__isnull=False)
        # distinct as the variantallele join returns an allele once per build it's already in
        return alleles_with_variants_qs.filter(~Q(variantallele__genome_build=genome_build)).distinct()

    @staticmethod
    def liftover_never_attempted_for_build(genome_build) -> QuerySet['Allele']:
        """ Alleles missing a variant in genome_build that no liftover to it has ever tried - what's left after
            a build is added. Every attempt leaves an AlleleLiftover (ClinGen records one even when skipped), so
            unlike missing_variants_for_build this empties once liftover has run, failures and all.
            EXISTS rather than joins, so it stays a cheap anti-join over snpdb_allele """
        has_variant = Exists(VariantAllele.objects.filter(allele=OuterRef("pk")))
        has_build_variant = Exists(VariantAllele.objects.filter(allele=OuterRef("pk"), genome_build=genome_build))
        liftover_attempted = Exists(AlleleLiftover.objects.filter(allele=OuterRef("pk"),
                                                                  liftover__genome_build=genome_build))
        return Allele.objects.filter(has_variant).exclude(has_build_variant).exclude(liftover_attempted)

    @staticmethod
    def failed_liftover_for_build(genome_build, conversion_tool) -> QuerySet['Allele']:
        """ Alleles still missing a variant in genome_build, where conversion_tool has already failed on them.
            Mirrors AlleleLiftover.get_failed_conversion_tools - ie exactly the alleles a retry re-attempts """
        return Allele.missing_variants_for_build(genome_build).filter(
            alleleliftover__status=ProcessingStatus.ERROR,
            alleleliftover__liftover__genome_build=genome_build,
            alleleliftover__liftover__conversion_tool=conversion_tool).distinct()

    def __str__(self):
        name = f"Allele {self.pk}"
        if self.clingen_allele:
            name += f" ({self.clingen_allele})"
        return name

    def __format__(self, format_spec: str):
        if format_spec == 'CA' and (cligen_allele := self.clingen_allele):
            return str(cligen_allele)
        else:
            return f"Allele {self.pk}"


@receiver(flag_collection_extra_info_signal, sender=FlagCollection)
def get_extra_info(flag_infos: FlagInfos, user: User, **kwargs):  # pylint: disable=unused-argument
    alleles = Allele.objects.filter(flag_collection__in=flag_infos.ids)
    allele: Allele
    for allele in alleles:
        flag_infos.set_extra_info(allele.flag_collection_id, {
            'label': f'Allele {allele.id}'
        }, source_object=allele)


class AlleleMergeLog(TimeStampedModel):
    """ Keep track of calls to Allele.merge() """
    old_allele = models.ForeignKey(Allele, related_name="old_allele_merge", on_delete=CASCADE)
    new_allele = models.ForeignKey(Allele, related_name="new_allele_merge", on_delete=CASCADE)
    allele_linking_tool = models.CharField(max_length=2, choices=AlleleConversionTool.choices)
    success = models.BooleanField(default=True)
    message = models.TextField(null=True)


@dataclass(frozen=True)
class GenomicCoordinates:
    """ A location on the genome - a contig and a range on it, optionally stranded.
        start/end are stored and displayed as-is, in whatever convention the caller uses (the codebase
        keeps genomic coordinates 1-based). Like VariantCoordinate, the string is the raw coordinates
        with no 'humanizing' offset, so it round-trips into search. """
    contig: Contig
    chrom: str
    start: int
    end: int
    strand: Optional[str] = None

    @property
    def coordinates(self) -> str:
        location = f"{self.chrom}:{self.start}-{self.end}"
        if self.strand:
            location += f" ({self.strand})"
        return location

    def __str__(self):
        return self.coordinates


class VariantCoordinate(FormerTuple, pydantic.BaseModel):
    """ This stores coordinates, when you want to use it, be sure to call either:
            * as_external_explicit() - if you want to interface with eg VCF
            * as_internal_symbolic() - to store in internal Database
    """
    chrom: str
    position: int
    ref: str
    alt: str
    svlen: Optional[int] = None

    @field_validator('svlen')
    @classmethod
    def validate_svlen(cls, value):
        if value is not None and settings.VARIANT_SYMBOLIC_ALT_ENABLED is False:
            raise ValueError('Symbolic variants disabled via settings.')
        return value

    @field_validator('chrom')
    @classmethod
    def validate_gene_level(cls, value):
        if value == GENE_LEVEL_CONTIG_NAME and settings.VARIANT_GENE_LEVEL_ENABLED is False:
            raise ValueError('Gene-level variants disabled via settings.')
        return value

    @property
    def as_tuple(self) -> tuple:
        return self.chrom, self.position, self.ref, self.alt, self.svlen

    @property
    def end(self) -> int:
        """
            This corresponds to VCF INFO["END"] which is defined in spec as:

            END position of the longest variant described in this record. The END of each allele is defined as:
                * Non-symbolic alleles: POS + length of REF allele − 1.
                * <INS> symbolic structural variant alleles: POS + length of REF allele − 1.
                * <DEL>, <DUP>, <INV>, and <CNV> symbolic structural variant alleles:, POS + SVLEN
        """
        if self.is_symbolic:
            # We don't support <INV> so don't need to worry about it
            return self.position + abs(self.svlen)
        return self.position + len(self.ref) - 1

    def __lt__(self, other):
        return self.as_tuple < other.as_tuple

    def __str__(self):
        return self.format()

    def __hash__(self):
        return self.as_tuple.__hash__()

    def format(self):
        if Sequence.allele_is_symbolic(self.alt):
            # Formatting is used in error messages, so tolerate a missing svlen
            range_end = self.position + abs(self.svlen or 0)
            return f"{self.chrom}:{self.position}-{range_end} {self.alt}"
        else:
            return f"{self.chrom}:{self.position} {self.ref}>{self.alt}"

    def format_short(self, max_seq_length: int = 20) -> str:
        """ Format with truncated ref/alt sequences, suitable for logging """
        if Sequence.allele_is_symbolic(self.alt):
            return self.format()

        def _truncate(seq: str) -> str:
            if len(seq) <= max_seq_length:
                return seq
            return f"{seq[:max_seq_length]}...({len(seq)}bp)"

        return f"{self.chrom}:{self.position} {_truncate(self.ref)}>{_truncate(self.alt)}"

    @staticmethod
    def from_variant_match(match, genome_build: Optional[GenomeBuild] = None):
        chrom = match.group(1)
        if genome_build:
            chrom = format_chrom(chrom, genome_build.reference_fasta_has_chr)
        position = int(match.group(2))
        ref = match.group(3)
        alt = match.group(4)
        vc = VariantCoordinate.from_explicit_no_svlen(chrom, position, ref, alt)
        return vc.as_internal_canonical_form(genome_build)

    @staticmethod
    def from_symbolic_match(match, genome_build):
        chrom, start, range_end, alt = match.groups()
        chrom = format_chrom(chrom, genome_build.reference_fasta_has_chr)
        alt = alt.upper()
        start = int(start)
        range_end = int(range_end)
        if range_end < start + 1:
            raise ValueError("End coordinate must be at least 1 base after start")

        if alt == "DEL":
            svlen = start - range_end
        else:
            svlen = range_end - start
        alt = "<" + alt + ">"  # captured what was inside of brackets ie <()>
        contig_sequence = genome_build.genome_fasta.fasta[chrom]
        # 0-based
        ref = contig_sequence[start-1:start].upper()
        vc = VariantCoordinate(chrom=chrom, position=start, ref=ref, alt=alt, svlen=svlen)
        return vc.as_internal_canonical_form(genome_build)

    @staticmethod
    def from_gene_level_match(match) -> 'VariantCoordinate':
        """ No genome build involved - a gene-level coordinate is the same on every build, and there
            is no reference to read. The alt is upper-cased like every other Sequence, so a splice
            label written in its display case is the same coordinate. @see snpdb.gene_level_variants """
        # Explicit group numbers - the alt sub-pattern brings its own groups along
        return VariantCoordinate(chrom=GENE_LEVEL_CONTIG_NAME, position=int(match.group(1)),
                                 ref=GENE_LEVEL_REF, alt=match.group(2).upper(), svlen=GENE_LEVEL_SVLEN)

    @staticmethod
    def from_string(variant_string: str, genome_build):
        """ Pass in genome build to be able to set REF from symbolic (will be N otherwise) """
        if full_match := VARIANT_PATTERN.fullmatch(variant_string):
            return VariantCoordinate.from_variant_match(full_match, genome_build)
        elif full_match := VARIANT_SYMBOLIC_PATTERN.fullmatch(variant_string):
            return VariantCoordinate.from_symbolic_match(full_match, genome_build)
        elif full_match := VARIANT_GENE_LEVEL_PATTERN.fullmatch(variant_string):
            return VariantCoordinate.from_gene_level_match(full_match)
        regex_patterns = ", ".join(str(s) for s in (VARIANT_PATTERN, VARIANT_SYMBOLIC_PATTERN,
                                                    VARIANT_GENE_LEVEL_PATTERN))
        raise ValueError(f"{variant_string=} did not match against {regex_patterns=}")

    @staticmethod
    def from_explicit_no_svlen(chrom: str, position: int, ref: str, alt: str) -> 'VariantCoordinate':
        """ Initialise w/o providing an end """

        ref = ref.strip().upper()
        alt = alt.strip().upper()
        if Sequence.allele_is_symbolic(alt):
            raise ValueError("Must pass 'svlen' when using symbolic alt")
        return VariantCoordinate(chrom=chrom, position=position, ref=ref, alt=alt)

    @property
    def is_symbolic(self):
        return Sequence.allele_is_symbolic(self.alt)

    @property
    def unsupported_symbolic_alt_message(self) -> Optional[str]:
        """ VCF import keeps only VARIANT_SYMBOLIC_ALT_VALID_TYPES (vcf_clean_alts), and a manual variant is
            created by import, so a symbolic variant with any other alt can never be created (#2119) """
        valid_types = settings.VARIANT_SYMBOLIC_ALT_VALID_TYPES
        if self.is_symbolic and not self.is_gene_level and self.alt not in valid_types:
            return f"{self.alt} variants are not supported - a symbolic variant must be one of {', '.join(sorted(valid_types))}"
        return None

    @property
    def is_whole_chromosome(self) -> bool:
        """ Coordinate-level twin of Variant.is_whole_chromosome - @see snpdb.whole_chromosome_variants """
        return self.alt in WHOLE_CHROMOSOME_ALTS

    @property
    def is_gene_level(self) -> bool:
        """ Coordinate-level twin of Variant.is_gene_level - keyed on the alt, since a bare coordinate
            has no contig role to read. No coordinate means nothing can be read off a reference """
        return GeneLevelSymbolicAlt.parse(self.alt) is not None

    @property
    def can_be_made_explicit(self) -> bool:
        """ <CNV> (copy-number-variable region) and <INS> have no unambiguous explicit ref/alt
            expansion (cf. Variant.can_make_g_hgvs), so as_external_explicit() will raise for them.
            Their external VCF representation stays symbolic. Gene-level alts have no reference
            sequence at all. """
        if not self.is_symbolic:
            return True
        return self.alt in VCF_COORDINATE_SYMBOLIC_ALTS

    @property
    def symbolic_hgvs_interval(self) -> Optional[tuple[int, int]]:
        """ 1-based inclusive interval the symbolic alt spans, ready to hand to HGVS.
            <DEL>/<DUP> carry the VCF padding base at position; <INV> starts on it.
            None for anything with no ranged HGVS form - <CNV>, <INS>, gene-level and
            every explicit coordinate - which have to go through as_external_explicit() """
        if not self.is_symbolic or self.svlen is None:
            return None
        if self.alt in {VCFSymbolicAllele.DEL, VCFSymbolicAllele.DUP}:
            return self.position + 1, self.end
        if self.alt == VCFSymbolicAllele.INV:
            return self.position, self.end
        return None

    def calculated_reference(self, genome_build) -> str:
        contig_sequence = genome_build.genome_fasta.fasta[self.chrom]
        # reference sequence is 0-based
        ref_sequence = contig_sequence[self.position - 1:self.end]
        return ref_sequence.upper()

    def as_external_explicit(self, genome_build) -> 'VariantCoordinate':
        """ explicit ref/alt """
        if self.is_gene_level:
            raise ValueError(f"{self} is gene-level - it has no coordinate to read a reference from")

        if self.is_symbolic:
            babelfish = get_genome_babelfish(genome_build)
            explicit = babelfish.vcf_coordinate_as_explicit(self.as_vcf_coordinate(genome_build))
            return VariantCoordinate(chrom=self.chrom, position=explicit.position, ref=explicit.ref, alt=explicit.alt)

        if self.alt == Variant.REFERENCE_ALT:
            # Convert from our internal format (alt='=' for ref) to explicit
            alt = self.ref
        else:
            alt = self.alt
        return VariantCoordinate(chrom=self.chrom, position=self.position, ref=self.ref, alt=alt)

    @property
    def max_sequence_length(self) -> int:
        if self.is_symbolic:
            return abs(self.svlen)
        else:
            return max(len(self.ref), len(self.alt))

    def hgvs_skip_reason(self, max_sequence_length: int) -> Optional[str]:
        """ Why no HGVS is calculated for this coordinate, or None when one can be. Annotation stores no HGVS
            for these, so it is also what a page shows in place of one.
            The limit caps reading sequence out of the reference - symbolic DEL/DUP/INV are HGVS from
            coordinates alone (#1571), so it only applies to coordinates carrying explicit sequence """
        if not self.can_be_made_explicit:
            return f"{self.alt} has no HGVS representation"
        if self.symbolic_hgvs_interval is None and self.max_sequence_length > max_sequence_length:
            return HGVS_TOO_LONG_MESSAGE
        return None

    def as_internal_symbolic(self, genome_build: GenomeBuild) -> 'VariantCoordinate':
        """ Internal format - a del, dup or inv of at least VARIANT_SYMBOLIC_ALT_SIZE becomes <DEL>/<DUP>/<INV>
            (an inv only when strictly longer - from_vcf_coordinate), and a reference alt becomes '=' """
        if self.is_symbolic:
            return self
        if self.alt in (Variant.REFERENCE_ALT, self.ref):
            return VariantCoordinate(chrom=self.chrom, position=self.position, ref=self.ref,
                                     alt=Variant.REFERENCE_ALT)

        babelfish = get_genome_babelfish(genome_build)
        vcf_coordinate = babelfish.vcf_coordinate_as_symbolic(self.as_vcf_coordinate(genome_build),
                                                              min_length=settings.VARIANT_SYMBOLIC_ALT_SIZE)
        if vcf_coordinate.is_symbolic:
            return VariantCoordinate.from_vcf_coordinate(vcf_coordinate, genome_build)
        return VariantCoordinate(chrom=self.chrom, position=self.position, ref=self.ref, alt=self.alt)

    def as_internal_canonical_form(self, genome_build: GenomeBuild) -> 'VariantCoordinate':
        """ Make sure we only have 1 representation for a variant - symbolic only at or beyond
            VARIANT_SYMBOLIC_ALT_SIZE (as_internal_symbolic), otherwise explicit where it can be, a
            symbolic svlen with its canonical sign (canonical_svlen), and a whole chromosome gained or
            lost as its whole-chromosome coordinate (@see snpdb.whole_chromosome_variants) """
        if not self.is_symbolic:
            return self.as_internal_symbolic(genome_build)
        if whole_chromosome := self._as_whole_chromosome(genome_build):
            return whole_chromosome
        if self.can_be_made_explicit and abs(self.svlen) < settings.VARIANT_SYMBOLIC_ALT_SIZE:
            return self.as_external_explicit(genome_build)
        canonical_svlen = self.canonical_svlen(self.alt, self.svlen)
        if canonical_svlen != self.svlen:
            return VariantCoordinate(chrom=self.chrom, position=self.position, ref=self.ref, alt=self.alt,
                                     svlen=canonical_svlen)
        return self

    def _as_whole_chromosome(self, genome_build: GenomeBuild) -> Optional['VariantCoordinate']:
        """ The whole-chromosome coordinate for a whole-chromosome alt (re-anchored, so it is idempotent) or a
            <DUP>/<DEL> spanning the chromosome, None for anything else """
        if self.svlen is None:
            return None
        if self.is_whole_chromosome:
            alt = self.alt
        elif self.alt in WHOLE_CHROMOSOME_ALT_FOR_SV_ALT and (contig := genome_build.chrom_contig_mappings.get(self.chrom)):
            alt = whole_chromosome_alt(self.alt, self.position, self.end,
                                       Cytoband.get_whole_chromosome_span(genome_build, contig))
        else:
            return None
        if alt is None:
            return None
        # A record at position 1 has already had its ref checked against the fasta (bcftools norm --check-ref)
        ref = self.ref if self.position == WHOLE_CHROMOSOME_POSITION else None
        whole_chromosome = VariantCoordinate.whole_chromosome(genome_build, self.chrom, alt, ref=ref)
        return self if whole_chromosome == self else whole_chromosome

    def is_whole_chromosome_near_miss(self, genome_build: GenomeBuild) -> bool:
        """ A <DUP>/<DEL> covering most of its chromosome without being whole-chromosome -
            @see snpdb.whole_chromosome_variants.is_whole_chromosome_near_miss """
        if self.svlen is None or not (contig := genome_build.chrom_contig_mappings.get(self.chrom)):
            return False
        return is_whole_chromosome_near_miss(self.alt, self.position, self.end,
                                             Cytoband.get_whole_chromosome_span(genome_build, contig))

    @staticmethod
    def whole_chromosome(genome_build: GenomeBuild, chrom: str, alt: str,
                         ref: Optional[str] = None) -> 'VariantCoordinate':
        """ The one coordinate of a whole-chromosome gain or loss - @see snpdb.whole_chromosome_variants.
            ref defaults to the fasta's base at position 1 """
        contig = genome_build.chrom_contig_mappings[chrom]
        if ref is None:
            ref = genome_build.genome_fasta.fasta[chrom][0:WHOLE_CHROMOSOME_POSITION].upper()
        return VariantCoordinate(chrom=chrom, position=WHOLE_CHROMOSOME_POSITION, ref=ref, alt=alt,
                                 svlen=whole_chromosome_svlen(contig.length))

    @staticmethod
    def canonical_svlen(alt: str, svlen: Optional[int]) -> Optional[int]:
        """ A <DEL>'s svlen is stored negative (VCF 4.3) unless VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE, when
            every svlen is positive. A <DEL> imported with END but no SVLEN used to come out positive (#1340) """
        if svlen is None:
            return None
        if settings.VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE:
            return abs(svlen)
        if alt == VCFSymbolicAllele.DEL:
            return -abs(svlen)
        return svlen

    def as_vcf_coordinate(self, genome_build: GenomeBuild) -> VCFCoordinate:
        """ hgvs's VCF-spec form, for Babelfish, on the contig's RefSeq accession rather than our chrom name.
            We store an <INV> from its first inverted base, so it gains the VCF padding base, and our reference
            alt '=' becomes '.'. <CNV>, <INS> and gene-level alts have no VCFCoordinate form, so raise ValueError """
        if self.is_gene_level:
            raise ValueError(f"{self} is gene-level - it has no VCF coordinate")
        ac = genome_build.convert_chrom_to_contig_accession(self.chrom)
        if not self.is_symbolic:
            alt = VCF_REFERENCE_ALT if self.alt == Variant.REFERENCE_ALT else self.alt
            return VCFCoordinate(ac, self.position, self.ref, alt)

        if self.alt not in VCF_COORDINATE_SYMBOLIC_ALTS:
            raise ValueError(f"{self}: symbolic alt '{self.alt}' has no VCF coordinate")
        if self.svlen is None:
            raise ValueError(f"{self} has 'svlen' = None")
        position = self.position
        ref = self.ref
        if self.alt == VCFSymbolicAllele.INV:
            position -= 1
            ref = genome_build.genome_fasta.fasta[self.chrom][position - 1:position].upper()
        return VCFCoordinate(ac, position, ref, self.alt, end=self.end)

    @staticmethod
    def from_vcf_coordinate(vcf_coordinate: VCFCoordinate, genome_build: GenomeBuild) -> 'VariantCoordinate':
        """ The inverse of as_vcf_coordinate. We store an <INV> symbolically only when strictly longer than
            VARIANT_SYMBOLIC_ALT_SIZE (Babelfish's threshold is >=), so a shorter one is expanded. VCFCoordinate's
            svlen is always positive; a <DEL>'s is stored negative unless VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE
            (VCF 4.4's sign, #1344) """
        chrom = genome_build.chrom_contig_mappings[vcf_coordinate.ac].name
        alt = vcf_coordinate.alt.upper()
        if not vcf_coordinate.is_symbolic:
            if alt == VCF_REFERENCE_ALT:
                alt = Variant.REFERENCE_ALT
            return VariantCoordinate(chrom=chrom, position=vcf_coordinate.position,
                                     ref=vcf_coordinate.ref.upper(), alt=alt)

        if alt not in VCF_COORDINATE_SYMBOLIC_ALTS:
            raise ValueError(f"{vcf_coordinate}: symbolic alt '{alt}' has no VariantCoordinate conversion")
        if alt == VCFSymbolicAllele.INV:
            if vcf_coordinate.end - vcf_coordinate.position <= settings.VARIANT_SYMBOLIC_ALT_SIZE:
                explicit = get_genome_babelfish(genome_build).vcf_coordinate_as_explicit(vcf_coordinate)
                return VariantCoordinate.from_vcf_coordinate(explicit, genome_build)
            position = vcf_coordinate.position + 1
            ref = genome_build.genome_fasta.fasta[chrom][position - 1:position]
            svlen = vcf_coordinate.end - position
        else:
            position = vcf_coordinate.position
            ref = vcf_coordinate.ref
            svlen = vcf_coordinate.svlen
            if alt == VCFSymbolicAllele.DEL and not settings.VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE:
                svlen = -svlen
        return VariantCoordinate(chrom=chrom, position=position, ref=ref.upper(), alt=alt, svlen=svlen)

    def as_contig_accession(self, genome_build: GenomeBuild) -> 'VariantCoordinate':
        contig = genome_build.chrom_contig_mappings[self.chrom]
        return VariantCoordinate(chrom=contig.refseq_accession,
                                 position=self.position, ref=self.ref, alt=self.alt, svlen=self.svlen)


class Sequence(models.Model):
    """
        We want to guarantee seq is unique (so Locus/Variant can have unique constraints)
        Postgres by default uses indexes for constraints, and large TextFields give error of:
        "index row requires x bytes, maximum size is 8191"

        The easiest solution is to md5sum seq and make the constraint on that. Another possible solution is to use
        Gist indexes but that requires installing the btree_gist extension (requires postgres Admin rights).
        Django 3 has ExclusionConstraint, Postgres contrib has BtreeGistExtension to add via migration

        Note: Even after the introduction of symbolic alts, there are still some really long sequences in here (~10kb)
        due to large substitutions which we don't represent symbolically. Annotation routes variants with a long
        explicit alt to the SV pipeline via alt__in (Sequence where Length(seq) >= N); the expression index gives
        the planner statistics for that filter so the subplan stays hashed however many sequences there are (#2635)
    """
    seq = models.TextField()
    seq_sha256_hash = models.TextField(null=True, unique=True)

    class Meta:
        indexes = [
            models.Index(Length("seq"), name="snpdb_sequence_seq_length_idx"),
        ]

    def save(self, force_insert=False, force_update=False, using=None, update_fields=None):
        if not self.seq_sha256_hash:
            self.seq_sha256_hash = sha256sum_str(self.seq)
        super().save(force_insert=force_insert, force_update=force_update, using=using, update_fields=update_fields)

    @staticmethod
    def abbreviate(s: str, max_length: int = 20):
        if len(s) > max_length:
            s = f"{s[:3]}...{s[-3:]}"
        return s

    def __len__(self) -> int:
        return len(self.seq)

    def __str__(self):
        return self.abbreviate(self.seq)

    @staticmethod
    def get_pk_by_seq(q=None):
        qs = Sequence.objects.all()
        if q:
            qs = qs.filter(q)
        return dict(qs.values_list("seq", "pk"))

    @staticmethod
    def allele_is_symbolic(seq: Union[str, 'Sequence']) -> bool:
        return seq.startswith("<") and seq.endswith(">")

    @property
    def is_standard_sequence(self) -> bool:
        """ only contains G/A/T/C/N """
        return not re.match(r"[^GATCN]", self.seq)

    @property
    def is_symbolic(self) -> bool:
        return self.allele_is_symbolic(self.seq)

    def startswith(self, prefix: str) -> bool:
        """ To match str method, so allele_is_symbolic works above """
        return self.seq.startswith(prefix)


def _lookup_base_and_reference_sequence_ids() -> dict[str, int]:
    return Sequence.get_pk_by_seq(Q(seq__in=[*Variant.BASES, Variant.REFERENCE_ALT]))


@lru_cache
def _cached_base_and_reference_sequence_ids() -> dict[str, int]:
    return _lookup_base_and_reference_sequence_ids()


def get_base_and_reference_sequence_ids() -> dict[str, int]:
    """ pks of the single base sequences and of the reference alt - the variant type filters compare
        these against Variant.alt_id / Locus.ref_id rather than joining snpdb_sequence to test seq, which
        collapses the planner's row estimate and costs the streaming plan (#1887).

        Sequence rows are never deleted, so the pks are cached - except under test, where each
        database builds its own (@see library.guardian_utils.admin_bot). A database that doesn't have
        them all yet (nothing imported) is looked up again rather than cached as missing """
    if settings.UNIT_TEST:
        return _lookup_base_and_reference_sequence_ids()
    sequence_ids = _cached_base_and_reference_sequence_ids()
    if len(sequence_ids) <= len(Variant.BASES):
        _cached_base_and_reference_sequence_ids.cache_clear()
        sequence_ids = _lookup_base_and_reference_sequence_ids()
    return sequence_ids


_LONG_COORDINATE_SEQUENCE = re.compile(r'[ACGTN]{21,}')  # longer than Sequence.abbreviate shows in full


def abbreviate_variant_coordinate(variant_string: Optional[str]) -> Optional[str]:
    """ A stored "chrom:pos ref>alt" with each long ref/alt shortened as Sequence.abbreviate does
        (17:43057062 T>TTT...TAG), for display only - matches Variant.format_tuple(abbreviate=True) (#2612) """
    if not variant_string:
        return variant_string
    return _LONG_COORDINATE_SEQUENCE.sub(lambda m: Sequence.abbreviate(m.group(0)), variant_string)


class Locus(models.Model):
    """ 1 per line in a VCF file (multiple Variants with different alt alleles point to the same locus)
        There is only 1 Locus for a given chrom/position/ref per database (handled via insertion queues) """

    contig = models.ForeignKey(Contig, on_delete=CASCADE)
    position = models.IntegerField(db_index=True)
    ref = models.ForeignKey(Sequence, on_delete=CASCADE)

    class Meta:
        unique_together = ("contig", "position", "ref")

    @property
    def chrom(self):
        return self.contig.name

    def __str__(self):
        return f"{self.chrom}:{self.position} {self.ref}"


class Variant(PreviewModelMixin, models.Model):
    """ Variants represent the different alleles at a locus
        Usually 2+ per line in a VCF file (ref + >= 1 alts pointing to the same locus for the row)
        There is only 1 Variant for a given locus/alt per database (handled via insertion queues)

        Gene-level events (gene fusions) are also stored as Variants, on a contig that isn't a
        sequence and with a gene ID in place of a coordinate. That is not what you'd expect here -
        @see snpdb.gene_level_variants before touching anything guarded by get_gene_level_q() """

    REFERENCE_ALT = "="
    BASES = "GATC"
    _REGEX_2_PLUS_BASES = "^[GATC]{2,}$"

    locus = models.ForeignKey(Locus, on_delete=CASCADE)
    alt = models.ForeignKey(Sequence, on_delete=CASCADE)
    # end is a calculated field, but we store as an optimisation for overlap queries (start = locus.position)
    end = models.IntegerField()
    svlen = models.IntegerField(null=True, blank=True)  # For symbolic variants, difference in length between REF and ALT alleles

    class Meta:
        unique_together = ("locus", "alt", "svlen")  # Possible to have eg CNV with same alt = <INS> but diff end

    @classmethod
    def preview_icon(cls) -> str:
        return "fa-solid fa-v p-1 text-light border rounded bg-dark"

    @classmethod
    def preview_can_liftover(cls) -> bool:
        return True

    @property
    def preview(self) -> PreviewData:
        return self.preview_with(identifier=self.abbreviated_string, identifier_tooltip=self.abbreviated_string_tooltip)

    @staticmethod
    def get_chrom_q(chrom):
        return Q(locus__contig__name__iexact=chrom) | Q(locus__contig__ucsc_name__iexact=chrom)

    @staticmethod
    def get_contigs_q(genome_build: GenomeBuild) -> Q:
        """ Restrict to contigs in a genome build.

            A build's contigs are a small fixed set, so this is an IN list rather than a join through
            GenomeBuildContig - the join collapses the planner's row estimate to 1 and it can end up
            re-scanning the whole variant side once per contig (#1720) """
        return Q(locus__contig_id__in=genome_build.contig_ids)

    @staticmethod
    def get_reference_q() -> Q:
        """ On alt_id rather than alt__seq, which joins snpdb_sequence (#1887) """
        reference_id = get_base_and_reference_sequence_ids().get(Variant.REFERENCE_ALT)
        if reference_id is None:
            return Q(pk__isnull=True)  # No reference alt sequence, so no reference variants
        return Q(alt_id=reference_id)

    @staticmethod
    def get_no_reference_q() -> Q:
        return ~Variant.get_reference_q()

    @staticmethod
    def get_snp_q() -> Q:
        return Q(locus__ref__seq__in=Variant.BASES) & Q(alt__seq__in=Variant.BASES)

    @staticmethod
    def get_insertion_q() -> Q:
        return Q(locus__ref__seq__in=Variant.BASES) & Q(alt__seq__regex=Variant._REGEX_2_PLUS_BASES)

    @staticmethod
    def get_deletion_q() -> Q:
        return Q(locus__ref__seq__regex=Variant._REGEX_2_PLUS_BASES) & Q(alt__seq__in=Variant.BASES)

    @staticmethod
    def get_indel_q() -> Q:
        return Variant.get_insertion_q() | Variant.get_deletion_q()

    @staticmethod
    def get_complex_subsitution_q() -> Q:
        return Q(locus__ref__seq__regex=Variant._REGEX_2_PLUS_BASES) & Q(alt__seq__regex=Variant._REGEX_2_PLUS_BASES)

    @staticmethod
    def get_symbolic_q() -> Q:
        return Q(svlen__isnull=False)

    @staticmethod
    def get_length_expression() -> Greatest:
        """ A variant's length however it is represented: abs(svlen) for a symbolic alt, the longer of ref and
            alt for explicit sequence (GREATEST skips the NULL svlen of an explicit variant) """
        return Greatest(Abs("svlen"), Length("locus__ref__seq"), Length("alt__seq"))

    @staticmethod
    def get_gene_level_q(path_to_variant: str = "") -> Q:
        """ Events with no coordinate (gene fusions) - @see snpdb.gene_level_variants.
            The single predicate for "keep this away from anything that reads a reference
            sequence"; is_gene_level is the instance-level twin.
            path_to_variant walks from another model, e.g. "classification__allele_info__matched_variant__" """
        return Q(**{f"{path_to_variant}locus__contig__role": SequenceRole.VG_GENE_LEVEL_FAKE_CONTIG})

    @staticmethod
    def get_no_g_hgvs_q(path_to_variant: str = "") -> Q:
        """ Symbolic alts HGVS has no way to write (<CNV>, <INS>, whole chromosome, gene-level) - the queryset
            twin of not can_make_g_hgvs. alt_id IN (subquery) rather than a join to Sequence (#1887) """
        hgvs_symbolic_alts = Sequence.objects.filter(seq__in=VCF_COORDINATE_SYMBOLIC_ALTS)
        return Q(**{f"{path_to_variant}svlen__isnull": False}) & ~Q(**{f"{path_to_variant}alt__in": hgvs_symbolic_alts})

    @cached_property
    def is_gene_level(self) -> bool:
        """ @see snpdb.gene_level_variants, and get_gene_level_q for the queryset form """
        return self.locus.contig.is_gene_level

    @staticmethod
    def get_whole_chromosome_q(path_to_variant: str = "") -> Q:
        """ A whole chromosome gained or lost - @see snpdb.whole_chromosome_variants. alt_id IN (subquery)
            rather than a join to Sequence (#1887) """
        return Q(**{f"{path_to_variant}alt__in": Sequence.objects.filter(seq__in=WHOLE_CHROMOSOME_ALTS)})

    @property
    def is_whole_chromosome(self) -> bool:
        """ @see snpdb.whole_chromosome_variants, and get_whole_chromosome_q for the queryset form """
        return self.alt.seq in WHOLE_CHROMOSOME_ALTS

    @property
    def whole_chromosome_iscn(self) -> Optional[str]:
        """ "+21" / "-X" for a whole-chromosome variant, else None - @see snpdb.whole_chromosome_variants """
        return whole_chromosome_iscn(self.locus.contig.name, self.alt.seq)

    @property
    def whole_chromosome_label(self) -> Optional[str]:
        """ "+21 GAIN" for a whole-chromosome variant, else None - its name where HGVS would be """
        return whole_chromosome_label(self.locus.contig.name, self.alt.seq)

    @staticmethod
    def annotate_variant_string(qs, name="variant_string", path_to_variant=""):
        """ Return a "1:123321 G>C" style string in a query """
        kwargs = {name: Concat(f"{path_to_variant}locus__contig__name", Value(":"),
                               f"{path_to_variant}locus__position", Value(" "),
                               f"{path_to_variant}locus__ref__seq", Value(">"),
                               f"{path_to_variant}alt__seq", output_field=TextField())}
        return qs.annotate(**kwargs)

    @staticmethod
    def validate(genome_build, chrom, position) -> list[str]:
        errors = []
        try:
            contig = genome_build.chrom_contig_mappings[chrom]
            position = int(position)
            if not (0 < position <= contig.length):
                errors.append(f'position "{position}" is outside contig "{contig}" length={contig.length}')
        except KeyError:
            errors.append(f"Chromsome/contig '{chrom}' not a valid in genome build {genome_build}")
        return errors

    @staticmethod
    def format_tuple(chrom, position, ref, alt, svlen, abbreviate=False) -> str:
        if abbreviate and not Sequence.allele_is_symbolic(alt):
            ref = Sequence.abbreviate(ref)
            alt = Sequence.abbreviate(alt)
        # Formatting only - a stored row still displays after a setting turns its kind of variant off
        vc = VariantCoordinate.model_construct(chrom=chrom, position=position, ref=ref, alt=alt, svlen=svlen)
        return vc.format()

    @staticmethod
    def get_from_string(variant_string: str, genome_build: GenomeBuild) -> Optional['Variant']:
        variant_coordinate = VariantCoordinate.from_string(variant_string, genome_build)
        try:
            return Variant.get_from_variant_coordinate(variant_coordinate, genome_build)
        except Variant.DoesNotExist:
            return None

    @staticmethod
    def qs_from_variant_coordinate(variant_coordinate: VariantCoordinate, genome_build: GenomeBuild) -> QuerySet['Variant']:
        variant_coordinate = variant_coordinate.as_internal_symbolic(genome_build)
        # Resolving the contig up front drops the join through GenomeBuildContig (@see #1720) and puts the
        # filter on the leading edge of the snpdb_locus (contig, position, ref) unique index
        contig = genome_build.chrom_contig_mappings.get(variant_coordinate.chrom)
        if contig is None:
            return Variant.objects.none()
        return Variant.objects.filter(locus__contig=contig,
                                      locus__position=variant_coordinate.position,
                                      locus__ref__seq=variant_coordinate.ref,
                                      alt__seq=variant_coordinate.alt,
                                      svlen=variant_coordinate.svlen)

    @staticmethod
    def get_from_variant_coordinate(variant_coordinate: VariantCoordinate, genome_build: GenomeBuild) -> 'Variant':
        return Variant.qs_from_variant_coordinate(variant_coordinate, genome_build).get()

    @cached_property
    def genome_builds(self) -> set['GenomeBuild']:
        gbc_qs = GenomeBuildContig.objects.filter(genome_build__in=GenomeBuild.builds_with_annotation(),
                                                  contig__locus__variant=self)
        return {gbc.genome_build for gbc in gbc_qs}

    @cached_property
    def all_build_variants(self) -> list['Variant']:
        """ The same mutation in every build it's been linked to, this variant first.

            A Variant is per-build, so the others come via the allele. Builds that share a contig
            (MT, unplaced scaffolds) share the one variant, so this can be shorter than all_genome_builds """
        variants = [self]
        if allele := self.allele:
            variants += [va.variant for va in allele.variant_alleles() if va.variant_id != self.pk]
        return variants

    @cached_property
    def all_genome_builds(self) -> set['GenomeBuild']:
        """ Every build this mutation is in - genome_builds is only the builds sharing this variant's contig """
        if allele := self.allele:
            return allele.all_genome_builds
        return self.genome_builds

    @property
    def ordered_genome_builds(self) -> list['GenomeBuild']:
        """ genome_builds by name - iterating the set itself gives a different order in each process """
        return sorted(self.genome_builds, key=lambda gb: gb.name)

    @property
    def any_genome_build(self) -> GenomeBuild:
        """ Variants on a contig builds share (MT) are in several builds - the same one every time """
        return self.ordered_genome_builds[0]

    def preferred_genome_build(self, genome_build: Optional[GenomeBuild]) -> GenomeBuild:
        """ genome_build (e.g. the user's) if this variant is in it, otherwise any_genome_build """
        if genome_build in self.genome_builds:
            return genome_build
        return self.any_genome_build

    @cached_property
    def coordinate(self) -> VariantCoordinate:
        locus = self.locus
        contig = locus.contig
        # A stored row was validated on the way in - @see format_tuple
        return VariantCoordinate.model_construct(chrom=contig.name, position=locus.position,
                                                 ref=locus.ref.seq, alt=self.alt.seq, svlen=self.svlen)

    @staticmethod
    def is_ref_alt_reference(ref, alt):
        return alt in (ref, '.')

    @property
    def is_reference(self) -> bool:
        return self.alt.seq == self.REFERENCE_ALT

    @property
    def is_standard_variant(self) -> bool:
        """ Variant alt sequence is standard [GATCN] (ie not special or reference) """
        # locus.ref should always be standard...
        return self.alt.is_standard_sequence

    @property
    def is_indel(self) -> bool:
        return self.is_insertion or self.is_deletion

    @property
    def is_insertion(self) -> bool:
        if self.alt.is_symbolic:
            return self.alt.seq == "<INS>"
        return self.alt.seq != Variant.REFERENCE_ALT and len(self.locus.ref.seq) < len(self.alt.seq)

    @property
    def is_deletion(self) -> bool:
        if self.alt.is_symbolic:
            return self.alt.seq == VCFSymbolicAllele.DEL
        return self.alt.seq != Variant.REFERENCE_ALT and len(self.locus.ref.seq) > len(self.alt.seq)

    @property
    def is_symbolic(self) -> bool:
        return self.locus.ref.is_symbolic or self.alt.is_symbolic

    @property
    def can_make_g_hgvs(self) -> bool:
        """ Can't form ones with some symbolic variants (eg <INS>) - get_no_g_hgvs_q for the queryset form """
        return self.coordinate.can_be_made_explicit

    @property
    def _clingen_allele_size(self) -> int:
        if self.is_symbolic:
            allele_size = abs(self.svlen)
            # Bug in ClinGenAlleleRegistry - dup seems to calculate max size wrong leading to a
            # max size of 5k, @see https://github.com/BRL-BCM/Allele-Registry/issues/6
            if self.alt.seq == VCFSymbolicAllele.DUP:
                allele_size *= 2
        else:
            allele_size = len(self.locus.ref.seq) + len(self.alt.seq)
        return allele_size

    def clingen_allele_skip_reason(self) -> Optional[str]:
        """Return why ClinGen should be skipped for this variant, or None if it can be used."""
        if self.is_gene_level:
            # ClinGen registers coordinates, and there isn't one - @see snpdb.gene_level_variants
            return f"Gene-level variant {self.alt} has no coordinate, so cannot be registered"
        if not self.can_make_g_hgvs:
            return f"Symbolic variant {self.alt} cannot form g.HGVS (only DEL/DUP/INV supported)"
        size = self._clingen_allele_size
        if size > ClinGenAllele.CLINGEN_ALLELE_MAX_ALLELE_SIZE:
            return f"Variant too large for ClinGen ({size:,} bp > {ClinGenAllele.CLINGEN_ALLELE_MAX_ALLELE_SIZE:,} bp limit)"
        return None

    @property
    def can_have_clingen_allele(self) -> bool:
        return self.clingen_allele_skip_reason() is None

    @property
    def can_have_annotation(self) -> bool:
        return not self.is_reference

    @property
    def can_have_c_hgvs(self) -> bool:
        if not self.can_have_annotation:
            return False
        if self.is_symbolic and self.can_make_g_hgvs:
            # DEL/DUP/INV are HGVS from coordinates alone, at any size (#1571)
            return True
        return self.svlen is None or abs(self.svlen) <= settings.HGVS_MAX_SEQUENCE_LENGTH

    def as_tuple(self) -> tuple[str, int, str, str, int]:
        return self.locus.contig.name, self.locus.position, self.locus.ref.seq, self.alt.seq, self.svlen

    @property
    def is_abbreviated(self):
        return self.abbreviated_string != self.full_string

    @cached_property
    def full_string(self):
        """ No abbreviation """
        return self.format_tuple(*self.as_tuple())

    @cached_property
    def abbreviated_string(self) -> str:
        """ Long ref/alt as 'TTT...TAG' - for display, with abbreviated_string_tooltip as its tooltip (#2612) """
        return self.format_tuple(*self.as_tuple(), abbreviate=True)

    @property
    def abbreviated_string_tooltip(self) -> Optional[str]:
        """ The full coordinate when abbreviated_string shortens it """
        return self.full_string if self.is_abbreviated else None

    def __str__(self):
        return self.format_tuple(self.locus.contig.name, self.locus.position, self.locus.ref.seq, self.alt.seq, self.svlen)

    def get_absolute_url(self):
        # will show allele if there is one, otherwise go to variant page
        return reverse('view_allele_from_variant', kwargs={"variant_id": self.pk})

    @cached_property
    def allele(self) -> Optional[Allele]:
        va = VariantAllele.objects.filter(variant=self).first()
        if va:
            return va.allele
        return None

    @property
    def metrics_logging_key(self) -> tuple[str, Any]:
        if allele := self.allele:
            return "allele_id", allele.pk
        return "variant_id", self.pk

    @property
    def equivalent_variants(self) -> Iterable['Variant']:
        allele = self.allele
        if not allele:
            return [self]
        return Variant.objects.filter(variantallele__allele=allele)

    @property
    def start(self):
        return self.locus.position

    @property
    def length(self) -> int:
        return self.end - self.locus.position

    @property
    def sort_string(self) -> str:
        padded_contig = self.locus.contig.name or ''
        if padded_contig.isnumeric():
            padded_contig = padded_contig.rjust(2, '0')
        else:
            padded_contig = padded_contig.rjust(2, '9')
        padded_position = f'{self.locus.position or 0:09d}'
        return f"{padded_contig}-{padded_position}"


class VariantWiki(Wiki):
    variant = models.OneToOneField(Variant, on_delete=CASCADE)


class VariantAllele(TimeStampedModel):
    """ One Allele per variant per build - that's the unique_together, and code relies on it (#1361)

        Several variants in a build may share an Allele (our normalization isn't the same as ClinGen's,
        or 2 loci in a genome build are 1 locus in the build ClinGen used) - but it's not likely.

        We only expect to store Alleles for a small fraction of Variants
        So don't want them on the Variant object - instead do 1-to-1 """

    # Some builds share contigs (eg GRCh37/38 share MT and some unplaced scaffolds) - in those cases
    # we'll have the same variant linked through different VariantAlleles (so it can't be 1-to-1)
    variant = models.ForeignKey(Variant, on_delete=CASCADE)
    genome_build = models.ForeignKey(GenomeBuild, on_delete=CASCADE)
    allele = models.ForeignKey(Allele, on_delete=CASCADE)
    origin = models.CharField(max_length=1, choices=AlleleOrigin.choices)
    allele_linking_tool = models.CharField(max_length=2, choices=AlleleConversionTool.choices)
    # We call CAR to populate ClinGenAllele on Allele - if there's any error have to store it here
    # as we need a PK back to create ClinGenAllele() model, and can fail on 1 build succeed on another
    clingen_error = models.JSONField(null=True)  # null on success

    class Meta:
        unique_together = ("variant", "genome_build")

    def needs_clingen_call(self):
        if settings.CLINGEN_ALLELE_REGISTRY_LOGIN and self.allele.clingen_allele is None:
            if not self.variant.can_have_clingen_allele:
                return False  # eg gene-level - @see clingen_allele_skip_reason
            if self.clingen_error:
                # Retry if server was down
                return self.clingen_error.get("errorType") == ClinGenAllele.CLINGEN_ALLELE_SERVER_ERROR_TYPE
            return True
        return False

    def __str__(self):
        s = f"{self.allele} - {self.variant_id}({self.genome_build}"
        if linking_tool := self.get_allele_linking_tool_display():
            s += f"/{linking_tool=}"
        return s


class VariantCollection(DataArchiveMixin, RelatedModelsPartitionModel):
    """ A set of variants - usually used as a cached result """

    RECORDS_BASE_TABLE_NAMES = ["snpdb_variantcollectionrecord"]
    RECORDS_FK_FIELD_TO_THIS_MODEL = "variant_collection_id"
    PARTITION_LABEL_TEXT = "variant_collection"
    name = models.TextField(null=True)
    count = models.IntegerField(null=True)
    status = models.CharField(max_length=1, choices=ProcessingStatus.choices, default=ProcessingStatus.CREATED)

    @property
    def variant_collection_alias(self):
        return f"variantcollection_{self.pk}"

    def get_annotation_kwargs(self, **kwargs):
        vcr_condition = Q(variantcollectionrecord__variant_collection=self)
        return {self.variant_collection_alias: FilteredRelation('variantcollectionrecord', condition=vcr_condition)}

    def get_arg_q_dict(self) -> dict[Optional[str], set[Q]]:
        if self.data_archived:
            raise DataArchivedError(self)
        if self.status != ProcessingStatus.SUCCESS:
            raise ValueError(f"{self}: status {self.get_status_display()} != SUCCESS")

        q = Q(**{f"{self.variant_collection_alias}__isnull": False})
        return {self.variant_collection_alias: {str(q): q}}

    def __lt__(self, other):
        return self.pk < other.pk

    def __str__(self):
        return f"VariantCollection: {self.pk} ({self.name})"


class VariantCollectionRecord(models.Model):
    variant_collection = models.ForeignKey(VariantCollection, on_delete=DO_NOTHING)  # handled via drop partition
    variant = models.ForeignKey(Variant, on_delete=CASCADE)


class AlleleSource(models.Model):
    """ Provides a source of alleles for liftover pipelines. """
    objects = InheritanceManager()

    def get_genome_build(self):
        return None

    def get_variants_qs(self):
        return Variant.objects.none()

    def get_allele_qs(self):
        return Allele.objects.filter(variantallele__variant__in=self.get_variants_qs())


class VariantAlleleSource(AlleleSource):
    variant_allele = models.ForeignKey(VariantAllele, on_delete=CASCADE)

    def get_genome_build(self):
        return self.variant_allele.genome_build

    def get_variants_qs(self):
        return Variant.objects.filter(variantallele=self.variant_allele)


class VariantAlleleCollectionSource(AlleleSource):
    genome_build = models.ForeignKey(GenomeBuild, on_delete=CASCADE)

    def get_genome_build(self):
        return self.genome_build

    def get_variants_qs(self):
        return Variant.objects.filter(variantallele__in=self.get_variant_allele_ids())

    def get_variant_allele_ids(self):
        return self.variantallelecollectionrecord_set.values_list("variant_allele", flat=True)


class VariantAlleleCollectionRecord(models.Model):
    collection = models.ForeignKey(VariantAlleleCollectionSource, on_delete=CASCADE)
    variant_allele = models.ForeignKey(VariantAllele, on_delete=CASCADE)


liftover_run_complete_signal = django.dispatch.Signal()


class LiftoverRun(TimeStampedModel):
    """ Liftover pipeline involves reading through a VCF where ID is set to Allele.pk and then creating
        VariantAllele entries for the variant/allele

        Some AlleleConversionTools (eg ClinGen AlleleRegistry) we can write the VCF in the desired genome build
        For others (NCBI Remap) we need to write the source genome build VCF first

        Alleles must have already been created - allele_source used to retrieve them

        The VCF (in genome_build build) is set in FileUpload for the UploadPipeline """
    user = models.ForeignKey(User, on_delete=CASCADE)
    allele_source = models.ForeignKey(AlleleSource, null=True, on_delete=CASCADE)
    conversion_tool = models.CharField(max_length=2, choices=AlleleConversionTool.choices)
    source_vcf = models.TextField(null=True)
    source_genome_build = models.ForeignKey(GenomeBuild, null=True, on_delete=CASCADE,
                                            related_name="liftover_source_genome_build")
    genome_build = models.ForeignKey(GenomeBuild, on_delete=CASCADE)  # destination

    @staticmethod
    def get_clingen_auto_fail_liftover_run(genome_build: GenomeBuild) -> 'LiftoverRun':
        """ We can know straight away we're going to fail a ClinGen run (missing ClinGenAllele, no data for the build)
            but would still like to record the failure - so put them all in 1 LiftoverRun per build """
        kwargs = {
            "user": admin_bot(),
            "genome_build": genome_build,
            "conversion_tool": AlleleConversionTool.CLINGEN_ALLELE_REGISTRY,
        }
        lr = LiftoverRun.objects.filter(**kwargs).order_by("pk").first()
        if not lr:
            # Otherwise create it
            lr = LiftoverRun.objects.create(**kwargs)
        return lr

    def get_absolute_url(self):
        return reverse("view_liftover_run", kwargs={"liftover_run_id": self.pk})

    def get_allele_source(self) -> AlleleSource:
        """ Returns subclass instance """

        if self.allele_source is None:
            raise ValueError("Shouldn't call get_allele_source() on new liftovers")

        return AlleleSource.objects.get_subclass(pk=self.allele_source_id)

    def get_allele_qs(self) -> QuerySet:
        if self.allele_source:
            allele_qs = self.get_allele_source().get_allele_qs()
        else:
            allele_qs = Allele.objects.filter(alleleliftover__liftover=self)
        return allele_qs

    def complete(self):
        liftover_run_complete_signal.send_robust(sender=self.__class__, instance=self)

    def error(self):
        """ The run's pipeline failed - alleles it already finished keep their result """
        self.alleleliftover_set.filter(status__in=ProcessingStatus.RUNNING_STATES).update(
            status=ProcessingStatus.ERROR, error={AlleleLiftover.ERROR_JSON_MESSAGE_KEY: f"{self} failed"})

    def __str__(self):
        source = ""
        if self.source_genome_build:
            source = f"from {self.source_genome_build.name} "
        return f"Liftover({self.pk}) {source}to {self.genome_build} via {self.get_conversion_tool_display()}"


class AlleleLiftover(models.Model):
    ERROR_JSON_MESSAGE_KEY = "message"
    # bulk_update writes a CASE per record, so keep batches small or Postgres crawls on big liftovers
    BULK_UPDATE_BATCH_SIZE = 1000

    liftover = models.ForeignKey(LiftoverRun, on_delete=CASCADE)
    allele = models.ForeignKey(Allele, on_delete=CASCADE)
    # There will only ever be 1 successful AlleleLiftover for a VariantAllele - the one that populated it
    variant_allele = models.OneToOneField(VariantAllele, null=True, blank=True, on_delete=CASCADE)
    status = models.CharField(max_length=1, choices=ProcessingStatus.choices, default=ProcessingStatus.CREATED)
    data = models.JSONField(null=True)  # Per-tool extra info about liftover
    error = models.JSONField(null=True)  # Only set on error - uses ERROR_JSON_MESSAGE_KEY key in dict

    def set_info(self, info: dict):
        data = self.data or {}
        data[self._get_data_key()] = info
        self.data = data

    def _get_data_key(self) -> str:
        return slugify(self.liftover.get_conversion_tool_display()) + "-vcf-info"

    def data_tidy(self) -> str | dict:
        if self.data:
            key = self._get_data_key()
            if value := self.data.get(key):
                if INFO_LIFTOVER_SWAPPED_REF_ALT in value:
                    return "Swapped Ref/Alt due to SWAP=1"
                return value
            else:
                return self.data
        return ""

    def error_tidy(self) -> str | dict:
        # If the JSON is just message=, grab the message
        if error_json := self.error:
            if message := error_json.get(self.ERROR_JSON_MESSAGE_KEY):
                if len(error_json.keys()) == 1:
                    return message
            return error_json
        return ""

    class Meta:
        unique_together = ('liftover', 'allele')

    def __str__(self):
        s = f"{self.allele}/{self.liftover}: {self.get_status_display()}"
        if self.error:
            if msg := self.error.get(self.ERROR_JSON_MESSAGE_KEY):
                s += f" error: {msg}"
        return s

    @staticmethod
    def get_failed_conversion_tools(allele_ids: Iterable[int], dest_genome_build) -> dict[int, set[str]]:
        """ allele_id -> conversion tools that have already failed lifting it over to dest_genome_build
            Done for a batch of alleles at once, as liftover checks this for every allele/tool """
        qs = AlleleLiftover.objects.filter(allele__in=allele_ids,
                                           liftover__genome_build=dest_genome_build,
                                           status=ProcessingStatus.ERROR)
        failed_conversion_tools = defaultdict(set)
        for allele_id, conversion_tool in qs.values_list("allele_id", "liftover__conversion_tool"):
            failed_conversion_tools[allele_id].add(conversion_tool)
        return failed_conversion_tools

    @staticmethod
    def get_last_failed_liftover_run(allele, genome_build) -> Optional['LiftoverRun']:
        last_failed_liftover_run = None
        allele_liftover_qs = AlleleLiftover.objects.filter(allele=allele,
                                                           status=ProcessingStatus.ERROR,
                                                           liftover__genome_build=genome_build)
        if al := allele_liftover_qs.order_by("liftover__modified").last():
            last_failed_liftover_run = al.liftover
        return last_failed_liftover_run

    @staticmethod
    def get_unfinished_liftover_run(allele, genome_build) -> Optional['LiftoverRun']:
        unfinished_liftover_run = None
        if al := AlleleLiftover.objects.filter(allele=allele,
                                               status__in=ProcessingStatus.RUNNING_STATES,
                                               liftover__genome_build=genome_build).first():
            unfinished_liftover_run = al.liftover
        return unfinished_liftover_run
