import operator
from collections.abc import Callable
from functools import cached_property
from typing import Any, Optional

from django.conf import settings
from django.forms.models import model_to_dict
from django.urls import reverse
from django.utils.html import format_html
from django.utils.timesince import timesince

from annotation.enums import NMDEscapeStatus
from annotation.enums.annotation_enums import VEP_TOO_LONG_REASONS
from annotation.models import AnnotationStatus, VEPSkippedReason
from annotation.models.models import (
    AbstractVariantAnnotation,
    VariantAnnotation,
    VariantTranscriptAnnotation,
)
from annotation.models.models_annotation_run import AnnotationRun
from annotation.models.models_annotation_version import AnnotationVersion
from annotation.models.models_version import InvalidAnnotationVersionError
from genes.enums import AnnotationConsortium
from genes.hgvs import HGVSException, HGVSMatcher
from genes.models import GeneVersion, GnomADGeneConstraint, Transcript, TranscriptVersion
from library.genomics import format_bp
from snpdb.models import Variant
from snpdb.models.models_genome import GenomeBuild
from variantgrid.perm_path import get_visible_url_names


class VariantTranscriptSelections:
    ENSEMBL_TRANSCRIPT = "ensembl_transcript_accession"
    GENE_SYMBOL = "gene_symbol"
    GNOMAD_GENE_CONSTRAINT_OE_LOF_SUMMARY = "gnomad_gene_constraint_oe_lof_summary"
    GNOMAD_GENE_CONSTRAINT_METHOD = "gnomad_gene_constraint_method"
    GNOMAD_GENE_CONSTRAINT_URL = "gnomad_gene_constraint_url"
    REFSEQ_TRANSCRIPT = "refseq_transcript_accession"
    REPRESENTATIVE = "representative"
    CDOT_FAKE = "cdot_fake"  # RefSeq mitochondrial stand-in, see TranscriptVersion.is_cdot_fake
    NO_TRANSCRIPT = ''  # Can't be None as needs to be sortable
    # CSS classes used to collapse rows behind their respective toggle links (see template)
    OTHER_CONSORTIUM_COLLAPSE_CLASS = "other-annotation-consortium-transcripts"
    OVERFLOW_COLLAPSE_CLASS = "overflow-transcripts"

    def __init__(self, variant: Variant,
                 genome_build: GenomeBuild, annotation_version=None,
                 hide_other_annotation_consortium_transcripts=True,
                 withhold: Optional[Callable[[AbstractVariantAnnotation], None]] = None):
        """ annotation_version defaults to latest version
            withhold: called on each annotation as it is loaded, to blank what the viewer may not be shown """

        if annotation_version is None:
            annotation_version = AnnotationVersion.latest(genome_build)

        self.genome_build = genome_build
        self._withhold = withhold or (lambda _annotation: None)
        self.annotation_consortium = annotation_version.variant_annotation_version.annotation_consortium
        if self.annotation_consortium == AnnotationConsortium.REFSEQ:
            self.other_annotation_consortium = AnnotationConsortium.ENSEMBL
        else:
            self.other_annotation_consortium = AnnotationConsortium.REFSEQ
        self.hide_other_annotation_consortium_transcripts = hide_other_annotation_consortium_transcripts
        self.variant_annotation: Optional[VariantAnnotation] = None
        self.gene_annotations = {}
        self.gene_overlaps: list[GeneVersion] = []  # VariantGeneOverlap genes, for a variant VEP gave no gene
        self.transcript_data = []  # See docstring in _populate for details
        self.warning_messages = []
        self.error_messages = []
        self.initial_transcript_id = self.NO_TRANSCRIPT
        self.num_hidden_overflow_transcripts = 0  # set in _apply_transcript_limit
        self.num_hidden_other_annotation_consortium_transcripts = 0  # set in _add_other_annotation_consortium_transcripts
        self._populate(variant, annotation_version)
        self.other_annotation_consortium_transcripts_warning = None  # set in _add_other_annotation_consortium_transcripts
        self._add_other_annotation_consortium_transcripts(variant)
        if self.annotation_consortium == AnnotationConsortium.REFSEQ:
            sort_order = [self.REFSEQ_TRANSCRIPT]
        else:
            sort_order = [self.ENSEMBL_TRANSCRIPT]
        self.transcript_data.sort(key=operator.itemgetter(*sort_order), reverse=True)
        self._set_initial_and_selected()
        self._apply_transcript_limit()

    def get_annotation_consortium_display(self):
        return AnnotationConsortium(self.annotation_consortium).label

    def get_other_annotation_consortium_display(self):
        return AnnotationConsortium(self.other_annotation_consortium).label

    @cached_property
    def variant_transcript_annotations_dict(self):
        return {d["transcript_id"]: d for d in self.transcript_data}

    def get_transcript_annotation(self, transcript_version: TranscriptVersion) -> dict[str, Any]:
        """ Try looking up Transcript accession or failing that, ID """
        vta = self.variant_transcript_annotations_dict
        try:
            return vta[transcript_version.accession]
        except KeyError:
            return vta[transcript_version.transcript_id]

    def _ac_key(self, annotation_consortium):
        if annotation_consortium == AnnotationConsortium.REFSEQ:
            ac_key = self.REFSEQ_TRANSCRIPT
        else:
            ac_key = self.ENSEMBL_TRANSCRIPT
        return ac_key

    def _populate(self, variant, annotation_version):
        vav = annotation_version.variant_annotation_version
        try:
            self.variant_annotation = variant.variantannotation_set.get(version=vav)
            self._withhold(self.variant_annotation)
            if self.variant_annotation.gene_id is None:
                self.gene_overlaps = self._get_gene_overlaps(variant, vav)
            if self.variant_annotation.vep_skipped_reason in VEP_TOO_LONG_REASONS:
                # Deliberate - gene overlaps were still resolved locally (#1271)
                if variant.is_whole_chromosome:
                    warning = self._whole_chromosome_warning(len(self.gene_overlaps))
                else:
                    sv_max_size = vav.sv_max_size or settings.ANNOTATION_VEP_SV_MAX_SIZE
                    warning = self._too_long_warning(sv_max_size, len(self.gene_overlaps),
                                                     self.variant_annotation.has_annotsv)
                self.warning_messages.append(warning)
            elif self.variant_annotation.vep_skipped_reason:
                annotation_error = "Unable to annotate variant"
                if self.variant_annotation.vep_skipped_reason != VEPSkippedReason.UNKNOWN:
                    annotation_error += ": " + self.variant_annotation.get_vep_skipped_reason_display()
                self.error_messages.append(annotation_error)

            representative_transcript = self.variant_annotation.transcript
            transcripts_list = list(variant.varianttranscriptannotation_set.filter(version=vav))

            for vsta in transcripts_list:
                self._withhold(vsta)
                t_data = self._get_transcript_data(vsta, representative_transcript)
                self.transcript_data.append(t_data)

                if vsta.gene_id and vsta.gene_id not in self.gene_annotations:
                    version_id = annotation_version.gene_annotation_version_id
                    gene_annotation = vsta.gene.geneannotation_set.filter(version_id=version_id).first()
                    if gene_annotation:
                        self.gene_annotations[vsta.gene_id] = model_to_dict(gene_annotation)
        except VariantAnnotation.DoesNotExist:
            # Probably due to variant being annotated - in that case show a warning message
            if ar := AnnotationRun.get_for_variant(variant, self.genome_build):
                if ar.status in (AnnotationStatus.ERROR, AnnotationStatus.FINISHED):
                    msg = f"Annotation for variant {variant} failed (Annotation run: {ar.get_status_display()})"
                    self.error_messages.append(msg)
                else:
                    msg = f"This variant has not yet been annotated. Last status: {ar.get_status_display()} ({timesince(ar.modified)} ago)"
                    self.warning_messages.append(msg)
            else:
                # Some other failure
                msg = f"Couldn't find VariantAnnotation for {variant}, VariantAnnotationVersion {vav}"
                self.error_messages.append(msg)
        except InvalidAnnotationVersionError as e:
            self.error_messages.append(str(e))

    @staticmethod
    def _get_gene_overlaps(variant: Variant, vav) -> list[GeneVersion]:
        """ Latest GeneVersion of each gene the variant overlaps, sorted by symbol. For a TOO_LONG SV these are
            the only genes it has - resolved locally rather than by VEP (#1271) """
        gv_qs = GeneVersion.objects.filter(genome_build=vav.genome_build,
                                           gene__variantgeneoverlap__version=vav,
                                           gene__variantgeneoverlap__variant=variant)
        gv_qs = gv_qs.order_by("gene_id", "-version").distinct("gene_id").only("gene_id", "gene_symbol_id")
        return sorted(gv_qs, key=lambda gv: (gv.gene_symbol_id is None, gv.gene_symbol_id or gv.gene_id))

    @staticmethod
    def _gene_overlaps_summary(num_gene_overlaps: int) -> str:
        if num_gene_overlaps:
            return f"Genes were still assigned by simple overlap with the gene annotation release ({num_gene_overlaps} genes)"
        return "No genes in the gene annotation release overlap it"

    @classmethod
    def _too_long_warning(cls, sv_max_size: int, num_gene_overlaps: int, has_annotsv: bool) -> str:
        parts = [f"Not annotated by VEP: SV longer than {format_bp(sv_max_size)}",
                 cls._gene_overlaps_summary(num_gene_overlaps)]
        if has_annotsv:
            parts.append("Annotated by AnnotSV")
        return cls._with_variant_types_link(". ".join(parts))

    @classmethod
    def _whole_chromosome_warning(cls, num_gene_overlaps: int) -> str:
        """ @see snpdb.whole_chromosome_variants """
        msg = f"Whole chromosome - not annotated by VEP. Genes assigned by overlap ({num_gene_overlaps} genes)"
        return cls._with_variant_types_link(msg)

    @staticmethod
    def _with_variant_types_link(msg: str) -> str:
        if get_visible_url_names()["variant_types"]:
            msg = format_html('{} - see <a href="{}">Variant Types</a>', msg, reverse("variant_types"))
        return msg

    @property
    def no_transcript_message(self) -> Optional[str]:
        """ Why the variant annotation has no transcript - only "intergenic" when VEP ran and found no gene """
        va = self.variant_annotation
        if va is None or va.transcript_id:
            return None
        many_unavailable = "Many annotations will not be available."
        if va.vep_skipped_reason in VEP_TOO_LONG_REASONS:
            return (f"Not annotated by VEP, so has no transcript. {self._gene_overlaps_summary(len(self.gene_overlaps))}. "
                    f"{many_unavailable}")
        if va.vep_skipped_reason:
            reason = ""
            if va.vep_skipped_reason != VEPSkippedReason.UNKNOWN:
                reason = f" ({va.get_vep_skipped_reason_display()})"
            return f"Not annotated by VEP{reason}, so has no assigned gene / transcript. {many_unavailable}"
        if va.gene_id:
            return f"Variant has no assigned transcript. {many_unavailable}"
        return f"Variant is intergenic and has no assigned gene / transcript. {many_unavailable}"

    def _get_transcript_data(self, obj: VariantTranscriptAnnotation, representative_transcript: Transcript) -> dict:
        data = model_to_dict(obj)
        # Use nice values if available
        for f in data:
            try:
                data[f] = getattr(obj, f"get_{f}_display")()
            except AttributeError:
                pass

        # The PTC columns (#579) only say something for frameshifts - every other transcript
        # is deliberately NOT_APPLICABLE, which would just be noise down the table.
        if data.get("nmd_escape_status") == NMDEscapeStatus.NOT_APPLICABLE.label:
            data["nmd_escape_status"] = None

        # Split/clean aggregate fields
        VEP_JOINED_FIELDS = ["domains"]
        for field in VEP_JOINED_FIELDS:
            field_value = data[field]
            if field_value:
                data[field] = field_value.replace("&", ", ")
        # The '&'-joined plugin columns the page draws as records rather than text
        data["utr_annotator_effects"] = obj.utr_annotator_effects
        data["splicevault_top_events_list"] = obj.splicevault_top_events_list

        # These always need to be set for sorting
        data[self.REFSEQ_TRANSCRIPT] = self.NO_TRANSCRIPT
        data[self.ENSEMBL_TRANSCRIPT] = self.NO_TRANSCRIPT
        if obj.transcript:
            ac_key = self._ac_key(obj.transcript.annotation_consortium)
            data[ac_key] = obj.transcript_accession

        data[self.GENE_SYMBOL] = obj.symbol
        data["gene_id"] = obj.gene_id

        transcript_id = self.NO_TRANSCRIPT
        for col in settings.VARIANT_ANNOTATION_TRANSCRIPT_PREFERENCES:
            if transcript_id := data.get(col):
                break
        data["transcript_id"] = transcript_id

        transcript_canonical_score = 0
        if obj.transcript_version:
            data["tags"] = obj.transcript_version.tags
            data[self.CDOT_FAKE] = obj.transcript_version.is_cdot_fake
            if obj.transcript_version.has_valid_data:  # A legacy pre-cdot row has no exons to measure
                data["protein_length"] = obj.transcript_version.protein_length
            transcript_canonical_score = obj.transcript_version.canonical_score
            ggc, ggc_method, ggc_url = GnomADGeneConstraint.get_for_transcript_version_with_method_and_url(obj.transcript_version)
            if ggc:
                data[self.GNOMAD_GENE_CONSTRAINT_OE_LOF_SUMMARY] = ggc.lof_oe_summary
                data[self.GNOMAD_GENE_CONSTRAINT_METHOD] = ggc_method
                data[self.GNOMAD_GENE_CONSTRAINT_URL] = ggc_url

        data["selected"] = False  # Will be set in _set_initial_and_selected
        data["canonical_score"] = transcript_canonical_score

        is_representative = bool(representative_transcript and representative_transcript == obj.transcript)
        data[self.REPRESENTATIVE] = is_representative
        return data

    def _set_initial_and_selected(self):
        # Initial set to what is passed in, otherwise use representative

        if self.transcript_data:
            # Use rep transcript to fall back on ties
            key_func = operator.itemgetter("canonical_score", self.REPRESENTATIVE)
            td_canonical = sorted(self.transcript_data, key=key_func, reverse=True)
            td_canonical = next(iter(td_canonical))
            selected_transcript_data = None
            if settings.VARIANT_TRANSCRIPT_USE_TRANSCRIPT_CANONICAL and td_canonical["canonical_score"]:
                selected_transcript_data = td_canonical
            else:
                # Use representative (VEP pick) that is used as VariantAnnotation
                for data in self.transcript_data:
                    if data[self.REPRESENTATIVE]:
                        selected_transcript_data = data
                        break

            if selected_transcript_data:
                selected_transcript_data["selected"] = True
                self.initial_transcript_id = selected_transcript_data["transcript_id"]

    def _apply_transcript_limit(self):
        """ When there are too many annotated transcripts, collapse the least important ones behind a
            toggle (see issue #1573). A hard limit of VARIANT_TRANSCRIPT_SELECT_MAX_SHOWN are shown,
            ranked by: selected, representative, MANE (canonical_score), canonical, tagged, then largest
            protein (Ensembl '--pick' falls back to length). """
        max_shown = settings.VARIANT_TRANSCRIPT_SELECT_MAX_SHOWN
        if not max_shown:
            return

        # Only limit annotated (this-consortium) transcripts - other-consortium ones have their own toggle
        annotated = [td for td in self.transcript_data if not td.get("collapse_class")]
        if len(annotated) <= max_shown:
            return

        def _importance(td) -> tuple:
            return (
                bool(td.get("selected")),
                bool(td.get(self.REPRESENTATIVE)),
                td.get("canonical_score") or 0,
                bool(td.get("canonical")),
                bool(td.get("tags")),
                td.get("protein_length") or 0,
            )

        ranked = sorted(annotated, key=_importance, reverse=True)
        for td in ranked[max_shown:]:
            td["collapse_class"] = self.OVERFLOW_COLLAPSE_CLASS
            self.num_hidden_overflow_transcripts += 1

    def _add_other_annotation_consortium_transcripts(self, variant: Variant):
        """ VariantAnnotation is populated from VEP as either RefSeq or Ensembl
            Whichever one is used will have molecular consequences etc.

            We may have transcripts from consortium not used, so can add those. """
        if variant.is_gene_level:
            # No coordinate, so nothing to convert into the other consortium's transcripts
            # @see snpdb.gene_level_variants
            return

        ac_key = self._ac_key(self.annotation_consortium)
        other_ac_key = self._ac_key(self.other_annotation_consortium)

        # Symbolic DEL/DUP/INV resolve from coordinates alone, so length doesn't cost anything (#1571)
        svlen = variant.svlen or 0
        if variant.coordinate.symbolic_hgvs_interval is None and abs(svlen) > settings.HGVS_MAX_SEQUENCE_LENGTH:
            other_ac = AnnotationConsortium(self.other_annotation_consortium)
            self.warning_messages.append(f"Not adding {other_ac.label} transcripts due to length")
            return

        gene_symbols = set()
        for ga in self.gene_annotations.values():
            if gene_symbol := ga.get("hgnc_symbol"):
                gene_symbols.add(gene_symbol)

        existing_other_transcripts = set()
        for td in self.transcript_data:
            if other_transcript_accession := td.get(other_ac_key):
                existing_other_transcripts.add(other_transcript_accession)
            # Just in case it's not the same as HGNC above
            gene_symbol = td.get("symbol")
            if gene_symbol:
                gene_symbols.add(gene_symbol)

        hgvs_matcher = HGVSMatcher.instance(self.genome_build)
        kwargs = {
            "transcript__annotation_consortium": self.other_annotation_consortium,
            "genome_build": self.genome_build,
            "gene_version__gene_symbol_id__in": gene_symbols,
        }

        # Symbolic DEL/DUP/INV go to the converter as coordinates (#1571) and <CNV>/<INS> have no
        # HGVS at all (#1574) - everything else converts once here rather than once per transcript
        variant_coordinate = variant.coordinate
        if variant_coordinate.symbolic_hgvs_interval is None and variant_coordinate.can_be_made_explicit:
            variant_coordinate = variant_coordinate.as_external_explicit(self.genome_build)
        has_other_annotation_consortium_transcripts = False
        # Everything the HGVS conversion below reads off each transcript
        transcript_version_qs = TranscriptVersion.objects.filter(**kwargs).select_related(
            "transcript", "genome_build", "contig", "gene_version__gene_symbol", "gene_version__hgnc__gene_symbol")
        for transcript_version in transcript_version_qs.order_by("-version"):
            # Don't duplicate ones already available via RefSeq/Ensembl equivalence
            # and only take the highest version we have
            if transcript_version.transcript_id not in existing_other_transcripts:
                existing_other_transcripts.add(transcript_version.transcript_id)
                t_data = {
                    "gene_id": transcript_version.gene_version.gene_id,
                    self.GENE_SYMBOL: transcript_version.gene_version.gene_symbol_id,
                    ac_key: "",
                    other_ac_key: transcript_version.accession,
                    "transcript_id": transcript_version.accession,  # for transcript data keys
                    self.REPRESENTATIVE: False,
                    self.CDOT_FAKE: transcript_version.is_cdot_fake,
                    "consequence": "?",
                    "canonical_score": -1,
                }
                if self.hide_other_annotation_consortium_transcripts:
                    t_data["collapse_class"] = self.OTHER_CONSORTIUM_COLLAPSE_CLASS
                    self.num_hidden_other_annotation_consortium_transcripts += 1
                try:
                    # Transcript data may not be well formed
                    t_data["protein_length"] = transcript_version.protein_length
                except (HGVSException, KeyError):
                    pass

                try:
                    hgvs_variant = hgvs_matcher.variant_coordinate_to_hgvs_variant_for_transcript_version(variant_coordinate,
                                                                                                          transcript_version)
                    t_data["hgvs_c"] = hgvs_variant.format()
                except (HGVSException, KeyError):
                    pass
                self.transcript_data.append(t_data)
                has_other_annotation_consortium_transcripts = True

        if has_other_annotation_consortium_transcripts:
            ac_dict = dict(AnnotationConsortium.choices)
            self.other_annotation_consortium_transcripts_warning = f"""
This system only annotates {ac_dict[self.annotation_consortium]} transcripts. You may select
{ac_dict[self.other_annotation_consortium]} transcripts, but they will not be auto-populated with transcript annotation"""
