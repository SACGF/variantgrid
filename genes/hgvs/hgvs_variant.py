from typing import Optional

from hgvs.enums import Datum
from hgvs.sequencevariant import SequenceVariant


def _looks_like_transcript(accession: str) -> bool:
    return accession.startswith(('NM_', 'NR_', 'XM_', 'XR_', 'ENST'))


class HGVSVariant:
    """ Wraps a BioCommons SequenceVariant, providing the accessors our code uses """

    def __init__(self, sequence_variant: SequenceVariant):
        self._sequence_variant = sequence_variant

    @property
    def contig_accession(self) -> str:
        _genomic_kinds = ('g', 'm')
        if self.kind not in _genomic_kinds:
            raise ValueError(f"'{self}' can only request contig for genomic kinds '{','.join(_genomic_kinds)}'")
        return self._sequence_variant.ac

    @property
    def gene(self) -> str:
        return self._sequence_variant.gene

    @gene.setter
    def gene(self, value):
        self._sequence_variant.gene = value

    @property
    def length(self) -> int:
        return self._sequence_variant.posedit.length_change()

    @property
    def transcript(self) -> str:
        return self._sequence_variant.ac

    @transcript.setter
    def transcript(self, value):
        self._sequence_variant.ac = value

    @property
    def kind(self) -> str:
        return self._sequence_variant.type

    @kind.setter
    def kind(self, value):
        self._sequence_variant.type = value

    @property
    def ref_allele(self):
        return self._sequence_variant.posedit.edit.ref

    @ref_allele.setter
    def ref_allele(self, value):
        self._sequence_variant.posedit.edit.ref = value

    @property
    def mutation_type(self) -> str:
        biocommons_type = self._sequence_variant.posedit.edit.type
        if biocommons_type == "sub":
            mutation_type = ">"
        else:
            mutation_type = biocommons_type
        return mutation_type

    def get_ref_alt(self):
        edit = self._sequence_variant.posedit.edit
        ref = edit.ref or ''
        alt = edit.alt or ''
        return ref, alt

    def get_cdna_coords(self) -> str:
        return str(self._sequence_variant.posedit.pos.start)

    @property
    def in_utr(self) -> bool:
        """ Whether either end is numbered from outside the CDS: 5' of the start codon (c.-N) or 3' of the stop
            (c.*N), including an intron of the UTR (c.-94+3536). Never the case for n. """
        pos = self._sequence_variant.posedit.pos
        return any(p.datum == Datum.CDS_END or p.base < 0 for p in (pos.start, pos.end))

    def format(self, max_ref_length=None):
        sv: SequenceVariant = self._sequence_variant
        conf = {}
        if max_ref_length:
            conf["max_ref_length"] = max_ref_length
        return sv.format(conf)

    def get_gene_symbol_if_no_transcript(self) -> Optional[str]:
        # Biocommons SequenceVariant works like:
        # NM_001145661.2:c.1113dup          transcript=NM_001145661.2, gene=None
        # NM_001145661.2(GATA2):c.1113dup   transcript=NM_001145661.2, gene=GATA2
        # GATA2:c.1113dup                   transcript=GATA2
        gene_symbol = None
        if not (self.gene and self.transcript):
            # Will always be transcript
            if not _looks_like_transcript(self.transcript):
                gene_symbol = self.transcript
        return gene_symbol

    def __repr__(self):
        return self.format()

    def __eq__(self, other):
        if isinstance(other, HGVSVariant):
            return self.format() == other.format()
        return False
