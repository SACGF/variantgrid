from auditlog.registry import auditlog
from django.db import models
from django.db.models.deletion import SET_NULL

from analysis.enums import QuadInheritance
from analysis.models.nodes.family_inheritance import (
    FATHER,
    MOTHER,
    PROBAND,
    AbstractCompHetInheritance,
    AllRecessiveInheritance,
    AnyAffectedInheritance,
    DenovoInheritance,
    DominantInheritance,
    FamilyInheritanceNodeMixin,
    FamilyMember,
    FamilyShape,
    MosaicEitherParentInheritance,
    OneCarrierParentRecessiveInheritance,
    SharedByAllAffectedInheritance,
    SimpleFamilyInheritance,
    XLinkedRecessiveInheritance,
    _dominant_requires_affected_parent_error,
    _pedigree_sex,
    _xlinked_recessive_errors,
)
from analysis.models.nodes.node_display import NodeIcon
from analysis.models.nodes.sources.cohort_node import AbstractCohortBasedNode
from patients.enums import Zygosity, ZygosityRequirement
from snpdb.models import Quad


class QuadRecessive(SimpleFamilyInheritance):
    def _get_member_zygosities(self) -> tuple[set, set, set, set]:
        sibling_zyg = self.sibling_zygosities(self.node.quad.sibling_affected, {Zygosity.HOM_ALT})
        return {Zygosity.HET}, {Zygosity.HET}, {Zygosity.HOM_ALT}, sibling_zyg


class QuadDominant(DominantInheritance):
    pass


class QuadMosaicParent(MosaicEitherParentInheritance):
    pass


class QuadDenovo(DenovoInheritance):
    """ Neither parent carries it. An unaffected sibling doesn't either - the strongest de novo
        confirmation - while an affected one shares it, as parental germline mosaicism passes the
        same new variant to both children (#2920) """

    def _get_member_zygosities(self) -> tuple[set, set, set, set]:
        sibling_zyg = self.UNAFFECTED_AND_AFFECTED_ZYGOSITIES[int(self.node.quad.sibling_affected)]
        return self.NO_VARIANT, self.NO_VARIANT, self.HAS_VARIANT, sibling_zyg


class QuadXLinkedRecessive(XLinkedRecessiveInheritance):
    def _get_member_zygosities(self) -> tuple[set, set, set, set]:
        # Father not checked (set()); sibling filtered by affected status
        sibling_zyg = self.sibling_zygosities(self.node.quad.sibling_affected, {Zygosity.HOM_ALT})
        return {Zygosity.HET}, set(), {Zygosity.HOM_ALT}, sibling_zyg


class QuadAllRecessive(AllRecessiveInheritance):
    RECESSIVE = QuadRecessive
    XLINKED_RECESSIVE = QuadXLinkedRecessive


class QuadRecessiveOneCarrierParent(OneCarrierParentRecessiveInheritance):
    RECESSIVE = QuadRecessive


class QuadCompHet(AbstractCompHetInheritance):
    """Compound Het for Quad. Same two-pass gene logic as the Trio's CompHet.

    An affected sibling carries each hit. An unaffected one is not filtered per variant - they can
    carry either hit - so genes are not excluded when they carry both (one from each parent),
    although that is strong evidence against pathogenicity - it would need a third pass in the
    two-hit gene query (SACGF/variantgrid_private#1263).
    """

    def _sibling_zyg(self) -> set:
        return {Zygosity.HET} if self.node.quad.sibling_affected else set()

    def _mum_but_not_dad(self):
        return {Zygosity.HET}, self.NO_VARIANT, {Zygosity.HET}, self._sibling_zyg()

    def _dad_but_not_mum(self):
        return self.NO_VARIANT, {Zygosity.HET}, {Zygosity.HET}, self._sibling_zyg()

    def get_method(self) -> str:
        method = "Proband: HET, >=2 hits in gene from (mum OR dad)"
        if self.node.quad.sibling_affected:
            method += ", sibling HET for each hit"
        return method


class QuadAnyAffected(AnyAffectedInheritance):
    pass


class QuadSharedByAllAffected(SharedByAllAffectedInheritance):
    pass


class QuadNode(FamilyInheritanceNodeMixin, AbstractCohortBasedNode):
    FAMILY_SHAPE = FamilyShape(source_field="quad", members=(
        FamilyMember(MOTHER, "Mother", affected_field="mother_affected",
                     zygosity_requirement_field="parent_zygosity_requirement"),
        FamilyMember(FATHER, "Father", affected_field="father_affected",
                     zygosity_requirement_field="parent_zygosity_requirement"),
        FamilyMember(PROBAND, "Proband"),
        FamilyMember("sibling", "Sibling", affected_field="sibling_affected",
                     zygosity_requirement_field="sibling_zygosity_requirement"),
    ))
    INHERITANCE = QuadInheritance
    INHERITANCE_CLASSES = {
        QuadInheritance.COMPOUND_HET:      QuadCompHet,
        QuadInheritance.RECESSIVE:         QuadRecessive,
        QuadInheritance.ALL_RECESSIVE:     QuadAllRecessive,
        QuadInheritance.RECESSIVE_ONE_CARRIER_PARENT: QuadRecessiveOneCarrierParent,
        QuadInheritance.DOMINANT:          QuadDominant,
        QuadInheritance.MOSAIC_PARENT:     QuadMosaicParent,
        QuadInheritance.DENOVO:            QuadDenovo,
        QuadInheritance.XLINKED_RECESSIVE: QuadXLinkedRecessive,
        QuadInheritance.ANY_AFFECTED:      QuadAnyAffected,
        QuadInheritance.SHARED_BY_ALL_AFFECTED: QuadSharedByAllAffected,
    }

    quad = models.ForeignKey(Quad, null=True, on_delete=SET_NULL)
    inheritance = models.CharField(max_length=1, choices=QuadInheritance.choices,
                                   default=QuadInheritance.RECESSIVE)
    parent_zygosity_requirement = models.CharField(max_length=1, choices=ZygosityRequirement.choices,
                                                   default=ZygosityRequirement.CALL_REQUIRED)
    sibling_zygosity_requirement = models.CharField(max_length=1, choices=ZygosityRequirement.choices,
                                                    default=ZygosityRequirement.CALL_REQUIRED)
    # Mosaic parent mode only - the low VAF band a mosaic parent's alt reads have to fall in (#1830)
    mosaic_max_af = models.FloatField(default=0.35)
    mosaic_min_alt_reads = models.IntegerField(default=2)

    @staticmethod
    def get_quad_inheritance_errors(quad: Quad, inheritance) -> list[str]:
        errors = []
        if quad:
            if inheritance == QuadInheritance.DOMINANT:
                if err := _dominant_requires_affected_parent_error(
                    quad.mother_affected, quad.father_affected
                ):
                    errors.append(err)
            elif inheritance == QuadInheritance.XLINKED_RECESSIVE:
                errors.extend(
                    _xlinked_recessive_errors(quad.proband.sample, quad.effective_proband_sex,
                                              quad.mother_affected)
                )
        return errors

    def _get_inheritance_errors(self) -> list[str]:
        return self.get_quad_inheritance_errors(self.quad, self.inheritance)

    def _get_cached_label_count(self, label):
        """ Nothing is precomputed for quads - the buckets are built off a cohort's Trio, so every
            QuadNode counts live rather than reading the raw cohort row, which knows nothing about its
            inheritance mode """
        return None

    def get_rendering_args(self):
        if not self.quad:
            return {}
        proband_sex = _pedigree_sex(self.quad.effective_proband_sex)
        sibling_sample = self.quad.sibling.sample
        sibling_sex = _pedigree_sex(sibling_sample.patient_sex)
        return {
            "mother_affected":  self.quad.mother_affected,
            "father_affected":  self.quad.father_affected,
            "sibling_affected": self.quad.sibling_affected,
            "proband_sex":      proband_sex,
            "sibling_sex":      sibling_sex,
        }

    @staticmethod
    def get_help_text() -> str:
        return (
            "Mother/Father/Proband/Sibling - filter for recessive/dominant/denovo inheritance. "
            "'Any Affected' returns variants present in at least one affected family "
            "member (collapsing to proband alone if no other member is affected). "
            "'Shared by all affected' returns the variants every affected member carries, whatever "
            "the unaffected members have. "
            "'Recessive (≥1 parent HET)' also takes a HOM_ALT proband with one parent REF - uniparental "
            "isodisomy, or a deletion of that parent's allele. "
            "'Dominant (mosaic parent)' looks for parental alt reads at a low allele frequency, "
            "so it catches a mosaic parent the germline caller wrote off as 0/0."
        )

    @staticmethod
    def get_node_class_label():
        return 'Quad'

    @classmethod
    def get_node_class_icon(cls) -> NodeIcon:
        return NodeIcon(symbol="node-icon-quad")


auditlog.register(QuadNode)
