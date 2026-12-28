import operator
from functools import reduce
from typing import Optional

from django.conf import settings
from django.contrib.auth.models import User
from django.db.models import Count, Q, QuerySet
from django.dispatch import receiver

from annotation.canonical_annotation import get_canonical_c_hgvs
from annotation.models import VariantAnnotation, VariantAnnotationVersion
from classification.models import Classification, ClassificationModification
from classification.models.classification_utils import classification_gene_symbol_filter
from classification.models.classification_variant_info_models import ImportedAlleleInfo
from genes.hgvs import HGVSDisplay
from genes.models import GeneSymbol
from library.preview_request import PreviewKeyValue, preview_extra_signal
from ontology.models import OntologyTerm
from snpdb.enums import AlleleOriginBucket
from snpdb.genome_build_manager import GenomeBuildManager
from snpdb.models import Allele, GenomeBuild, Lab, Organization, Variant
from snpdb.search import SearchExample, SearchInputInstance, search_receiver


@search_receiver(
    search_type=Classification,
    example=SearchExample(
        note="The lab Record ID",
        examples=["CR_1545" if settings.CLASSIFICATION_ID_OVERRIDE_PREFIX else "vc1545"]
    )
)
def classification_search(search_input: SearchInputInstance):

    search_string = search_input.search_string
    """ Search for LabId which can be either:
        "vc1080" or "Molecular Genetics/ Frome Road / vc1080" (as it appears in classification) or CR_1080 or Molecular Genetics/ Frome Road / CR_1080 """
    if search_string.startswith("CR_"):
        search_string = search_string[3:]
        filters = [Q(classification__id=search_string)]
    else:
        filters = [Q(classification__lab_record_id__iexact=search_string)]  # exact match
    slash_index = search_string.find("/")
    if slash_index > 0:
        parts = [p.strip() for p in search_string.split("/")]
        org_name: Optional[str] = None
        lab_name: Optional[str] = None
        lab_record_id: str = parts[-1]

        if len(parts) >= 2:
            lab_name = parts[-2]
        if len(parts) >= 3:
            org_name = parts[-3]

        if lab_name:
            org: Optional[Organization] = None
            if org_name:
                org = Organization.objects.filter(Q(name=org_name) | Q(short_name=org_name) | Q(group_name=org_name)).first()

            lab_qs = Lab.objects.filter(Q(name=lab_name) | Q(group_name__endswith="/" + lab_name))
            if org:
                lab_qs = lab_qs.filter(organization=org)

            if lab_qs:
                if lab_record_id.startswith("CR_"):
                    lab_record_id = lab_record_id[3:]
                    filters.append(Q(classification__id=lab_record_id) & Q(classification__lab__in=lab_qs))
                else:
                    filters.append(Q(classification__lab_record_id=lab_record_id) & Q(classification__lab__in=lab_qs))

    q_cm = reduce(operator.or_, filters)
    cm_qs = ClassificationModification.filter_for_user(search_input.user).filter(is_last_published=True)
    cm_ids = cm_qs.filter(q_cm).values('classification')

    # check for source ID but only for labs that the user belongs to
    cm_source_ids = cm_qs.filter(classification__lab__in=Lab.valid_labs_qs(search_input.user, admin_check=True)).filter(
        classification__last_source_id=search_string).values('classification')

    # convert from modifications back to Classification so absolute_url returns the editable link
    yield Classification.objects.filter(Q(pk__in=cm_ids) | Q(pk__in=cm_source_ids))


def classification_qs_to_extras(qs: QuerySet[ClassificationModification]) -> list[PreviewKeyValue]:
    """ A count per allele origin bucket, in one grouped query """
    bucket_counts = dict(qs.order_by().values_list("classification__allele_origin_bucket").annotate(count=Count("pk")))
    extras = []
    for bucket, bucket_label in AlleleOriginBucket.choices:
        if count := bucket_counts.get(bucket):
            label = "Unknown Allele Origin" if bucket == AlleleOriginBucket.UNKNOWN else bucket_label
            pkv = PreviewKeyValue.count(Classification, count, override_label=f"{label} Classification Count")
            pkv.dedicated_row = True
            extras.append(pkv)
    return extras


def _allele_preview_classifications_extra(user: User, obj: Allele, genome_build: GenomeBuild) -> list[PreviewKeyValue]:
    cms = ClassificationModification.latest_for_user(user=user, allele=obj)
    extras = []
    hgvs_extras = []
    if cms.exists():
        extras += classification_qs_to_extras(cms)
        # Resolved c.HGVS is only cached for some builds - elsewhere (T2T) the variant's own annotation provides it
        if genome_build in ImportedAlleleInfo.supported_genome_builds():
            column = ClassificationModification.column_name_for_build(genome_build)
            p_column = ClassificationModification.column_name_for_build(genome_build, 'p_hgvs')
            # provide the c.HGVS for alleles
            c_and_p_qs = cms.order_by(column, p_column).values_list(column, p_column).distinct()
            if c_and_p := sorted(((c_hgvs, p_hgvs) for c_hgvs, p_hgvs in c_and_p_qs if c_hgvs),
                                 key=lambda pair: (pair[0], pair[1] or "")):
                for c_hgvs, p_hgvs in c_and_p:
                    hgvs_extras.append(PreviewKeyValue(f"{genome_build} c.HGVS",
                                                       HGVSDisplay.parse(dna_hgvs=c_hgvs, p_hgvs=p_hgvs),
                                                       dedicated_row=True))

    if not hgvs_extras:
        try:
            v = obj.variant_for_any_build(genome_build)
            hgvs_extras = _variant_hgvs_extra(v, genome_build)
        except ValueError:
            pass

    return extras + hgvs_extras


def _variant_location_summary(va: VariantAnnotation) -> Optional[str]:
    """ RefSeq annotation of MT genes has no transcript, so being in a gene doesn't mean a c.HGVS """
    consequence = va.consequence or ""
    if va.distance:
        for direction in ["upstream", "downstream"]:
            if direction in consequence:
                return f"{va.distance}bp {direction} of {va.symbol}"
    if "intergenic" in consequence:
        return "intergenic"
    if va.symbol:
        return f"in {va.symbol}"
    return None


def _variant_hgvs_extra(variant: Variant, genome_build: GenomeBuild) -> list[PreviewKeyValue]:
    """ c.HGVS where there's a canonical transcript, otherwise the g.HGVS and where it lies """
    hgvs_extras = []
    if c_hgvs := get_canonical_c_hgvs(variant, genome_build):
        hgvs_extras.append(PreviewKeyValue(None, c_hgvs, dedicated_row=True))
    else:
        if hgvs_g := VariantAnnotation.get_hgvs_g(variant):
            hgvs_extras.append(PreviewKeyValue(None, hgvs_g, dedicated_row=True))
        if vav := VariantAnnotationVersion.latest(genome_build):
            if va := variant.variantannotation_set.filter(version=vav).first():
                if location_summary := _variant_location_summary(va):
                    hgvs_extras.append(PreviewKeyValue(None, location_summary, dedicated_row=True))

    return hgvs_extras


@receiver(preview_extra_signal, sender=Allele)
def allele_preview_classifications_extra(sender, user: User, obj: Allele, **kwargs):
    genome_build = GenomeBuildManager.get_current_genome_build()
    return _allele_preview_classifications_extra(user, obj, genome_build)


@receiver(preview_extra_signal, sender=Variant)
def variant_preview_classifications_extra(sender, user: User, obj: Variant, **kwargs):
    genome_build = obj.preferred_genome_build(GenomeBuildManager.get_current_genome_build(user))
    if allele := obj.allele:
        return _allele_preview_classifications_extra(user, allele, genome_build)
    else:
        return _variant_hgvs_extra(obj, genome_build)


@receiver(preview_extra_signal, sender=OntologyTerm)
def ontology_preview_classifications_extra(sender, user: User, obj: OntologyTerm, **kwargs):
    terms = [{"term_id": obj.pk}]
    qs = ClassificationModification.latest_for_user(user=user, published=True, exclude_withdrawn=True, classification__condition_resolution__resolved_terms__contains=terms)
    return classification_qs_to_extras(qs)


@receiver(preview_extra_signal, sender=GeneSymbol)
def gene_symbol_preview_classifications_extra(sender, user: User, obj: GeneSymbol, **kwargs) -> list[PreviewKeyValue]:
    if q := classification_gene_symbol_filter(obj):
        return classification_qs_to_extras(ClassificationModification.latest_for_user(user=user).filter(q))
    return []
