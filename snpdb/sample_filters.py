import operator
from functools import reduce

from django.contrib.auth.models import User
from django.db.models.query_utils import Q

from genes.models import GeneSymbol, SampleGeneList
from ontology.models import OntologyTerm
from patients.models.models_patient import PATIENT_ONTOLOGY_TERM_PATH, Patient


def get_sample_ontology_q(ontology_terms_str, user: User) -> Q | None:
    """ Samples whose patient has any of the terms - of the patients the user can view """
    sample_patient_ontology_path = f"patient__{PATIENT_ONTOLOGY_TERM_PATH}"
    ontology_filters = []
    for term_name in ontology_terms_str.split(","):
        if ot := OntologyTerm.get_or_stub(term_name):
            ontology_filters.append(Q(**{sample_patient_ontology_path: ot}))
    q = None
    if ontology_filters:
        q = reduce(operator.or_, ontology_filters) & Q(patient__in=Patient.filter_for_user(user))
    return q

def get_sample_qc_gene_list_gene_symbol_q(gene_symbol_str) -> Q | None:
    q = None
    if gene_symbol := GeneSymbol.objects.filter(pk=gene_symbol_str).first():
        sample_gene_list_qs = SampleGeneList.objects.filter(gene_list__genelistgenesymbol__gene_symbol=gene_symbol)
        q = Q(samplegenelist__in=sample_gene_list_qs)
    return q
