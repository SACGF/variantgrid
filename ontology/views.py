from django.contrib import messages
from django.db.models import Prefetch, QuerySet
from django.http import Http404
from django.shortcuts import get_object_or_404, redirect
from django.utils.decorators import method_decorator
from django.views.generic import TemplateView

from library.django_utils.shared_page_cache import visitor_page_cache
from library.django_utils.view_utils import public_page
from library.utils import LimitedCollection
from ontology.enums import OntologyService
from ontology.models import (
    ONTOLOGY_RELATIONSHIP_MINIMUM_QUALITY_FILTER,
    OntologyImportSource,
    OntologyRelation,
    OntologySnake,
    OntologyTerm,
    OntologyTermRelation,
    OntologyVersion,
)
from ontology.panel_app_ontology import update_gene_relations
from patients.models.models_patient import Patient
from snpdb.models import Sample

# GenCC is CC0, MONDO CC BY 4.0 and HPO free with attribution. PanelApp's terms aren't recorded in
# annotation/source_terms.py, so its relations need a login
VISITOR_RELATION_SOURCES = (OntologyImportSource.MONDO, OntologyImportSource.HPO, OntologyImportSource.GENCC)


def _visitor_term_relations() -> QuerySet[OntologyTermRelation]:
    return OntologyVersion.get_latest_and_live_ontology_qs().filter(
        from_import__import_source__in=VISITOR_RELATION_SOURCES)


def ontology_term_text(request, ontology_service, name):
    """ Occasionally we have service + name but not the ID - this is a way of building an URL for that """
    try:
        ontology_service = OntologyService(ontology_service)
    except ValueError as e:
        raise Http404 from e
    term = get_object_or_404(OntologyTerm, name=name, ontology_service=ontology_service)
    return redirect(term)


@method_decorator([public_page("ontology"), visitor_page_cache()], name="dispatch")
class OntologyTermView(TemplateView):

    template_name = "ontology/ontology_term.html"

    def get_context_data(self, **kwargs):
        term_id = self.kwargs.get("term")
        term = OntologyTerm.get_or_stub(term_id)
        user = self.request.user
        logged_in = user.is_authenticated
        visitor_context = {"logged_in": logged_in,
                           "hide_name": not logged_in and term.name_needs_login}
        if not term.is_stub:
            gene_relationships = None
            term_relationships = None
            is_gene = term.ontology_service == OntologyService.HGNC
            relations_qs = None if logged_in else _visitor_term_relations()  # None: every relation
            if is_gene:
                if logged_in:
                    update_gene_relations(term.name)
                # the reverse of gene_relationships
                term_relationships = OntologySnake.snake_from(term=term, to_ontology=OntologyService.MONDO, quality_filter=ONTOLOGY_RELATIONSHIP_MINIMUM_QUALITY_FILTER, otr_qs=relations_qs).snakes + \
                                     OntologySnake.snake_from(term=term, to_ontology=OntologyService.OMIM,  quality_filter=ONTOLOGY_RELATIONSHIP_MINIMUM_QUALITY_FILTER, otr_qs=relations_qs).snakes
                term_relationships = sorted((snake.reverse() for snake in term_relationships), key=lambda snake: snake.leaf_term)
                term_relationships = LimitedCollection(term_relationships, 250)
            else:
                raw_gene_relationships = sorted(OntologySnake.snake_from(term=term, to_ontology=OntologyService.HGNC, quality_filter=ONTOLOGY_RELATIONSHIP_MINIMUM_QUALITY_FILTER, otr_qs=relations_qs), key=lambda snake: snake.leaf_relationship.dest_term.short)
                gene_relationships = LimitedCollection(raw_gene_relationships, 250)

            regular_relationships = None
            parent_relationships = []
            child_relationships = []
            relationship_count = 0
            term_link = None

            if is_gene:
                term_link = term.gene_symbol_url()
            else:
                regular_relationships = []
                all_relationships: list[OntologyTermRelation] = OntologyTermRelation.relations_of(term, relations_qs)
                relationship_count = len(all_relationships)
                for relationship in all_relationships:
                    if relationship.relation == OntologyRelation.IS_A:
                        if relationship.source_term == term:
                            parent_relationships.append(relationship)
                        else:
                            child_relationships.append(relationship)

                    elif is_gene or relationship.dest_term.ontology_service != OntologyService.HGNC:
                        # gene symbols go into gene_relationships, no need to list them again in direct relationships
                        # though currently gene symbols don't do reverse gene_relationships, so still show everything that links in gene_symbol
                        regular_relationships.append(relationship)

            patients_qs = Patient.objects.none()
            if logged_in:
                # Samples carry their VCF's permissions, so they're filtered separately to the patient's own
                visible_samples = Prefetch("sample_set",
                                           queryset=Sample.filter_for_user(user).select_related("vcf").order_by("pk"))
                patients_qs = Patient.for_ontology_term(user, term).prefetch_related(visible_samples)
            has_hierarchy = term.ontology_service in {OntologyService.MONDO, OntologyService.HPO}
            return {
                **visitor_context,
                "term": term,
                "term_link": term_link,
                "is_ontology": not is_gene,
                "gene_relationship_count": len(gene_relationships) if gene_relationships else 0,
                "gene_relationships": gene_relationships,
                "term_relationships": term_relationships,
                "relationship_count": relationship_count,
                "parent_relationships": LimitedCollection(parent_relationships, 250) if has_hierarchy else None,
                "regular_relationships": LimitedCollection(regular_relationships, 250),
                "child_relationships": LimitedCollection(child_relationships, 250) if has_hierarchy else None,
                "patients_qs": patients_qs,
            }

        not_stored = "This term is not stored in our database."
        if logged_in:
            messages.add_message(self.request, messages.ERROR, not_stored)
            return {**visitor_context, "term": term}
        return {**visitor_context, "term": term, "visitor_warnings": [not_stored]}
