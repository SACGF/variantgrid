import itertools
import uuid
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from typing import Optional, Union

from django.conf import settings
from django.template import Library

from ontology.enums import GeneDiseaseClassification, OntologyService, PanelAppClassification
from ontology.models import OntologySnake, OntologyTerm, OntologyTermRelation

register = Library()


@register.inclusion_tag("ontology/tags/ontology_term.html")
def ontology_term(data: Union[OntologyTerm, str], show_link: bool = True, spaced: bool = False, logged_in: bool = True):
    """ logged_in: False links to the source where our term page needs a login, and leaves out a name the source's
        licence doesn't let us show them """
    try:
        if isinstance(data, str):
            data = OntologyTerm.get_or_stub(data)

        is_gene = data.ontology_service == OntologyService.HGNC

        return {
            "term": data,
            "is_gene": is_gene,
            "url": data.best_url if logged_in or settings.PUBLIC_PAGES["ontology"] else data.external_url,
            "show_name": logged_in or not data.name_needs_login,
            "show_link": show_link,
            "spaced": spaced
        }
    except ValueError:
        return {"text": data}


@register.inclusion_tag("ontology/tags/ontology_relationship_table.html")
def ontology_relationship_table(relationships: OntologyTermRelation, reference_term: Optional[OntologyTerm] = None, other_term_title: str = "Other Term", logged_in: bool = True):
    return {
        "logged_in": logged_in,
        "other_term_title": other_term_title,
        "relationships": relationships,
        "reference_term": reference_term,
        "table_id": str(uuid.uuid4())
    }


@register.inclusion_tag("ontology/tags/ontology_relationship_row.html")
def ontology_relationship_row(relationship: OntologyTermRelation, reference_term: Optional[OntologyTerm] = None, logged_in: bool = True):
    low_quality = False
    quality: Optional[str] = None
    if extra := relationship.extra:
        if strongest := extra.get('strongest_classification'):
            allowed_gencc = GeneDiseaseClassification.get_above_min(GeneDiseaseClassification.STRONG)
            allowed_panelapp = PanelAppClassification.get_above_min(PanelAppClassification.GREEN)
            high_quality_set = allowed_gencc | allowed_panelapp
            if strongest not in high_quality_set:
                low_quality = True
                quality = strongest

    other_term = None
    if reference_term:
        other_term = relationship.other_end(reference_term)

    dest_term = other_term or relationship.dest_term

    def sort_name(term: OntologyTerm) -> str:
        return term.name or "" if logged_in or not term.name_needs_login else ""

    return {
        "logged_in": logged_in,
        "source_sort_name": sort_name(relationship.source_term),
        "dest_sort_name": sort_name(dest_term),
        "other_term": other_term,
        "dest_term": dest_term,
        "relationship": relationship,
        "reversed": reference_term == relationship.dest_term,
        "low_quality": low_quality,
        "quality": quality,
        "reference_term": reference_term
    }


@dataclass
class GroupedSnakes:
    snakes: list[OntologySnake]
    destination: OntologyTerm


@dataclass
class GroupedSnakeRow:
    snake: OntologySnake
    row_span: int
    weak: Optional[bool]

    @staticmethod
    def yield_snakes(grouped_snakes: list['GroupedSnakes']) -> Iterator['GroupedSnakeRow']:
        for grouped_snake in grouped_snakes:
            is_first = True
            for snake in grouped_snake.snakes:
                row_span = 0
                weak = None
                if is_first:
                    row_span = len(grouped_snake.snakes)
                    weak = all(not snake.is_strong_enough for snake in grouped_snake.snakes)
                    is_first = False
                yield GroupedSnakeRow(snake=snake, row_span=row_span, weak=weak)


@register.inclusion_tag("ontology/tags/ontology_snake_table.html")
def ontology_snake_table(snakes: Iterable[OntologySnake], reference_term: Optional[OntologyTerm], logged_in: bool = True):

    grouped: list[GroupedSnakes] = []

    is_gene = reference_term.ontology_service == OntologyService.HGNC

    def sort_key(snake: OntologySnake):
        nonlocal is_gene
        if is_gene:
            return snake.source_term
        else:
            return snake.leaf_term

    snakes = sorted(snakes, key=sort_key)
    for leaf, leaf_snakes in itertools.groupby(snakes, sort_key):
        grouped.append(GroupedSnakes(snakes=list(leaf_snakes), destination=leaf))

    return {
        "table_id": str(uuid.uuid4()),
        "snakes": GroupedSnakeRow.yield_snakes(grouped),
        "logged_in": logged_in,
        "reference_term": reference_term,
        "is_gene": is_gene
    }


@register.inclusion_tag("ontology/tags/ontology_snake_row.html")
def ontology_snake_row(snake: OntologySnake, reference_term: Optional[OntologyTerm], row_span: int = 1, weak: Optional[bool] = None, is_gene: Optional[bool] = False, logged_in: bool = True):
    steps = snake.show_steps()
    source_term = snake.source_term
    dest_term = steps[-1].dest_term

    return {
        "logged_in": logged_in,
        "snake": snake,
        "top_term": source_term,
        "bottom_term": dest_term,
        "source_term": source_term if not is_gene else dest_term,
        "dest_term": dest_term if not is_gene else source_term,
        "steps": steps,
        "reference_term": reference_term,
        "row_span": row_span,
        "weak": weak,
        "is_gene": is_gene
    }
