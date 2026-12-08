"""Inspect serialized VA-Spec condition and therapy groups."""

from collections.abc import Mapping
from typing import Any

from civicpy.exports.gks.constants import CONCEPT_TYPE_FIELD, CONDITIONS_FIELD


def get_group_concept_types(value: Mapping[str, Any]) -> set[str]:
    """Return semantic concept types contained in a serialized group.

    VA-Spec serializes both ``ConditionSet`` and ``TherapyGroup`` with a
    ``concepts`` member. Nested groups are traversed so an enclosing group can
    be classified from its leaf concepts.

    :param value: Serialized group value.
    :return: Semantic ``conceptType`` values found among its members.
    """
    concept_types: set[str] = set()
    values_to_visit: list[Any] = [value]

    while values_to_visit:
        nested_value = values_to_visit.pop()
        if not isinstance(nested_value, Mapping):
            continue

        concept_type = nested_value.get(CONCEPT_TYPE_FIELD)
        if isinstance(concept_type, str):
            concept_types.add(concept_type)

        concepts = nested_value.get(CONDITIONS_FIELD)
        if isinstance(concepts, list):
            values_to_visit.extend(concepts)

    return concept_types
