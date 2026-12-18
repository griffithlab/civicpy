"""Test the CIViC GKM Bundle schema."""

from ga4gh.cat_vrs.models import CategoricalVariant
from ga4gh.core.models import MappableConcept
from ga4gh.va_spec.base import Statement
from ga4gh.va_spec.ccv_2022 import VariantOncogenicityStatement
from ga4gh.vrs.models import Allele, SequenceReference

from civicpy.exports.gks.models import GkmOutputMetadata
from civicpy.exports.gks.bundle import GkmBundle
from civicpy.exports.gks.bundle.models import (
    _COLLECTION_DESCRIPTIONS,
    _COLLECTION_KEY_DESCRIPTIONS,
    _VARIANT_REPRESENTATION_DESCRIPTIONS,
    Collection,
    VariantRepresentation,
)


class TestCivicGkmBundleOutput:
    """Test GKM Bundle exports."""

    def test_metadata_schema_uses_public_version_aliases(self) -> None:
        """Expose grouped version provenance with acronym-preserving names."""
        schema = GkmOutputMetadata.model_json_schema(by_alias=True)

        assert set(schema["properties"]) == {
            "implementationVersions",
            "specificationVersions",
            "createdAt",
        }
        assert set(schema["$defs"]["ImplementationVersions"]["properties"]) == {
            "VRSPython",
            "CatVRSPython",
            "VASpecPython",
        }
        assert set(schema["$defs"]["SpecificationVersions"]["properties"]) == {
            "GKMCore",
            "VRS",
            "CatVRS",
            "VASpec",
        }

    def test_schema_describes_concrete_bundle_objects(self) -> None:
        """Expose upstream GKS models instead of arbitrary JSON objects."""
        schema = GkmBundle.model_json_schema()
        properties = schema["properties"]

        collection_key_patterns = {
            "sequenceReference": r"^SQ\.[A-Za-z0-9_-]+$",
            "location": r"^ga4gh:SL\.[A-Za-z0-9_-]+$",
            "variant": r"^civic\.vid:[0-9]+$",
            "feature": r"^civic\.gid:[0-9]+$",
            "molecularProfile": r"^civic\.mpid:[0-9]+$",
            "disease": r"^civic\.did:[0-9]+$",
            "phenotype": r"^civic\.phenotype:[0-9]+$",
            "conditionSet": r"^civic\.conditionSet:[A-Za-z0-9_-]+$",
            "therapy": r"^civic\.tid:[0-9]+$",
            "therapyGroup": r"^civic\.therapyGroup:[A-Za-z0-9_-]+$",
            "variantOrigin": r"^civic\.variantOrigin:[A-Za-z0-9_-]+$",
            "source": r"^(civic\.sid|pmid):[0-9]+$",
            "method": r"^civic\.method:[A-Za-z0-9_-]+$",
            "organization": r"^civic\.organization:[A-Za-z0-9_-]+$",
            "proposition": r"^civic\.proposition:[A-Za-z0-9_-]+$",
            "evidence": r"^civic\.eid:[0-9]+$",
            "assertion": r"^civic\.aid:[0-9]+$",
        }
        for collection, key_pattern in collection_key_patterns.items():
            collection_schema = properties[collection]
            assert collection_schema["description"]
            assert collection_schema["additionalProperties"] is False
            assert key_pattern in collection_schema["patternProperties"]

        for property_name in (
            "metadata",
            "failedAssertionIds",
        ):
            assert properties[property_name]["description"]

        assert (
            len(
                properties["assertion"]["patternProperties"][
                    collection_key_patterns["assertion"]
                ]["anyOf"]
            )
            == 2
        )
        variant_schema = properties["variant"]["patternProperties"][
            collection_key_patterns["variant"]
        ]
        assert variant_schema["additionalProperties"] is False
        assert set(variant_schema["properties"]) == {
            "protein",
            "coding",
            "genomic",
            "other",
            "unsupported",
        }
        vrs_representation_schemas = {
            key: value
            for key, value in variant_schema["properties"].items()
            if key != "unsupported"
        }
        for representation_schema in vrs_representation_schemas.values():
            assert representation_schema["description"]
            assert len(representation_schema["additionalProperties"]["anyOf"]) == 2
        assert variant_schema["properties"]["unsupported"][
            "description"
        ] == (
            "Original variant identifier and label used when current tooling "
            "cannot represent the variant using VRS."
        )
        assert variant_schema["properties"]["unsupported"]["$ref"].endswith(
            "/Coding"
        )
        assert variant_schema["properties"]["other"]["description"] == (
            "VRS representations that are not clearly protein, coding, or "
            "genomic."
        )
        assert {
            "Adjacency",
            "CisPhasedBlock",
            "CopyNumberCount",
            "DerivativeMolecule",
            "StudyResult",
            "Terminus",
            "Variation",
        }.isdisjoint(schema["$defs"])

        definition_references: set[str] = set()

        def collect_definition_references(value: object) -> None:
            """Collect local definition names referenced anywhere in the schema."""
            if isinstance(value, dict):
                reference = value.get("$ref")
                if isinstance(reference, str) and reference.startswith("#/$defs/"):
                    definition_references.add(reference.rsplit("/", 1)[-1])
                for nested_value in value.values():
                    collect_definition_references(nested_value)
            elif isinstance(value, list):
                for nested_value in value:
                    collect_definition_references(nested_value)

        collect_definition_references(schema)
        assert definition_references <= schema["$defs"].keys()

        public_schema = GkmBundle.model_json_schema()
        public_definition_references: set[str] = set()
        definition_references = public_definition_references
        collect_definition_references(public_schema)
        assert public_definition_references <= public_schema["$defs"].keys()
        assert "Allele" not in public_schema["$defs"]
        assert "GksAllele" not in public_schema["$defs"]
        assert "VariantOncogenicityStatement" not in public_schema["$defs"]
        assert "GksVariantOncogenicityStatement" not in public_schema["$defs"]
        assert "MappableConcept" not in public_schema["$defs"]
        assert "LengthExpression" not in public_schema["$defs"]
        assert "CopyChangeConstraint" not in public_schema["$defs"]
        assert "DiagnosticPredicate" not in public_schema["$defs"]

        external_references: set[str] = set()

        def collect_external_references(value: object) -> None:
            """Collect GA4GH schema URLs referenced anywhere in the schema."""
            if isinstance(value, dict):
                reference = value.get("$ref")
                if isinstance(reference, str) and reference.startswith(
                    "https://w3id.org/ga4gh/schema/"
                ):
                    external_references.add(reference)
                for nested_value in value.values():
                    collect_external_references(nested_value)
            elif isinstance(value, list):
                for nested_value in value:
                    collect_external_references(nested_value)

        collect_external_references(public_schema)
        assert Allele.schema_id() in external_references
        assert MappableConcept.schema_id() in external_references
        assert SequenceReference.schema_id() in external_references
        assert CategoricalVariant.schema_id() in external_references
        assert Statement.schema_id() in external_references
        assert VariantOncogenicityStatement.schema_id() in external_references

        sequence_reference_schema = public_schema["properties"]["sequenceReference"][
            "patternProperties"
        ][collection_key_patterns["sequenceReference"]]
        assert sequence_reference_schema == {"$ref": SequenceReference.schema_id()}

        feature_schema = public_schema["properties"]["feature"]["patternProperties"][
            collection_key_patterns["feature"]
        ]
        assert feature_schema == {
            "allOf": [
                {
                    "$ref": MappableConcept.schema_id()
                },
                {
                    "properties": {"conceptType": {"const": "Gene"}},
                    "required": ["conceptType"],
                },
            ]
        }

    def test_bundle_schema_description_mappings_cover_all_enums(self) -> None:
        """Require schema descriptions when bundle enum values are added."""
        assert set(_COLLECTION_DESCRIPTIONS) == set(Collection)
        assert all(_COLLECTION_DESCRIPTIONS.values())

        assert set(_COLLECTION_KEY_DESCRIPTIONS) == set(Collection)
        assert all(_COLLECTION_KEY_DESCRIPTIONS.values())

        assert set(_VARIANT_REPRESENTATION_DESCRIPTIONS) == set(
            VariantRepresentation
        )
        assert all(_VARIANT_REPRESENTATION_DESCRIPTIONS.values())
