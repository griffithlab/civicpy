"""Define records, metadata, and errors for Native JSON and GKM Bundle exports.

Both export formats use these models: Native JSON (with fully expanded objects
in each record) and GKM Bundle (with JSON Pointers to shared objects).

See :mod:`civicpy.exports.civic_gks_writer` for Native JSON output and
:mod:`civicpy.exports.gks.bundle` for bundle references.
"""

from importlib.metadata import PackageNotFoundError, version
from typing import TypeAlias

from ga4gh.cat_vrs import CATVRS_VERSION
from ga4gh.core import CORE_VERSION
from ga4gh.va_spec import VASPEC_VERSION
from ga4gh.vrs import VRS_VERSION
from pydantic import BaseModel, ConfigDict, Field
from pydantic.alias_generators import to_camel

from civicpy.exports.civic_gks_record import (
    CivicGksClinSigAssertion,
    CivicGksOncogenicAssertion,
)

GkmRecord: TypeAlias = CivicGksClinSigAssertion | CivicGksOncogenicAssertion


class GkmModel(BaseModel):
    """Base model using camelCase aliases for GKM JSON fields."""

    model_config = ConfigDict(alias_generator=to_camel, populate_by_name=True)


def _get_pkg_version(name: str) -> str:
    """Return an installed package version, or ``unknown`` when unavailable.

    :param name: Distribution name to look up.
    :return: Installed distribution version, or ``unknown``.
    """
    try:
        return version(name)
    except PackageNotFoundError:
        return "unknown"


class ImplementationVersions(GkmModel):
    """Python package versions used to generate a GKM export."""

    vrs_python: str = Field(
        alias="VRSPython",
        description="VRS-Python version used to generate this export.",
        default_factory=lambda: _get_pkg_version("ga4gh.vrs"),
    )
    cat_vrs_python: str = Field(
        alias="CatVRSPython",
        description="Cat-VRS Python version used to generate this export.",
        default_factory=lambda: _get_pkg_version("ga4gh.cat_vrs"),
    )
    va_spec_python: str = Field(
        alias="VASpecPython",
        description="VA-Spec Python version used to generate this export.",
        default_factory=lambda: _get_pkg_version("ga4gh.va_spec"),
    )


class SpecificationVersions(GkmModel):
    """GA4GH specification versions represented in a GKM export."""

    gkm_core: str = Field(
        alias="GKMCore",
        description="GKM-Core version represented in this export.",
        default=CORE_VERSION,
    )
    vrs: str = Field(
        alias="VRS",
        description="VRS version represented in this export.",
        default=VRS_VERSION,
    )
    cat_vrs: str = Field(
        alias="CatVRS",
        description="Cat-VRS version represented in this export.",
        default=CATVRS_VERSION,
    )
    va_spec: str = Field(
        alias="VASpec",
        description="VA-Spec version used to generate this export.",
        default=VASPEC_VERSION,
    )


class GkmOutputMetadata(GkmModel):
    """Generation date and version provenance for a GKM export."""

    implementation_versions: ImplementationVersions = Field(
        alias="implementationVersions",
        description="Reference implementation package versions used to create this export.",
        default_factory=ImplementationVersions,
    )
    specification_versions: SpecificationVersions = Field(
        alias="specificationVersions",
        description="GA4GH specification versions represented in this export.",
        default_factory=SpecificationVersions,
    )
    created_at: str = Field(description="Date this export was created.")


class GkmAssertionError(GkmModel):
    """Describe a CIViC Assertion that could not become a GKM Statement."""

    assertion_id: int = Field(
        description="CIViC Assertion ID that could not be exported.",
    )
    message: str = Field(
        description="Short explanation of why the Assertion could not be exported.",
    )
