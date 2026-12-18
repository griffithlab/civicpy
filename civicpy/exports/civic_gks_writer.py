"""Write CIViC GKS assertions as Native JSON (with fully expanded objects) or
a GKM Bundle (with JSON Pointers to shared objects).

This module defines the Native JSON output model and writes both formats.
It delegates GKM Bundle construction to
:mod:`civicpy.exports.gks.bundle.builder` and uses the bundle models from
:mod:`civicpy.exports.gks.bundle.models`.
"""

import datetime
import json
from pathlib import Path
from typing import Any

from civicpy.exports.gks.models import (
    GkmAssertionError,
    GkmModel,
    GkmOutputMetadata,
    GkmRecord,
)
from civicpy.exports.gks.bundle import GkmBundle, build_gkm_bundle


def _serialize_json_default(value: Any) -> str:
    """Serialize datetime values consistently in GKS JSON documents.

    :param value: Value passed to :func:`json.dump` that needs serialization.
    :raises TypeError: If ``value`` is not a supported datetime object.
    :return: An ISO-8601 calendar date.
    """
    if isinstance(value, datetime.datetime):
        return value.date().isoformat()
    raise TypeError(f"Object of type {type(value)} is not JSON serializable")


class GksOutput(GkmModel):
    """Native JSON export (with fully expanded objects in each Assertion)."""

    gks_records: list[GkmRecord]
    metadata: GkmOutputMetadata
    failed_assertion_ids: list[int]
    errors: list[GkmAssertionError]


class CivicGksWriter:
    """Write validated CIViC GKS assertions to a JSON document.

    ``bundle=False`` (the default) writes Native JSON (with fully expanded
    objects in each Assertion). ``bundle=True`` writes a GKM Bundle (with
    JSON Pointers to shared objects in keyed collections).
    """

    def __init__(
        self,
        filepath: Path,
        gks_records: list[GkmRecord],
        errors: list[GkmAssertionError] | None = None,
        bundle: bool = False,
    ) -> None:
        """Write CIViC GKS Statements as Native JSON (with fully expanded
        objects) or a GKM Bundle (with JSON Pointers to shared objects).

        :param filepath: Destination JSON filepath.
        :param gks_records: VA-Spec GKS Statements translated from CIViC
            Assertions.
        :param errors: Failed Assertions. Only Native JSON includes messages.
        :param bundle: Write a GKM Bundle if ``True`` or Native JSON by default.
        :raises ValueError: If the path lacks a ``.json`` suffix or the records
            cannot be represented in the requested format.
        :raises OSError: If the file cannot be written.
        """
        if filepath.suffix.lower() != ".json":
            raise ValueError("Output file path must end in '.json'.")

        metadata = GkmOutputMetadata(
            created_at=datetime.datetime.now(tz=datetime.timezone.utc).strftime(
                "%Y-%m-%d"
            )
        )
        export_errors = errors or []

        if bundle:
            output: GkmBundle | GksOutput = build_gkm_bundle(
                gks_records, metadata, export_errors
            )
        else:
            output = GksOutput(
                gks_records=gks_records,
                metadata=metadata,
                failed_assertion_ids=[error.assertion_id for error in export_errors],
                errors=export_errors,
            )

        with filepath.open("w", encoding="utf-8") as write_file:
            json.dump(
                output.model_dump(
                    by_alias=True,
                    exclude_none=True,
                    serialize_as_any=bundle,
                ),
                write_file,
                indent=2,
                default=_serialize_json_default,
            )
