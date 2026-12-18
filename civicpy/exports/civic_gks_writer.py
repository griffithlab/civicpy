"""Write CIViC GKS Assertions as native JSON (with fully expanded objects)."""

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
    """JSON export with related objects stored in each Assertion record."""

    gks_records: list[GkmRecord]
    metadata: GkmOutputMetadata
    failed_assertion_ids: list[int]
    errors: list[GkmAssertionError]


class CivicGksWriter:
    """Write validated GKS Assertions as native JSON (with fully expanded objects)."""

    def __init__(
        self,
        filepath: Path,
        gks_records: list[GkmRecord],
        errors: list[GkmAssertionError] | None = None,
    ) -> None:
        """Write one JSON file with each Statement and its related objects.

        :param filepath: Destination JSON filepath.
        :param gks_records: VA-Spec GKS Statements translated from CIViC
            Assertions.
        :param errors: Assertions that could not be represented in the export.
        :raises ValueError: If ``filepath`` does not use the ``.json`` suffix.
        """
        if filepath.suffix.lower() != ".json":
            raise ValueError("Output file path must end in '.json'.")

        metadata = GkmOutputMetadata(
            created_at=datetime.datetime.now(tz=datetime.timezone.utc).strftime(
                "%Y-%m-%d"
            )
        )
        export_errors = errors or []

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
                ),
                write_file,
                indent=2,
                default=_serialize_json_default,
            )
