"""Validation helpers for baseline run metrics and manifests."""
from __future__ import annotations

import csv
import json
import math
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

METRICS_REQUIRED_COLUMNS = ("metric", "value", "seed")
MANIFEST_REQUIRED_FIELDS = (
    "schema_version",
    "run_id",
    "created_at",
    "seed",
    "metrics_file",
    "artifacts",
)


class SchemaValidationError(ValueError):
    """Raised when a baseline artifact does not satisfy its data contract."""


def validate_required_columns(
    actual_columns: Iterable[str],
    required_columns: Iterable[str],
    *,
    artifact: str = "data",
) -> None:
    """Raise with the missing column names when a tabular artifact is incomplete."""
    missing = sorted(set(required_columns) - set(actual_columns))
    if missing:
        raise SchemaValidationError(
            f"{artifact} is missing required columns: {', '.join(missing)}"
        )


def _as_seed(value: Any, *, location: str) -> int:
    if isinstance(value, bool):
        raise SchemaValidationError(f"{location} must be a non-negative integer seed")
    try:
        seed = int(value)
    except (TypeError, ValueError) as exc:
        raise SchemaValidationError(
            f"{location} must be a non-negative integer seed"
        ) from exc
    if str(value).strip() != str(seed) or seed < 0:
        raise SchemaValidationError(f"{location} must be a non-negative integer seed")
    return seed


def validate_deterministic_seeds(
    seeds: Iterable[Any],
    *,
    expected_seed: int | None = None,
) -> int:
    """Require a non-empty seed sequence with one reproducible seed value.

    When ``expected_seed`` is provided, every recorded seed must match it.
    Returns the validated seed for downstream manifest consistency checks.
    """
    values = [_as_seed(value, location=f"seed at index {index}")
              for index, value in enumerate(seeds)]
    if not values:
        raise SchemaValidationError("at least one deterministic seed is required")
    if len(set(values)) != 1:
        raise SchemaValidationError(f"seed values are inconsistent: {sorted(set(values))}")
    if expected_seed is not None:
        expected = _as_seed(expected_seed, location="expected_seed")
        if values[0] != expected:
            raise SchemaValidationError(
                f"seed {values[0]} does not match expected seed {expected}"
            )
    return values[0]


def validate_metrics_csv(
    path: str | Path,
    *,
    expected_seed: int | None = None,
    required_columns: Iterable[str] = METRICS_REQUIRED_COLUMNS,
) -> None:
    """Validate required metric columns, finite numeric metrics, and stable seeds."""
    metrics_path = Path(path)
    try:
        with metrics_path.open(newline="", encoding="utf-8") as stream:
            reader = csv.DictReader(stream)
            columns = reader.fieldnames or []
            validate_required_columns(columns, required_columns, artifact=str(metrics_path))
            rows = list(reader)
    except OSError as exc:
        raise SchemaValidationError(f"cannot read metrics CSV {metrics_path}: {exc}") from exc

    if not rows:
        raise SchemaValidationError(f"{metrics_path} contains no metric rows")

    seeds = []
    for line_number, row in enumerate(rows, start=2):
        if None in row or any(value is None for value in row.values()):
            raise SchemaValidationError(
                f"{metrics_path}:{line_number} does not match the CSV header"
            )
        metric_name = row.get("metric", "")
        if not isinstance(metric_name, str) or not metric_name.strip():
            raise SchemaValidationError(
                f"{metrics_path}:{line_number} has an empty metric name"
            )
        try:
            metric_value = float(row["value"])
        except (TypeError, ValueError) as exc:
            raise SchemaValidationError(
                f"{metrics_path}:{line_number} has a non-numeric metric value"
            ) from exc
        if not math.isfinite(metric_value):
            raise SchemaValidationError(
                f"{metrics_path}:{line_number} has a non-finite metric value"
            )
        for column, cell in row.items():
            if cell is None or not cell.strip():
                continue
            try:
                numeric_value = float(cell)
            except ValueError:
                continue
            if not math.isfinite(numeric_value):
                raise SchemaValidationError(
                    f"{metrics_path}:{line_number} has a non-finite value in {column!r}"
                )
        seeds.append(row["seed"])

    validate_deterministic_seeds(seeds, expected_seed=expected_seed)


def validate_manifest(
    path: str | Path,
    *,
    required_fields: Iterable[str] = MANIFEST_REQUIRED_FIELDS,
) -> Mapping[str, Any]:
    """Validate manifest metadata and ensure every declared artifact exists.

    Artifact paths are resolved relative to the manifest's directory. The
    metrics CSV must be included in ``artifacts`` and satisfy the metrics schema.
    """
    manifest_path = Path(path)
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise SchemaValidationError(f"cannot read manifest {manifest_path}: {exc}") from exc
    if not isinstance(manifest, dict):
        raise SchemaValidationError("manifest must be a JSON object")

    missing = sorted(set(required_fields) - manifest.keys())
    if missing:
        raise SchemaValidationError(
            f"manifest is missing required fields: {', '.join(missing)}"
        )
    for field in ("schema_version", "run_id", "created_at"):
        if not isinstance(manifest[field], str) or not manifest[field].strip():
            raise SchemaValidationError(f"manifest field {field!r} must be a non-empty string")

    seed = validate_deterministic_seeds([manifest["seed"]])
    artifacts = manifest["artifacts"]
    if not isinstance(artifacts, list) or not artifacts:
        raise SchemaValidationError("manifest field 'artifacts' must be a non-empty list")
    if any(not isinstance(item, str) or not item.strip() for item in artifacts):
        raise SchemaValidationError("manifest artifacts must be non-empty relative paths")
    if any(Path(item).is_absolute() or ".." in Path(item).parts for item in artifacts):
        raise SchemaValidationError("manifest artifacts must stay within the run directory")

    metrics_file = manifest["metrics_file"]
    if not isinstance(metrics_file, str) or not metrics_file.strip():
        raise SchemaValidationError("manifest field 'metrics_file' must be a non-empty path")
    if metrics_file not in artifacts:
        raise SchemaValidationError("'metrics_file' must be listed in 'artifacts'")

    for artifact in artifacts:
        artifact_path = manifest_path.parent / artifact
        if not artifact_path.is_file():
            raise SchemaValidationError(f"manifest artifact does not exist: {artifact}")
    validate_metrics_csv(manifest_path.parent / metrics_file, expected_seed=seed)
    return manifest
