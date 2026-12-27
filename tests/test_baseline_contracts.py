import json
import time

import pytest

from src.baseline.schemas import (
    SchemaValidationError,
    validate_deterministic_seeds,
    validate_manifest,
    validate_metrics_csv,
    validate_required_columns,
)


def _write_run(tmp_path, *, metrics_text=None, manifest_overrides=None):
    tmp_path.mkdir(parents=True, exist_ok=True)
    metrics_text = metrics_text or "metric,value,seed\nr2,0.25,42\nmae,0.75,42\n"
    (tmp_path / "metrics.csv").write_text(metrics_text, encoding="utf-8")
    manifest = {
        "schema_version": "1",
        "run_id": "baseline-smoke",
        "created_at": "2026-01-01T00:00:00Z",
        "seed": 42,
        "metrics_file": "metrics.csv",
        "artifacts": ["metrics.csv"],
    }
    manifest.update(manifest_overrides or {})
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    return manifest_path


def test_required_columns_report_missing_fields():
    with pytest.raises(SchemaValidationError, match="missing required columns: seed"):
        validate_required_columns(["metric", "value"], ["metric", "value", "seed"])


def test_seed_sequence_is_stable_and_matches_expected():
    assert validate_deterministic_seeds(["42", 42], expected_seed=42) == 42
    with pytest.raises(SchemaValidationError, match="inconsistent"):
        validate_deterministic_seeds([42, 43])
    with pytest.raises(SchemaValidationError, match="does not match expected"):
        validate_deterministic_seeds([42], expected_seed=7)


@pytest.mark.parametrize("bad_value", ["NaN", "Inf", "-Infinity"])
def test_metrics_reject_non_finite_values(tmp_path, bad_value):
    metrics = tmp_path / "metrics.csv"
    metrics.write_text(f"metric,value,seed\nscore,{bad_value},42\n", encoding="utf-8")
    with pytest.raises(SchemaValidationError, match="non-finite"):
        validate_metrics_csv(metrics, expected_seed=42)


def test_manifest_checks_completeness_metrics_and_seed(tmp_path):
    manifest_path = _write_run(tmp_path)
    manifest = validate_manifest(manifest_path)
    assert manifest["run_id"] == "baseline-smoke"

    mismatch_path = _write_run(
        tmp_path / "mismatch",
        metrics_text="metric,value,seed\nr2,0.25,43\n",
    )
    with pytest.raises(SchemaValidationError, match="does not match expected"):
        validate_manifest(mismatch_path)


def test_manifest_rejects_missing_fields_and_artifacts(tmp_path):
    missing_field = _write_run(tmp_path, manifest_overrides={"seed": None})
    with pytest.raises(SchemaValidationError, match="integer seed"):
        validate_manifest(missing_field)

    absent_artifact = _write_run(
        tmp_path / "absent",
        manifest_overrides={"artifacts": ["metrics.csv", "figure.png"]},
    )
    with pytest.raises(SchemaValidationError, match="artifact does not exist"):
        validate_manifest(absent_artifact)


def test_synthetic_contract_check_is_fast(tmp_path):
    manifest_path = _write_run(tmp_path)
    started = time.perf_counter()
    validate_manifest(manifest_path)
    assert time.perf_counter() - started < 3
