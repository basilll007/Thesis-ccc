"""CPU logistic baseline for spatial niche features with patient-disjoint CV."""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

if __package__:
    from .schemas import validate_manifest
else:
    from schemas import validate_manifest

ROOT = Path(__file__).resolve().parents[2]


def evaluate(
    features: pd.DataFrame, labels: pd.Series, groups: pd.Series, folds: int, seed: int
) -> tuple[pd.DataFrame, list[dict]]:
    """Fit fresh scalers and classifiers and score each held-out group once."""
    if groups.isna().any() or set(labels.unique()) != {0, 1}:
        raise ValueError("Expected complete patient IDs and binary 0/1 labels")
    if not np.isfinite(features.to_numpy()).all():
        raise ValueError("Missing or infinite feature values")
    if folds < 2 or groups.groupby(labels).nunique().min() < folds:
        raise ValueError("Need at least one patient per class per fold")

    cv = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed)
    scores, splits = [], []
    for fold, (train, test) in enumerate(cv.split(features, labels, groups), 1):
        held_out = groups.iloc[test].unique()
        if groups.iloc[train].isin(held_out).any():
            raise RuntimeError("Patient overlap between training and validation")
        if any(labels.iloc[idx].nunique() != 2 for idx in (train, test)):
            raise ValueError(f"Single-class split in fold {fold}. Try fewer folds.")
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(
                class_weight="balanced", random_state=seed, max_iter=1000
            ),
        )
        model.fit(features.iloc[train], labels.iloc[train])
        prob = model.predict_proba(features.iloc[test])[:, 1]
        truth = labels.iloc[test]
        scores.append(
            {
                "roc_auc": roc_auc_score(truth, prob),
                "average_precision": average_precision_score(truth, prob),
                "balanced_accuracy": balanced_accuracy_score(truth, prob >= 0.5),
            }
        )
        splits.append(
            {
                "fold": fold,
                "test_groups": sorted(map(str, held_out)),
                "train_rows": len(train),
                "test_rows": len(test),
                "positives": int(truth.sum()),
            }
        )
    table = pd.DataFrame(scores, index=range(1, folds + 1))
    table.index.name = "fold"
    table.loc["mean"] = table.mean()
    return table, splits


def save_run(table: pd.DataFrame, seed: int, metadata: dict) -> Path:
    """Save long-form metrics and check the run against the repository contract."""
    now = datetime.now().astimezone()
    directory = ROOT / "results" / f"baseline_{now:%Y%m%d}"
    directory.mkdir(parents=True, exist_ok=True)
    metrics = table.reset_index().melt(id_vars="fold", var_name="metric")
    metrics["seed"] = seed
    metrics.to_csv(directory / "metrics.csv", index=False)
    manifest = {
        "schema_version": "1",
        "run_id": directory.name,
        "created_at": now.isoformat(),
        "seed": seed,
        "metrics_file": "metrics.csv",
        "artifacts": ["metrics.csv"],
        "device": "cpu",
        "sklearn": sklearn.__version__,
        "model": "StandardScaler + L2 logistic regression (C=1, balanced, cutoff=0.5)",
        "cv": "StratifiedGroupKFold, shuffled, unweighted fold mean",
        **metadata,
    }
    path = directory / "manifest.json"
    path.write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    validate_manifest(path)
    return directory


PDAC = ROOT / "results/pdac/phase3/cross_section_6NN_all_rows.csv"
PATIENTS = ROOT / "model_dev/results/phase1/folds.csv"
# Fixed subset of the CAF -> T-cell axes in docs/v3_plans/phase1*.
AXES = ["CXCL12-CXCR4", "TGFB1-TGFBR1", "TGFB1-TGFBR2"]


def pdac_example() -> tuple[pd.DataFrame, pd.Series, pd.Series, dict]:
    """Build a provisional treatment-status example with equal weight per tumour."""
    columns = [
        "section",
        "treatment_status",
        "annotation",
        "sender",
        "receiver",
        "ligand",
        "receptor",
        "edge_obs",
        "ratio_z",
    ]
    data = pd.read_csv(PDAC, usecols=columns)
    data = data.query(
        "annotation == 'cell_type_marker' and sender == 'CAF_fibroblast' and receiver == 'T_cell'"
    ).copy()
    data["axis"] = data["ligand"] + "-" + data["receptor"]
    selected = data[data["axis"].isin(AXES)]
    wide = selected.pivot(
        index=["section", "treatment_status"],
        columns="axis",
        values=["edge_obs", "ratio_z"],
    )
    wide.columns = [f"{score}_{axis}" for score, axis in wide.columns]
    patients = pd.read_csv(PATIENTS, dtype=str, usecols=["section", "tumour"])
    rows = patients.merge(wide.reset_index(), how="outer", on="section", validate="1:1")
    if rows.isna().any().any() or len(wide.columns) != 2 * len(AXES):
        raise ValueError("Incomplete PDAC patient mapping or prior features")
    rows["treated"] = rows.treatment_status.map({"CRT": 1, "CRTL": 1, "Untreated": 0})
    by_patient = rows.groupby("tumour")
    if rows.treated.isna().any() or by_patient.treated.nunique().ne(1).any():
        raise ValueError("Unknown or inconsistent treatment label")
    features = by_patient[list(wide.columns)].mean()
    return (
        features,
        by_patient.treated.first(),
        features.index.to_series(),
        {
            "purpose": "Provisional PDAC example, Agy export unavailable",
            "target": "CRT or CRTL vs Untreated (0)",
            "group": "tumour, averaged across sections",
            "priors": {"sender": "CAF_fibroblast", "receiver": "T_cell", "axes": AXES},
            "inputs": [str(p.relative_to(ROOT)) for p in (PDAC, PATIENTS)],
        },
    )


def main() -> None:
    """Train on an explicit CSV feature list or run the local PDAC example."""
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--input", type=Path, help="CSV with binary target and patient IDs"
    )
    source.add_argument("--pdac-example", action="store_true")
    parser.add_argument("--target", default="label")
    parser.add_argument("--group", default="patient_id")
    parser.add_argument("--spatial", nargs="+")
    parser.add_argument("--enrichment", nargs="+")
    parser.add_argument(
        "--priors", nargs="+", help="Predefined biological prior columns"
    )
    parser.add_argument("--folds", type=int, default=3)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.pdac_example:
        features, labels, groups, metadata = pdac_example()
    else:
        if not (args.spatial and args.enrichment and args.priors):
            parser.error("Specify --spatial, --enrichment and --priors column lists")
        names = args.spatial + args.enrichment + args.priors
        if len(set(names + [args.group, args.target])) != len(names) + 2:
            parser.error("Feature, target and group columns must all be distinct")
        data = pd.read_csv(args.input, dtype={args.group: str})
        features = data[names].astype(float)
        labels, groups = data[args.target], data[args.group]
        metadata = {
            "inputs": [str(args.input)],
            "target": args.target,
            "group": args.group,
            "spatial": args.spatial,
            "enrichment": args.enrichment,
            "priors": args.priors,
        }
    table, splits = evaluate(features, labels, groups, args.folds, args.seed)
    metadata.update(features=list(features.columns), splits=splits, n_splits=args.folds)
    metadata["sha256"] = {
        name: hashlib.sha256(
            (ROOT / name if args.pdac_example else Path(name)).read_bytes()
        ).hexdigest()
        for name in metadata["inputs"]
    }
    print(save_run(table, args.seed, metadata))
    print(table.round(4).to_string())


if __name__ == "__main__":
    main()
