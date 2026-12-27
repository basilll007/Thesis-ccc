"""E3a CPU benchmark library. No automatic data loading or experiment execution.

Call evaluate on eligible development anchors for one cohort and one endpoint.
Pass canonical linked patient groups, globally unique anchor IDs, immutable
support/target versions and feature dependencies including upstream transforms.
Use masked_log_counts on raw counts before building molecular features.
A precomputed matrix cannot prove its own provenance. Never supply globally
fitted residuals, fitted annotations or a held-out external test cohort.
"""

from __future__ import annotations

import hashlib
import json
import platform
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.special import logit
from sklearn.ensemble import (
    HistGradientBoostingClassifier,
    HistGradientBoostingRegressor,
    RandomForestClassifier,
    RandomForestRegressor,
)
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, ElasticNet, Ridge
from sklearn.metrics import (
    average_precision_score,
    roc_auc_score,
    r2_score,
    confusion_matrix,
    f1_score,
)
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold, LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from src.baseline.schemas import validate_manifest

LADDER = ("constant", "technical", "ridge", "elastic", "forest", "hist")


@dataclass(frozen=True)
class Config:
    task: str
    cohort: str
    target_version: str
    support_hash: str
    seed: int = 42
    outer: int = 5
    inner: int = 3
    draws: int = 2000
    models: tuple[str, ...] = LADDER
    strengths: tuple[float, ...] = (0.1, 1.0, 10.0)
    trees: int = 100
    iterations: int = 60


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def masked_log_counts(raw, held_out):
    """Strict gene name masking before any library-size or QC operation.
    Supply all aliases and target probes. Input is a raw count DataFrame.
    """
    require(raw.columns.is_unique and not raw.empty, "invalid counts")
    require(not isinstance(held_out, str), "provide a collection of target genes")
    excluded = {g.strip().upper() for g in held_out}
    keep = [g for g in raw if g.strip().upper() not in excluded]
    require(
        keep and len(set(g.strip().upper() for g in keep)) == len(keep),
        "ambiguous predictors",
    )
    x = raw[keep].to_numpy(dtype=float)
    require(
        np.isfinite(x).all() and (x >= 0).all() and (x == np.floor(x)).all(),
        "invalid raw count",
    )
    total = x.sum(axis=1, keepdims=True)
    values = np.log1p(10000 * x / np.maximum(total, 1))
    return pd.DataFrame(values, index=raw.index, columns=keep)


def weights(groups):
    _, ids, n = np.unique(groups, return_inverse=True, return_counts=True)
    return len(groups) / (len(n) * n[ids])


def splits(y, g, task, k, seed=42):
    """Local row indices. GroupKFold in sklearn 1.5 has no shuffle argument."""
    y, g = np.asarray(y), np.asarray(g)
    binary = task == "binary"

    def viable(i):
        return len(i) > 0 and (not binary or len(np.unique(y[i])) == 2)

    for count in range(min(k, len(np.unique(g))), 1, -1):
        if binary and min(np.sum(y == v) for v in (0, 1)) < count:
            continue
        cv = (
            StratifiedGroupKFold(count, shuffle=True, random_state=seed)
            if binary
            else GroupKFold(count)
        )
        pairs = list(cv.split(np.zeros(len(g)), y, g))
        if all(viable(a) and viable(b) for a, b in pairs):
            return pairs
    if len(np.unique(g)) >= 2:
        pairs = list(LeaveOneGroupOut().split(y, y, g))
        if all(viable(a) for a, b in pairs):
            return pairs
    raise ValueError("No trainable patient-disjoint partition")


def registry(y, g, cfg, outer_ids=None):
    """Freeze all roles once. Optional externally assigned outer fold per row."""
    if outer_ids is None:
        pairs = splits(y, g, cfg.task, cfg.outer, cfg.seed)
    else:
        ids = np.asarray(outer_ids)
        require(
            ids.shape == y.shape
            and not pd.isna(ids).any()
            and len(np.unique(ids)) >= 2,
            "bad fold IDs",
        )
        pairs = [
            (np.flatnonzero(ids != v), np.flatnonzero(ids == v)) for v in np.unique(ids)
        ]
    records = []
    for a, b in pairs:
        require(not set(g[a]) & set(g[b]), "patient overlap")
        require(
            cfg.task != "binary" or len(np.unique(y[a])) == 2,
            "one-class outer training",
        )
        inner = splits(y[a], g[a], cfg.task, cfg.inner, cfg.seed)
        for tr, va in inner:
            require(not set(g[a[tr]]) & set(g[a[va]]), "inner patient overlap")
        records.append((a, b, inner))
    return records


def estimator(name, params, cfg):
    binary = cfg.task == "binary"
    if name in ("technical", "ridge", "elastic"):
        strength, ratio = params
        if binary:
            extra = (
                dict(penalty="elasticnet", solver="saga", l1_ratio=ratio)
                if ratio
                else {}
            )
            model = LogisticRegression(
                C=strength, random_state=cfg.seed, max_iter=5000, tol=1e-5, **extra
            )
        elif ratio:
            model = ElasticNet(
                alpha=strength, l1_ratio=ratio, max_iter=5000, random_state=cfg.seed
            )
        else:
            model = Ridge(alpha=strength)
    elif name == "forest":
        cls = RandomForestClassifier if binary else RandomForestRegressor
        model = cls(
            n_estimators=cfg.trees,
            min_samples_leaf=10,
            max_depth=6,
            n_jobs=1,
            random_state=cfg.seed,
        )
    elif name == "hist":
        cls = (
            HistGradientBoostingClassifier if binary else HistGradientBoostingRegressor
        )
        model = cls(
            max_iter=cfg.iterations,
            max_leaf_nodes=7,
            min_samples_leaf=10,
            early_stopping=False,
            random_state=cfg.seed,
        )
    else:
        raise ValueError(name)
    return make_pipeline(
        SimpleImputer(strategy="median", keep_empty_features=True),
        StandardScaler(),
        model,
    )


def fit(name, params, cfg, x, y, g):
    pipe = estimator(name, params, cfg)
    w = weights(g)
    final = pipe.steps[-1][0]
    pipe.fit(x, y, standardscaler__sample_weight=w, **{final + "__sample_weight": w})
    return pipe


def predict(model, x, binary):
    return model.predict_proba(x)[:, 1] if binary else model.predict(x)


def primary(y, p, g, binary):
    w = weights(g)
    if binary:
        return float(average_precision_score(y, p, sample_weight=w))
    return float(np.average(abs(y - p), weights=w))


def tune(name, cfg, x, y, g, inner):
    if name in ("forest", "hist"):
        return ()
    ratios = (0.25, 0.75) if name == "elastic" else (None,)
    binary = cfg.task == "binary"
    candidates = {}
    for strength in cfg.strengths:
        for ratio in ratios:
            param = (strength, ratio)
            pred = np.full(len(y), np.nan)
            for tr, va in inner:
                model = fit(name, param, cfg, x[tr], y[tr], g[tr])
                pred[va] = predict(model, x[va], binary)
            require(np.isfinite(pred).all(), "missing inner predictions")
            candidates[param] = primary(y, pred, g, binary) * (1 if binary else -1)
    return max(candidates, key=candidates.get)


def logits(p):
    return logit(np.clip(p, 1e-6, 1 - 1e-6)).reshape(-1, 1)


def calibrator(name, cfg, x, y, g, inner):
    """Each calibration label is absent from both base fitting and tuning."""
    raw = np.full(len(y), np.nan)
    for tr, va in inner:
        try:
            sub = splits(y[tr], g[tr], "binary", cfg.inner, cfg.seed)
        except ValueError:
            return None
        params = tune(name, cfg, x[tr], y[tr], g[tr], sub)
        model = fit(name, params, cfg, x[tr], y[tr], g[tr])
        raw[va] = predict(model, x[va], True)
    require(np.isfinite(raw).all(), "missing calibration predictions")
    if np.ptp(raw) < 1e-12:
        return None
    return LogisticRegression(C=1.0, max_iter=1000).fit(
        logits(raw), y, sample_weight=weights(g)
    )


def constant(y, g, binary):
    w = weights(g)
    if binary:
        return float(np.average(y, weights=w))
    ix = np.argsort(y)
    return float(y[ix[np.searchsorted(w[ix].cumsum(), w.sum() / 2)]])


def scores(y, p, g, binary):
    w = weights(g)
    if not binary:
        result = {"mae": primary(y, p, g, False)}
        if np.ptp(y) > 0:
            result["r2"] = float(r2_score(y, p, sample_weight=w))
        return result
    result = {
        "brier": float(np.average((p - y) ** 2, weights=w)),
        "prevalence": float(np.average(y, weights=w)),
    }
    if len(np.unique(y)) < 2:
        return result
    tn, fp, fn, tp = confusion_matrix(
        y, p >= 0.5, labels=[0, 1], sample_weight=w
    ).ravel()
    result.update(
        auprc=primary(y, p, g, True),
        auroc=float(roc_auc_score(y, p, sample_weight=w)),
        sensitivity=float(tp / (tp + fn)),
        specificity=float(tn / (tn + fp)),
        balanced_accuracy=float((tp / (tp + fn) + tn / (tn + fp)) / 2),
        macro_f1=float(f1_score(y, p >= 0.5, average="macro", sample_weight=w)),
    )
    if np.ptp(p) > 1e-12:
        lr = LogisticRegression(penalty=None, max_iter=1000).fit(
            logits(p), y, sample_weight=w
        )
        result.update(
            calibration_intercept=float(lr.intercept_[0]),
            calibration_slope=float(lr.coef_[0, 0]),
        )
    return result


def bootstrap(y, predictions, g, binary, draws=2000, seed=42):
    """Positive gain favours the candidate. Shared patient draws, fixed OOF fits.
    Exact step AP with ties grouped, bounded batches for large anchor tables.
    """
    groups, ids, n = np.unique(g, return_inverse=True, return_counts=True)
    k = len(groups)
    mult = np.random.default_rng(seed).multinomial(k, np.full(k, 1 / k), size=draws)
    # Append leave-one-patient-out draws for influence, then the point estimate.
    mult = np.vstack((mult, 1 - np.eye(k, dtype=int), np.ones(k, dtype=int)))
    values = {}
    for name, p in predictions.items():
        if not binary:
            errors = np.bincount(ids, weights=np.abs(y - p)) / n
            values[name] = mult @ errors / mult.sum(axis=1)
            continue
        order = np.argsort(-p, kind="stable")
        end = np.r_[np.flatnonzero(np.diff(p[order])), len(y) - 1]
        vals = np.full(len(mult), np.nan)
        batch = max(1, min(64, 500000 // len(y)))
        for start in range(0, len(mult), batch):
            w = mult[start : start + batch, ids[order]] / n[ids[order]]
            total = np.cumsum(w, axis=1)[:, end]
            hits = np.cumsum(w * y[order], axis=1)[:, end]
            prec = np.divide(hits, total, out=np.zeros_like(total), where=total > 0)
            pos = hits[:, -1]
            valid = (pos > 0) & (total[:, -1] - pos > 1e-10)
            area = (prec * np.diff(hits, axis=1, prepend=0)).sum(axis=1)
            vals[start : start + len(w)] = np.divide(
                area, pos, out=np.full(len(w), np.nan), where=valid
            )
        values[name] = vals
    output = []
    for name, v in values.items():
        for ref in ("constant", "technical"):
            if name == ref or name == "constant":
                continue
            gain = (v - values[ref]) * (1 if binary else -1)
            sample = gain[:draws]
            good = sample[np.isfinite(sample)]
            lo, hi = np.percentile(good, [2.5, 97.5]) if len(good) else (None, None)
            output.append(
                dict(
                    model=name,
                    reference=ref,
                    gain=float(gain[-1]),
                    low=lo,
                    high=hi,
                    invalid=int(draws - len(good)),
                    draws=draws,
                    leave_one_out={
                        str(i): float(x) if np.isfinite(x) else None
                        for i, x in zip(groups, gain[draws:-1])
                    },
                )
            )
    return output


def evaluate(
    frame,
    target,
    patients,
    *,
    features,
    technical,
    dependencies,
    forbidden,
    cfg,
    outer_ids=None,
    members=None,
    expected_split_hash=None,
):
    """Evaluate a single approved task on eligible rows in positional order.

    Frame index is the immutable anchor key. dependencies maps each column to
    all upstream sources (including QC and annotation). forbidden includes
    target-defining genes, aliases, transformations and spatial surrogates.
    members optionally supplies all section-qualified support IDs per anchor.
    To replay a frozen partition, pass its outer_ids and expected_split_hash.
    """
    require(
        cfg.task in ("binary", "continuous")
        and cfg.cohort
        and cfg.target_version
        and cfg.support_hash,
        "missing protocol",
    )
    require(
        cfg.models[:2] == ("constant", "technical")
        and set(cfg.models) <= set(LADDER)
        and len(set(cfg.models)) == len(cfg.models)
        and cfg.draws > 0
        and cfg.strengths,
        "invalid ladder",
    )
    require(
        frame.index.is_unique and not frame.index.hasnans and frame.columns.is_unique,
        "duplicate or missing keys",
    )
    for item in (target, patients, outer_ids):
        if isinstance(item, pd.Series):
            require(item.index.equals(frame.index), "misaligned row IDs")
    y = np.asarray(target, dtype=float)
    require(
        y.shape == (len(frame),) and len(y) > 0 and np.isfinite(y).all(),
        "invalid target",
    )
    binary = cfg.task == "binary"
    require(not binary or set(y) == {0, 1}, "expected 0 and 1 labels")
    require(len(patients) == len(y) and not pd.isna(patients).any(), "missing patient")
    g = np.asarray(patients, dtype=str)
    ids = frame.index.astype(str).to_numpy()
    require(
        g.ndim == 1
        and len(set(ids)) == len(y)
        and all(i.strip() and i == i.strip() for i in [*ids, *g]),
        "invalid identifiers",
    )
    membership_hash = None
    if members is not None:
        owner = {}
        for anchor, patient in zip(ids, g):
            require(
                anchor in members
                and not isinstance(members[anchor], str)
                and len(members[anchor]),
                "missing support",
            )
            for cell in members[anchor]:
                require(
                    owner.setdefault(cell, patient) == patient,
                    "shared support across patients",
                )
        membership_hash = digest({k: sorted(members[k]) for k in ids})
    cols = list(features) + list(technical)
    require(
        len(cols) == len(set(cols)) and len(features) and len(technical),
        "overlapping feature groups",
    )
    require(not isinstance(forbidden, str), "provide a collection of exclusions")
    banned = {str(f).strip().upper() for f in forbidden}
    require(bool(banned), "declare target exclusion list")
    banned.update(
        [
            "PATIENT_ID",
            "SECTION_ID",
            "ANCHOR_ID",
            "LABEL",
            "TARGET",
            "FOLD",
            "TUMOUR_ID",
            "TUMOR_ID",
            "SAMPLE_ID",
            "BATCH",
            "OUTER_FOLD",
            "FOV_ID",
        ]
    )
    lineage = {}
    for col in cols:
        sources = dependencies.get(col)
        require(sources and not isinstance(sources, str), "missing feature lineage")
        lineage[col] = sorted({str(v).strip().upper() for v in [col, *sources]})
        require(
            not banned.intersection(lineage[col]),
            f"forbidden target or identifier source in {col}",
        )
    x = frame[cols].to_numpy(dtype=float)
    require(not np.isinf(x).any(), "infinite feature")
    plans = registry(y, g, cfg, outer_ids)
    split_hash = digest(
        [
            cfg.cohort,
            cfg.task,
            cfg.target_version,
            cfg.support_hash,
            membership_hash,
            ids.tolist(),
            g.tolist(),
            [
                [b.tolist(), [a[va].tolist() for _, va in inner]]
                for a, b, inner in plans
            ],
        ]
    )
    if expected_split_hash is not None:
        require(split_hash == expected_split_hash, "frozen split or support mismatch")
    pred = {name: np.full(len(y), np.nan) for name in cfg.models}
    folds = np.full(len(y), -1)
    logs = []
    partitions = []
    with threadpool_limits(limits=1):
        for fold, (a, b, inner) in enumerate(plans):
            require((folds[b] == -1).all(), "repeated outer score")
            folds[b] = fold
            partitions.append(
                dict(
                    outer=fold,
                    external_fold_id=(
                        str(np.asarray(outer_ids)[b[0]])
                        if outer_ids is not None
                        else str(fold)
                    ),
                    train=sorted(set(g[a])),
                    test=sorted(set(g[b])),
                    inner_validation=[sorted(set(g[a[va]])) for tr, va in inner],
                )
            )
            for name in cfg.models:
                if name == "constant":
                    pred[name][b] = constant(y[a], g[a], binary)
                    continue
                values = (
                    x[:, len(features) :]
                    if name == "technical"
                    else x[:, : len(features)]
                )
                params = tune(name, cfg, values[a], y[a], g[a], inner)
                model = fit(name, params, cfg, values[a], y[a], g[a])
                raw = predict(model, values[b], binary)
                cal = (
                    calibrator(name, cfg, values[a], y[a], g[a], inner)
                    if binary
                    else None
                )
                pred[name][b] = (
                    cal.predict_proba(logits(raw))[:, 1] if cal is not None else raw
                )
                logs.append(
                    dict(
                        outer=fold,
                        model=name,
                        params=list(params),
                        calibration=(
                            "grouped_sigmoid"
                            if cal is not None
                            else ("raw" if binary else "not_applicable")
                        ),
                        training_mean=model[1].mean_.tolist(),
                        training_scale=model[1].scale_.tolist(),
                    )
                )
    require(
        (folds >= 0).all() and all(np.isfinite(p).all() for p in pred.values()),
        "incomplete OOF predictions",
    )
    oof = pd.DataFrame(
        dict(anchor_id=ids, patient_id=g, outer_fold=folds, target=y, **pred)
    )
    metrics = []
    reliability = []
    patient_rows = []
    for name, p in pred.items():
        pooled = scores(y, p, g, binary)
        mixed = []
        for patient in np.unique(g):
            mask = g == patient
            item = dict(
                model=name,
                patient_id=patient,
                n=int(mask.sum()),
                **scores(y[mask], p[mask], g[mask], binary),
            )
            if binary:
                item.update(
                    false_positive=int(((p[mask] >= 0.5) & (y[mask] == 0)).sum()),
                    false_negative=int(((p[mask] < 0.5) & (y[mask] == 1)).sum()),
                )
                if "auprc" in item:
                    mixed.append(item["auprc"])
            patient_rows.append(item)
        if binary:
            pooled["mixed_patients"] = len(mixed)
            if mixed:
                pooled["macro_patient_ap"] = float(np.mean(mixed))
            bins = np.minimum((p * 10).astype(int), 9)
            w = weights(g)
            for i in np.unique(bins):
                m = bins == i
                reliability.append(
                    dict(
                        model=name,
                        bin=int(i),
                        n=int(m.sum()),
                        predicted=float(np.average(p[m], weights=w[m])),
                        observed=float(np.average(y[m], weights=w[m])),
                    )
                )
        for key, subset in [("pooled", pooled)] + [
            (str(j), scores(y[b], p[b], g[b], binary))
            for j, (_, b, _) in enumerate(plans)
        ]:
            metrics.extend(
                dict(model=name, fold=key, metric=k, value=float(v), seed=cfg.seed)
                for k, v in subset.items()
            )
    protocol = dict(
        config=asdict(cfg),
        features=list(features),
        technical=list(technical),
        lineage=lineage,
        excluded=sorted(banned),
        partitions=partitions,
        membership_hash=membership_hash,
        split_hash=split_hash,
        matrix_sha256=hashlib.sha256(
            np.ascontiguousarray(x, dtype="<f8").tobytes() + y.astype("<f8").tobytes()
        ).hexdigest(),
    )
    return dict(
        oof=oof,
        metrics=pd.DataFrame(metrics),
        patients=pd.DataFrame(patient_rows),
        reliability=reliability,
        protocol=protocol,
        fit_log=logs,
        comparisons=bootstrap(y, pred, g, binary, cfg.draws, cfg.seed),
    )


def save_run(result, root, command):
    """Exclusive run directory. Manifest written last marks a complete run."""
    protocol = result["protocol"]
    now = datetime.now(timezone.utc)
    name = f"e3_{now:%Y%m%dT%H%M%S%fZ}_{digest(protocol)[:12]}"
    folder = Path(root) / name
    folder.mkdir(parents=True, exist_ok=False)
    for key in ("metrics", "oof", "patients"):
        result[key].to_csv(folder / f"{key}.csv", index=False, mode="x")
    for key in ("protocol", "fit_log", "comparisons", "reliability"):
        with (folder / f"{key}.json").open("x") as stream:
            json.dump(result[key], stream, sort_keys=True, indent=2, allow_nan=False)
    hashes = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(folder.iterdir())
    }
    manifest = dict(
        schema_version="1",
        run_id=name,
        created_at=now.isoformat(),
        seed=protocol["config"]["seed"],
        metrics_file="metrics.csv",
        artifacts=list(hashes),
        sha256=hashes,
        command=command,
        split_hash=protocol["split_hash"],
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            pandas=pd.__version__,
            sklearn=sklearn.__version__,
            scipy=scipy.__version__,
        ),
        device="cpu",
        notes="Only eligible development anchors. Undefined metrics omitted for single-class or constant inputs. Paired fixed-prediction intervals exclude training variability.",
    )
    path = folder / "manifest.json"
    with path.open("x") as stream:
        json.dump(manifest, stream, sort_keys=True, indent=2, allow_nan=False)
    validate_manifest(path)
    return path
