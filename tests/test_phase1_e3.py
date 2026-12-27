"""E3a synthetic-only tests. No thesis data or persistent results."""

from dataclasses import replace
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from src.phase1 import e3_traditional_ml_baselines as ml
from src.baseline.schemas import validate_manifest


def fixture(binary=True):
    rng = np.random.default_rng(142)
    groups = np.repeat([f"P{i:02d}" for i in range(12)], np.arange(8, 20))
    n = len(groups)
    table = pd.DataFrame(
        rng.normal(size=(n, 3)),
        columns=["a", "b", "qc"],
        index=[f"anchor{i}" for i in range(n)],
    )
    y = (table.a - 0.4 * table.b + rng.normal(size=n) * 0.7).to_numpy()
    if binary:
        y = (y > 0).astype(int)
    table.iloc[::9, 1] = np.nan
    cfg = ml.Config(
        "binary" if binary else "continuous",
        "synthetic",
        "v1",
        "fixture",
        outer=3,
        inner=2,
        trees=5,
        iterations=5,
        strengths=(1.0,),
        draws=2000,
    )
    return (
        table,
        y,
        groups,
        dict(
            features=["a", "b"],
            technical=["qc"],
            dependencies={"a": ["A"], "b": ["B"], "qc": ["allowed_depth"]},
            forbidden=["S"],
            cfg=cfg,
        ),
    )


class E3(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runs = []
        for binary in [True, False]:
            x, y, g, opts = fixture(binary)
            cls.runs.append(ml.evaluate(x, y, g, **opts))

    def test_partitions_and_progressive_models(self):
        for run in self.runs:
            o = run["oof"]
            self.assertTrue(o.anchor_id.is_unique)
            self.assertTrue(o.groupby("patient_id").outer_fold.nunique().eq(1).all())
            self.assertTrue(np.isfinite(o[list(ml.LADDER)]).all().all())
            for fold in run["protocol"]["partitions"]:
                a, b = map(set, (fold["train"], fold["test"]))
                self.assertFalse(a & b)
                val = sum(fold["inner_validation"], [])
                self.assertCountEqual(val, a)
                self.assertFalse(set(val) & b)
            self.assertEqual(len(run["comparisons"]), 9)
            self.assertTrue(all(c["draws"] == 2000 for c in run["comparisons"]))

    def test_calibration_and_metrics(self):
        run = self.runs[0]
        self.assertEqual(
            {r["calibration"] for r in run["fit_log"]}, {"grouped_sigmoid"}
        )
        metrics = (
            run["metrics"]
            .query("fold=='pooled' and model=='ridge'")
            .set_index("metric")
            .value
        )
        for key in [
            "calibration_slope",
            "calibration_intercept",
            "auprc",
            "auroc",
            "brier",
            "macro_f1",
            "balanced_accuracy",
            "sensitivity",
            "specificity",
        ]:
            self.assertTrue(np.isfinite(metrics[key]))
        self.assertTrue(
            run["oof"][list(ml.LADDER)].apply(lambda s: s.between(0, 1)).all().all()
        )
        self.assertEqual(
            sum(r["n"] for r in run["reliability"]), len(run["oof"]) * len(ml.LADDER)
        )
        self.assertEqual(set(self.runs[1]["metrics"].metric), {"mae", "r2"})

    def test_scaler_and_calibration_ignore_outer_data(self):
        x, y, g, opts = fixture()
        opts["cfg"] = replace(
            opts["cfg"], models=ml.LADDER[:3], strengths=(0.1, 1.0), draws=10
        )
        folds = np.repeat(np.arange(12) % 3, np.arange(8, 20))
        before = ml.evaluate(x, y, g, outer_ids=folds, **opts)
        held = folds == 0
        expected = np.average(x.a[~held], weights=ml.weights(g[~held]))
        x.loc[held, "a"] += 1e6
        y[held] = 1 - y[held]
        after = ml.evaluate(x, y, g, outer_ids=folds, **opts)

        def row(d):
            return next(
                r for r in d["fit_log"] if r["model"] == "ridge" and r["outer"] == 0
            )

        self.assertEqual(row(before), row(after))
        self.assertAlmostEqual(row(after)["training_mean"][0], expected)
        self.assertEqual(
            before["protocol"]["split_hash"], after["protocol"]["split_hash"]
        )
        self.assertNotEqual(
            before["protocol"]["matrix_sha256"], after["protocol"]["matrix_sha256"]
        )
        # A label-only perturbation must also leave held predictions unchanged.
        x2 = fixture()[0]
        new = ml.evaluate(x2, y, g, outer_ids=folds, **opts)
        np.testing.assert_array_equal(before["oof"].ridge[held], new["oof"].ridge[held])

    def test_mask_and_derived_leakage(self):
        d = pd.DataFrame({"A": [1, 0, 3], "s": [1, 4, 0], "B": [4, 0, 1]})
        a = ml.masked_log_counts(d, ["S"])
        d["s"] = [10000000, 0, 3]
        b = ml.masked_log_counts(d, ["S"])
        self.assertEqual(a.to_numpy().tobytes(), b.to_numpy().tobytes())
        self.assertEqual(list(a), ["A", "B"])
        self.assertTrue((a.iloc[1] == 0).all())
        x, y, g, opts = fixture()
        opts["dependencies"]["qc"].append("s")
        with self.assertRaisesRegex(ValueError, "forbidden"):
            ml.evaluate(x, y, g, **opts)

    def test_invalid_splits_and_support(self):
        x, y, g, opts = fixture()
        with self.assertRaisesRegex(ValueError, "shared support"):
            ml.evaluate(x, y, g, members={k: ["same_cell"] for k in x.index}, **opts)
        with self.assertRaisesRegex(ValueError, "patient overlap"):
            ml.evaluate(x, y, g, outer_ids=np.arange(len(x)) % 2, **opts)
        with self.assertRaisesRegex(ValueError, "trainable"):
            ml.evaluate(x, y, ["one"] * len(y), **opts)
        with self.assertRaisesRegex(ValueError, "misaligned"):
            ml.evaluate(x, pd.Series(y), g, **opts)

    def test_patient_weights_and_reference(self):
        y = np.array([0.0, 0.0, 0.0, 1.0])
        g = np.array(["a", "a", "a", "b"])
        self.assertAlmostEqual(ml.constant(y, g, True), 0.5)
        self.assertEqual(
            ml.constant(
                np.array([9.0, 9.0, 9.0, 1.0, 2.0]), np.array(list("aaabc")), False
            ),
            2.0,
        )
        self.assertEqual(
            set(ml.scores(y[:3], y[:3], g[:3], True)), {"brier", "prevalence"}
        )

    def test_paired_bootstrap_against_literal_patient_resampling(self):
        y = np.array([0, 1, 0, 1, 1, 0, 0, 1])
        g = np.array(list("aabbbccc"))
        p = np.array([0.4, 0.7, 0.8, 0.7, 0.7, 0.2, 0.3, 0.3])
        pred = dict(constant=np.full(8, 0.5), technical=p, ridge=p.copy())
        a = ml.bootstrap(y, pred, g, True)
        self.assertEqual(a, ml.bootstrap(y, pred, g, True))
        self.assertEqual([a[-1][k] for k in ["gain", "low", "high"]], [0.0, 0.0, 0.0])
        ref = []
        for mult in np.random.default_rng(42).multinomial(3, [1 / 3] * 3, size=50):
            w = ml.weights(g) * mult[np.unique(g, return_inverse=True)[1]]
            ref.append(
                average_precision_score(y, p, sample_weight=w)
                - np.average(y, weights=w)
            )
        small = ml.bootstrap(y, pred, g, True, 50)
        np.testing.assert_allclose(
            [small[0]["low"], small[0]["high"]],
            np.percentile(ref, [2.5, 97.5]),
            atol=1e-12,
        )
        one = ml.bootstrap(
            np.array([0, 1]),
            {k: v[:2] for k, v in pred.items()},
            np.array(["u", "v"]),
            True,
            100,
        )
        self.assertGreater(one[0]["invalid"], 0)

    def test_mae_orientation(self):
        y = np.array([1.0, 1.0, 1.0, 3.0])
        pred = dict(constant=np.zeros(4), technical=y + 2, ridge=y)
        result = ml.bootstrap(y, pred, np.array(list("aaab")), False)
        self.assertAlmostEqual(result[-2]["gain"], 2.0)
        self.assertAlmostEqual(result[-1]["low"], 2.0)

    def test_frozen_registry_replay_and_drift(self):
        x, y, g, opts = fixture(False)
        opts["cfg"] = replace(opts["cfg"], models=ml.LADDER[:3], draws=10)
        first = self.runs[1]
        folds = first["oof"].outer_fold.to_numpy()
        key = first["protocol"]["split_hash"]
        replay = ml.evaluate(x, y, g, outer_ids=folds, expected_split_hash=key, **opts)
        np.testing.assert_array_equal(first["oof"].ridge, replay["oof"].ridge)
        with patch.object(
            ml, "fit", side_effect=AssertionError("fit before split check")
        ):
            with self.assertRaisesRegex(ValueError, "frozen split"):
                ml.evaluate(
                    x,
                    y,
                    g,
                    outer_ids=folds,
                    expected_split_hash=key,
                    members={i: [i] for i in x.index},
                    **opts,
                )

    def test_small_group_fallback(self):
        y = np.array([1, 1, 0, 0, 1, 0])
        g = np.array(list("aabbcc"))
        plans = ml.splits(y, g, "binary", 3)
        self.assertEqual(len(plans), 3)
        for a, b in plans:
            self.assertEqual(len(set(y[a])), 2)
            self.assertFalse(set(g[a]) & set(g[b]))

    def test_immutable_manifest(self):
        with TemporaryDirectory() as dirname:
            with patch.object(ml, "datetime", wraps=ml.datetime) as clock:
                clock.now.return_value = ml.datetime(2026, 1, 1, tzinfo=ml.timezone.utc)
                for run in self.runs:
                    path = ml.save_run(run, Path(dirname), "synthetic test")
                    data = validate_manifest(path)
                    for f, h in data["sha256"].items():
                        self.assertEqual(
                            hashlib.sha256((path.parent / f).read_bytes()).hexdigest(),
                            h,
                        )
                    with self.assertRaises(FileExistsError):
                        ml.save_run(run, Path(dirname), "synthetic test")
                    self.assertEqual(json.loads(path.read_text()), data)


if __name__ == "__main__":
    unittest.main()
