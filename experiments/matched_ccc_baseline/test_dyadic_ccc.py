"""Unit tests validating the exact mathematics of the matched dyadic CCC framework."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dyadic_ccc as dc  # noqa: E402


def _make_complete_directed_graph(n: int) -> tuple[np.ndarray, np.ndarray]:
    rows, cols = np.where(~np.eye(n, dtype=bool))
    return rows.astype(np.int64), cols.astype(np.int64)


@pytest.mark.parametrize("compatibility", ["product", "geom_mean", "co_detection"])
def test_complete_graph_exact_identity(compatibility: str):
    """On a complete graph without self-loops, E_sr == M_exact_sr for all (s, r) incl. s == r."""
    rng = np.random.default_rng(123)
    n = 60
    # Strong cis co-expression creates large self-loop bias if M_legacy were used
    z = rng.gamma(shape=2.0, scale=1.5, size=n)
    L = z + rng.uniform(0.0, 0.5, size=n)
    R = 2.0 * z + rng.uniform(0.0, 0.5, size=n)
    # Introduce exact zeros to test co_detection and product/geom_mean zero handling
    L[rng.random(n) < 0.3] = 0.0
    R[rng.random(n) < 0.25] = 0.0
    X = np.column_stack([L, R])
    labels = rng.integers(0, 3, size=n)
    rows, cols = _make_complete_directed_graph(n)

    setup = dc.prepare_dyadic_setup(
        X, ["L", "R"], [("L", "R")], rows, cols, compatibility=compatibility, kernel="uniform"
    )
    res = dc.compute_dyadic_scores(labels, 3, setup)
    np.testing.assert_allclose(res["edge"], res["matched_exact"], rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(res["ratio"], 1.0, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(res["delta"], 0.0, rtol=1e-12, atol=1e-12)


def test_self_loop_bias_exact_vs_legacy():
    """Verify M_exact_ss matches brute-force mean_{i!=j} L_i R_j and exposes M_legacy bias."""
    L = np.array([10.0, 0.0, 0.0, 0.0, 5.0])
    R = np.array([8.0, 0.0, 0.0, 0.0, 4.0])
    X = np.column_stack([L, R])
    labels = np.zeros(5, dtype=np.int64)
    rows, cols = _make_complete_directed_graph(5)

    brute_exact = float(np.mean([L[i] * R[j] for i in range(5) for j in range(5) if i != j]))
    expected_legacy = float(L.mean() * R.mean())
    expected_bias = (np.sum(L * R) - 5.0 * L.mean() * R.mean()) / (5.0 * 4.0)

    setup = dc.prepare_dyadic_setup(X, ["L", "R"], [("L", "R")], rows, cols, compatibility="product")
    res = dc.compute_dyadic_scores(labels, 1, setup)
    assert abs(res["matched_exact"][0, 0, 0] - brute_exact) < 1e-12
    assert abs(res["matched_legacy"][0, 0, 0] - expected_legacy) < 1e-12
    assert abs((res["matched_legacy"][0, 0, 0] - res["matched_exact"][0, 0, 0]) - expected_bias) < 1e-12
    assert res["matched_legacy"][0, 0, 0] > res["matched_exact"][0, 0, 0]


def test_sparse_matvec_matches_bruteforce_edge_list():
    """Verify sparse matrix accumulation matches explicit edge-by-edge weighted summation."""
    rng = np.random.default_rng(7)
    n = 80
    xy = rng.uniform(0, 100, size=(n, 2))
    X = rng.exponential(scale=1.2, size=(n, 2))
    labels = rng.integers(0, 3, size=n)
    rows, cols, dists = dc.build_knn_graph(xy, k=6)
    weights = dc.compute_edge_weights(dists, kernel="exp", scale_um=20.0)

    setup = dc.prepare_dyadic_setup(
        X, ["L", "R"], [("L", "R")], rows, cols, dists, compatibility="product", kernel="exp", scale_um=20.0
    )
    res = dc.compute_dyadic_scores(labels, 3, setup)

    for s in range(3):
        for r in range(3):
            m = (labels[rows] == s) & (labels[cols] == r)
            if m.any():
                brute = np.sum(weights[m] * X[rows[m], 0] * X[cols[m], 1]) / np.sum(weights[m])
                assert abs(res["edge"][0, s, r] - brute) < 1e-12
            else:
                assert np.isnan(res["edge"][0, s, r])


def test_within_type_expr_preserves_matched_baseline():
    """M_exact and M_legacy must be strictly invariant under within_type_expr permutation."""
    rng = np.random.default_rng(42)
    n = 120
    xy = rng.uniform(0, 200, size=(n, 2))
    X = rng.exponential(scale=1.0, size=(n, 2))
    labels = rng.integers(0, 3, size=n)
    rows, cols, dists = dc.build_knn_graph(xy, k=6)

    setup = dc.prepare_dyadic_setup(X, ["L", "R"], [("L", "R")], rows, cols, dists)
    interactions = [(str(s), str(r), "L", "R") for s in range(3) for r in range(3)]
    df, nulls, _ = dc.run_null_test(
        labels, 3, ["0", "1", "2"], setup, interactions,
        null_mode="within_type_expr", n_perms=100, seed=42,
    )
    assert np.max(np.std(nulls["matched_exact"], axis=0)) < 1e-12
    assert np.max(np.std(nulls["matched_legacy"], axis=0)) < 1e-12
    assert np.max(np.std(nulls["comp"], axis=0)) < 1e-12
    # Edge score should still vary across permutations
    assert np.min(np.std(nulls["edge"], axis=0)) > 1e-3
    assert np.all(np.isfinite(df["ratio_z"]))


def test_uniform_weights_match_unweighted_and_distance_monotonicity():
    """Kernel='uniform' equals unweighted; high short-range pairs give E_exp15 > E_exp50 > E_unif."""
    xy = np.array([
        [0.0, 0.0],   # sender 0 (close to receiver 2)
        [0.0, 50.0],  # sender 1 (far from receiver 2)
        [5.0, 0.0],   # receiver 2 (5 um from sender 0, 50.25 um from sender 1)
    ])
    X = np.array([
        [10.0, 0.0],
        [0.0, 0.0],
        [0.0, 10.0],
    ])
    labels = np.array([0, 0, 1], dtype=np.int64)
    rows, cols, dists = dc.build_radius_graph(xy, radius_um=60.0)

    e_vals = {}
    for name, kernel, scale in [
        ("unif", "uniform", 15.0),
        ("exp50", "exp", 50.0),
        ("exp15", "exp", 15.0),
        ("inv15", "inv", 15.0),
    ]:
        setup = dc.prepare_dyadic_setup(X, ["L", "R"], [("L", "R")], rows, cols, dists, kernel=kernel, scale_um=scale)
        res = dc.compute_dyadic_scores(labels, 2, setup)
        e_vals[name] = float(res["edge"][0, 0, 1])

    assert abs(e_vals["unif"] - 50.0) < 1e-12
    assert e_vals["exp15"] > e_vals["exp50"] > e_vals["unif"]
    assert e_vals["inv15"] > e_vals["unif"]


def test_planted_within_type_contact_signal_detected():
    """Planted contact-only coupling between type 0 and type 1 yields Q > 1.5 and p < 0.05."""
    rng = np.random.default_rng(10)
    n_pairs = 80
    # Place sender/receiver pairs close together in well-separated clusters (spaced 100 um apart)
    centers = np.column_stack([np.arange(n_pairs) * 100.0, np.zeros(n_pairs)])
    xy = np.vstack([centers, centers + np.array([5.0, 0.0])])
    labels = np.array([0] * n_pairs + [1] * n_pairs, dtype=np.int64)
    # Only the first half of pairs have high L and high R; second half have low
    high = np.arange(n_pairs) < (n_pairs // 2)
    L = np.zeros(2 * n_pairs)
    R = np.zeros(2 * n_pairs)
    L[:n_pairs] = np.where(high, 4.0, 0.2) + rng.uniform(0, 0.1, n_pairs)
    R[n_pairs:] = np.where(high, 4.0, 0.2) + rng.uniform(0, 0.1, n_pairs)
    X = np.column_stack([L, R])

    rows, cols, dists = dc.build_radius_graph(xy, radius_um=10.0)
    setup = dc.prepare_dyadic_setup(X, ["L", "R"], [("L", "R")], rows, cols, dists)
    df, _, _ = dc.run_null_test(
        labels, 2, ["S", "R"], setup, [("S", "R", "L", "R")],
        null_mode="within_type_expr", n_perms=200, seed=42,
    )
    row = df.iloc[0]
    assert row["ratio_obs"] > 1.5
    assert row["ratio_p_plus1"] < 0.05


def test_pure_type_expression_null_calibration():
    """Spatially segregated types with constant type-mean shift: global rejects M, within_type_expr stays calibrated."""
    n_fp = 0
    n_global_m_sig = 0
    n_trials = 40
    for trial in range(n_trials):
        rng = np.random.default_rng(1000 + trial)
        n_half = 100
        # Spatially segregated type 0 (left) vs type 1 (right), with a few border contacts
        xy0 = np.column_stack([rng.uniform(0, 55, n_half), rng.uniform(0, 100, n_half)])
        xy1 = np.column_stack([rng.uniform(45, 100, n_half), rng.uniform(0, 100, n_half)])
        xy = np.vstack([xy0, xy1])
        labels = np.array([0] * n_half + [1] * n_half, dtype=np.int64)
        # Type 0 expresses high L, type 1 expresses high R, spatially IID within each type
        L = np.concatenate([rng.normal(5.0, 1.0, n_half), rng.normal(0.5, 0.2, n_half)])
        R = np.concatenate([rng.normal(0.5, 0.2, n_half), rng.normal(5.0, 1.0, n_half)])
        X = np.clip(np.column_stack([L, R]), 0.0, None)
        rows, cols, dists = dc.build_knn_graph(xy, k=6)
        setup = dc.prepare_dyadic_setup(X, ["L", "R"], [("L", "R")], rows, cols, dists)

        if trial < 10:
            df_g, _, _ = dc.run_null_test(
                labels, 2, ["S", "R"], setup, [("S", "R", "L", "R")],
                null_mode="global_label", n_perms=100, seed=trial,
            )
            if df_g.iloc[0]["matched_exact_p_plus1"] < 0.05:
                n_global_m_sig += 1

        df_w, _, _ = dc.run_null_test(
            labels, 2, ["S", "R"], setup, [("S", "R", "L", "R")],
            null_mode="within_type_expr", n_perms=100, seed=trial,
        )
        if df_w.iloc[0]["ratio_p_plus1"] < 0.05:
            n_fp += 1

    assert n_global_m_sig == 10
    # Binomial 95% upper bound for p=0.05, n=40 is ~0.15
    assert n_fp / n_trials <= 0.15


def test_zero_expression_and_missing_edges():
    """All-zero gene yields M_exact=0, E=0, Q=NaN; zero edges yields insufficient_edges."""
    xy = np.array([[0.0, 0.0], [1.0, 0.0], [1000.0, 0.0], [1001.0, 0.0]])
    X = np.array([[5.0, 0.0], [3.0, 0.0], [2.0, 0.0], [4.0, 0.0]])
    labels = np.array([0, 0, 1, 1], dtype=np.int64)
    rows, cols, dists = dc.build_radius_graph(xy, radius_um=5.0)
    setup = dc.prepare_dyadic_setup(X, ["L", "R"], [("L", "R")], rows, cols, dists)
    df, _, _ = dc.run_null_test(
        labels, 2, ["A", "B"], setup,
        [("A", "A", "L", "R"), ("A", "B", "L", "R")],
        null_mode="within_type_expr", n_perms=50, seed=42,
    )
    row_aa = df.iloc[0]
    assert row_aa["matched_exact_obs"] == 0.0
    assert row_aa["edge_obs"] == 0.0
    assert np.isnan(row_aa["ratio_obs"])
    assert row_aa["edge_status"] == "evaluated"

    row_ab = df.iloc[1]
    assert row_ab["n_qualifying_edges"] == 0
    assert row_ab["edge_status"] == "insufficient_edges"
    assert np.isnan(row_ab["edge_obs"])


def test_boundary_mask_and_seed_determinism():
    """Interior mask excludes margins correctly and identical seeds give bit-identical nulls."""
    xy = np.array([[0.0, 0.0], [15.0, 50.0], [50.0, 50.0], [95.0, 50.0], [100.0, 100.0]])
    mask = dc.interior_cell_mask(xy, margin_um=20.0)
    assert mask.tolist() == [False, False, True, False, False]

    rng = np.random.default_rng(5)
    xy2 = rng.uniform(0, 100, size=(50, 2))
    X2 = rng.exponential(size=(50, 2))
    labels2 = rng.integers(0, 2, size=50)
    r2, c2, d2 = dc.build_knn_graph(xy2, k=5)
    setup = dc.prepare_dyadic_setup(X2, ["L", "R"], [("L", "R")], r2, c2, d2)
    df1, n1, _ = dc.run_null_test(labels2, 2, ["A", "B"], setup, [("A", "B", "L", "R")], seed=99, n_perms=50)
    df2, n2, _ = dc.run_null_test(labels2, 2, ["A", "B"], setup, [("A", "B", "L", "R")], seed=99, n_perms=50)
    np.testing.assert_array_equal(n1["ratio"], n2["ratio"])
    assert float(df1.iloc[0]["ratio_p_plus1"]) == float(df2.iloc[0]["ratio_p_plus1"])


def test_within_type_tile_expr_removes_zonation():
    """Smooth regional gradient inflates Q under within_type_expr but not under within_type_tile_expr."""
    rng = np.random.default_rng(2026)
    n = 400
    xy = rng.uniform(0, 400, size=(n, 2))
    labels = rng.integers(0, 2, size=n)
    # Strong regional gradient in both L and R with NO cell-contact coupling
    grad = (xy[:, 0] > 200.0).astype(np.float64) * 5.0
    L = grad + rng.uniform(0.5, 1.5, size=n)
    R = grad + rng.uniform(0.5, 1.5, size=n)
    X = np.column_stack([L, R])
    rows, cols, dists = dc.build_knn_graph(xy, k=6)
    setup = dc.prepare_dyadic_setup(X, ["L", "R"], [("L", "R")], rows, cols, dists)

    df_wt, _, _ = dc.run_null_test(
        labels, 2, ["A", "B"], setup, [("A", "B", "L", "R")],
        null_mode="within_type_expr", n_perms=200, seed=42,
    )
    df_tile, _, _ = dc.run_null_test(
        labels, 2, ["A", "B"], setup, [("A", "B", "L", "R")],
        null_mode="within_type_tile_expr", n_perms=200, seed=42, xy=xy, tile_size_um=50.0,
    )
    assert df_wt.iloc[0]["ratio_z"] > 5.0
    assert df_wt.iloc[0]["ratio_p_plus1"] < 0.05
    assert abs(df_tile.iloc[0]["ratio_z"]) < df_wt.iloc[0]["ratio_z"] * 0.3
