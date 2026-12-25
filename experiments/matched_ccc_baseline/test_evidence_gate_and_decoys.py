"""Unit tests for the AAAI-derived evidence gate, decoy audit, and evidence ledger."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.stats import t as t_dist

sys.path.insert(0, str(Path(__file__).resolve().parent))
import decoy_audit as da  # noqa: E402
import evidence_gate as eg  # noqa: E402


def test_morans_i_and_effective_n():
    """Uncorrelated blocks keep n_eff == n; strongly clustered blocks shrink n_eff."""
    grid = np.array([[i, j] for i in range(6) for j in range(6)], dtype=np.int64)
    # Strong spatial gradient -> high Moran's I
    clustered = grid[:, 0].astype(np.float64) * 3.0 + grid[:, 1].astype(np.float64) * 0.5
    I_hi, n_hi, n_eff_hi = eg.morans_i_effective_n(clustered, grid)
    assert I_hi > 0.5
    assert n_hi == 36
    assert 2.0 <= n_eff_hi < n_hi / 2.0

    # Checkerboard -> negative Moran's I -> n_eff unchanged at n
    checker = ((grid[:, 0] + grid[:, 1]) % 2).astype(np.float64) * 2.0 - 1.0
    I_neg, n_neg, n_eff_neg = eg.morans_i_effective_n(checker, grid)
    assert I_neg < 0.0
    assert n_eff_neg == float(n_neg)


def test_mde_z_formula():
    """Verify exact analytical MDE_z formula matches (t_{1-a/2,nu} + t_{power,nu}) * SE."""
    se, n_eff, alpha_star, power = 0.025, 16.0, 0.01, 0.80
    nu = n_eff - 1.0
    expected = (t_dist.ppf(1.0 - alpha_star / 2.0, df=nu) + t_dist.ppf(power, df=nu)) * se
    got = eg.minimum_detectable_effect_z(se, n_eff, alpha_star=alpha_star, power=power)
    assert abs(got - expected) < 1e-12


def test_base_rate_pr_plus_worked_example():
    """Reproduce AAAI Bridge Appendix B worked example: PR+ = 0.447."""
    pr = eg.base_rate_false_share(pi=28.0 / 800.0, tau=26.0 / 28.0, phi=21.0 / 772.0)
    assert abs(pr - 0.4468085) < 1e-3


def test_reporting_ceiling_lambda_and_abstention():
    """Missing targets must yield 'untestable' abstention and ceiling <= 3."""
    assert eg.compute_reporting_ceiling(True, "supported", "not_supported", "untestable") == 2
    assert eg.compute_reporting_ceiling(True, "supported", "supported", "untestable") == 3
    assert eg.compute_reporting_ceiling(True, "supported", "supported", "supported") == 4
    assert eg.compute_reporting_ceiling(False, "not_supported", "not_supported", "not_supported") == 0

    rng = np.random.default_rng(1)
    xy = rng.uniform(0, 100, size=(80, 2))
    labels = np.array([0] * 40 + [1] * 40, dtype=np.int64)
    expr = rng.exponential(size=80)
    rec = eg.evaluate_claim_evidence_ledger(
        "A", "B", "L", "R", e1_prior=True, e2_status="supported", e3_status="supported",
        xy=xy, labels=labels, sender_id=0, receiver_id=1,
        ligand_norm=expr, receptor_norm=expr, library_sizes=np.full(80, 100.0),
        target_matrix_norm=None, min_targets=3,
    )
    assert rec["e4_status"] == "untestable"
    assert rec["reporting_ceiling_lambda"] == 3


def test_count_only_decoy_caught_by_sender_count_adjustment():
    """Targets following only sender_count pass unadjusted but fail sender-count adjustment."""
    rng = np.random.default_rng(11)
    n_s, n_r = 150, 250
    xy_s = rng.uniform(0, 200, size=(n_s, 2))
    xy_r = rng.uniform(0, 200, size=(n_r, 2))
    xy = np.vstack([xy_s, xy_r])
    labels = np.array([0] * n_s + [1] * n_r, dtype=np.int64)
    # Ligand expression is random IID noise unrelated to sender count
    lig = np.concatenate([rng.uniform(0.5, 4.0, n_s), np.zeros(n_r)])
    rec = np.concatenate([np.zeros(n_s), np.ones(n_r)])
    cov = eg.compute_receiver_covariates(xy, labels, 0, 1, lig, rec, np.full(n_s + n_r, 100.0), radius_um=30.0)
    # Response depends strictly on sender_count (count-only decoy)
    resp = 2.0 * cov["sender_count"] + rng.normal(0.0, 0.5, n_r)
    tiles, _ = eg.assign_grid_tiles(cov["xy_recv"], tile_size_um=200.0)

    r_u = eg.partial_corr_within_tiles(cov["exposure"], resp, tiles, None, n_perms=200, seed=42)
    r_sc = eg.partial_corr_within_tiles(
        cov["exposure"], resp, tiles, cov["sender_count"][:, None], n_perms=200, seed=42
    )
    assert r_u["rho"] > 0.4 and r_u["p_plus1"] < 0.05
    assert abs(r_sc["rho"]) < 0.15 and r_sc["p_plus1"] > 0.05


def test_ligand_plant_survives_sender_count_adjustment():
    """Targets tracking sender ligand intensity survive sender-count conditioning."""
    rng = np.random.default_rng(12)
    n_s, n_r = 150, 250
    xy_s = rng.uniform(0, 200, size=(n_s, 2))
    xy_r = rng.uniform(0, 200, size=(n_r, 2))
    xy = np.vstack([xy_s, xy_r])
    labels = np.array([0] * n_s + [1] * n_r, dtype=np.int64)
    lig = np.concatenate([rng.choice([0.1, 5.0], size=n_s), np.zeros(n_r)])
    rec = np.concatenate([np.zeros(n_s), np.ones(n_r)])
    cov = eg.compute_receiver_covariates(xy, labels, 0, 1, lig, rec, np.full(n_s + n_r, 100.0), radius_um=30.0)
    resp = 1.5 * cov["exposure"] + rng.normal(0.0, 0.5, n_r)
    tiles, _ = eg.assign_grid_tiles(cov["xy_recv"], tile_size_um=200.0)

    r_u = eg.partial_corr_within_tiles(cov["exposure"], resp, tiles, None, n_perms=200, seed=42)
    r_sc = eg.partial_corr_within_tiles(
        cov["exposure"], resp, tiles, cov["sender_count"][:, None], n_perms=200, seed=42
    )
    assert r_u["rho"] > 0.5 and r_u["p_plus1"] < 0.05
    assert r_sc["rho"] > 0.4 and r_sc["p_plus1"] < 0.05


def test_competing_sender_conditioning_fixes_wrong_attribution():
    """Co-localized decoy sender A loses significance when conditioning on true sender C."""
    rng = np.random.default_rng(13)
    n = 120
    # Decoy A (type 0) and true sender C (type 2) sit right next to receiver B (type 1)
    xy_c = rng.uniform(0, 200, size=(n, 2))
    xy_a = xy_c + rng.normal(0, 4.0, size=(n, 2))
    xy_b = xy_c + rng.normal(0, 8.0, size=(n, 2))
    xy = np.vstack([xy_a, xy_b, xy_c])
    labels = np.array([0] * n + [1] * n + [2] * n, dtype=np.int64)
    # Correlated spatial ligand values for decoy A and true sender C, but with independent noise
    shared = rng.uniform(0.5, 4.0, size=n)
    lig_a = shared + rng.normal(0, 0.4, size=n)
    lig_c = shared + rng.normal(0, 0.4, size=n)
    lig = np.clip(np.concatenate([lig_a, np.zeros(n), lig_c]), 0.0, None)
    rec = np.concatenate([np.zeros(n), np.ones(n), np.zeros(n)])

    cov_a = eg.compute_receiver_covariates(xy, labels, 0, 1, lig, rec, np.full(3 * n, 100.0), radius_um=30.0)
    cov_c = eg.compute_receiver_covariates(xy, labels, 2, 1, lig, rec, np.full(3 * n, 100.0), radius_um=30.0)
    # Only true sender C drives the response
    resp = 2.0 * cov_c["exposure"] + rng.normal(0.0, 0.4, size=n)
    tiles, _ = eg.assign_grid_tiles(cov_a["xy_recv"], tile_size_um=200.0)

    decoy_marg = eg.partial_corr_within_tiles(cov_a["exposure"], resp, tiles, None, n_perms=200, seed=42)
    decoy_cond = eg.partial_corr_within_tiles(
        cov_a["exposure"], resp, tiles, cov_a["competing_exposure"][:, None], n_perms=200, seed=42
    )
    true_cond = eg.partial_corr_within_tiles(
        cov_c["exposure"], resp, tiles, cov_c["competing_exposure"][:, None], n_perms=200, seed=42
    )
    assert decoy_marg["rho"] > 0.4 and decoy_marg["p_plus1"] < 0.05
    assert abs(decoy_cond["rho"]) < 0.25 and decoy_cond["p_plus1"] > 0.05
    assert true_cond["rho"] > 0.35 and true_cond["p_plus1"] < 0.05


def test_half_ligand_binomial_conservation():
    """Exact conservation L_drive + L_obs == L_counts and deterministic seed."""
    rng = np.random.default_rng(7)
    lc = rng.poisson(lam=3.5, size=500).astype(np.int64)
    d1, o1 = da.plant_half_ligand_split(lc, np.random.default_rng(99))
    d2, o2 = da.plant_half_ligand_split(lc, np.random.default_rng(99))
    np.testing.assert_array_equal(d1 + o1, lc)
    np.testing.assert_array_equal(d1, d2)
    np.testing.assert_array_equal(o1, o2)
    assert np.all(d1 >= 0) and np.all(o1 >= 0)


def test_density_normalization_confound_detection():
    """Library size dropping with local density creates a false signal in norm counts, not raw counts."""
    rng = np.random.default_rng(21)
    n_s, n_r = 160, 240
    xy_s = rng.uniform(0, 200, size=(n_s, 2))
    xy_r = rng.uniform(0, 200, size=(n_r, 2))
    xy = np.vstack([xy_s, xy_r])
    labels = np.array([0] * n_s + [1] * n_r, dtype=np.int64)
    lig = np.concatenate([rng.uniform(1.0, 2.0, n_s), np.zeros(n_r)])
    rec = np.concatenate([np.zeros(n_s), np.ones(n_r)])
    cov = eg.compute_receiver_covariates(xy, labels, 0, 1, lig, rec, np.full(n_s + n_r, 100.0), radius_um=30.0)
    # Library size falls sharply with local density; target raw count is constant (no signal!)
    lib_r = np.maximum(40.0, 300.0 - 10.0 * cov["local_density"])
    raw_target = rng.poisson(lam=5.0, size=n_r).astype(np.float64)
    lbar = float(np.median(lib_r))
    norm_target = np.log1p(raw_target * (lbar / lib_r))
    raw_log = np.log1p(raw_target)
    tiles, _ = eg.assign_grid_tiles(cov["xy_recv"], tile_size_um=200.0)

    r_norm = eg.partial_corr_within_tiles(cov["exposure"], norm_target, tiles, None, n_perms=200, seed=42)
    r_raw = eg.partial_corr_within_tiles(cov["exposure"], raw_log, tiles, None, n_perms=200, seed=42)
    assert r_norm["rho"] > 0.25 and r_norm["p_plus1"] < 0.05
    assert abs(r_raw["rho"]) < 0.15 and r_raw["p_plus1"] > 0.05


def test_split_half_replication_catches_one_sided_artifact():
    """One-sided signal fails split-half replication; bilateral signal passes."""
    rng = np.random.default_rng(31)
    n = 200
    xy = np.column_stack([rng.uniform(0, 200, n), rng.uniform(0, 100, n)])
    exp = rng.normal(0, 1, n)
    tiles = np.zeros(n, dtype=np.int64)
    # Left-only signal
    resp_left = np.where(xy[:, 0] <= 100.0, 2.0 * exp, 0.0) + rng.normal(0, 0.5, n)
    sh_one = eg.split_half_replication(xy, exp, resp_left, tiles, n_perms=200, seed=42)
    assert sh_one["replicates"] is False

    # Bilateral signal
    resp_both = 1.5 * exp + rng.normal(0, 0.5, n)
    sh_both = eg.split_half_replication(xy, exp, resp_both, tiles, n_perms=200, seed=42)
    assert sh_both["replicates"] is True
