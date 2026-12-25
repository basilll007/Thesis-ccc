"""Deterministic tissue-grounded CCC evidence gate and E1-E4 ledger.

Implements core verification functions from the repository's three AAAI 2027
submissions in Papers/:
  1. Phantom Claims (Ebinesar et al.): within-tile exposure-response claim gate
     (exp(-2 d / r) kernel), split-half replication, 'untestable' abstention,
     base-rate law PR+, library-size vs local-density diagnostic, and competing-
     sender conditioning.
  2. Passing the Null Is Not Enough: four-level evidence grader (R1-R4),
     Adjusted Level 4 (sender-count covariate repair), Moran's I effective block
     count n_eff = max(2, n (1 - I) / (1 + I)) for I > 0.2, 80%-power MDE_z,
     and non-target specificity check.
  3. AAAI Bridge 2027: E1-E5 evidence categories and binding reporting ceiling
     lambda(c) = max({b(c)} U {lev(e) : e in E(c)}).
"""
from __future__ import annotations

from typing import Literal, Sequence

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import beta as beta_dist
from scipy.stats import t as t_dist

EvidenceStatus = Literal["supported", "not_supported", "underpowered", "untestable"]


def assign_grid_tiles(
    xy: np.ndarray,
    tile_size_um: float = 250.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Assign 2D coordinates to fixed square tiles anchored at (min_x, min_y).

    Returns:
      tile_codes: (N,) compact integer tile IDs 0..M-1.
      tile_grid_xy: (M, 2) integer grid coordinates (gx, gy) for rook adjacency.
    """
    xy = np.asarray(xy, dtype=np.float64)
    if xy.shape[0] == 0:
        return np.array([], dtype=np.int64), np.zeros((0, 2), dtype=np.int64)
    origin = xy.min(axis=0)
    grid = np.floor((xy - origin) / tile_size_um).astype(np.int64)
    uniq, inverse = np.unique(grid, axis=0, return_inverse=True)
    return inverse.astype(np.int64), uniq.astype(np.int64)


def compute_receiver_covariates(
    xy: np.ndarray,
    labels: np.ndarray,
    sender_id: int,
    receiver_id: int,
    ligand_expr: np.ndarray,
    receptor_expr: np.ndarray,
    library_sizes: np.ndarray,
    radius_um: float = 30.0,
    ligand_raw_counts: np.ndarray | None = None,
    receptor_raw_counts: np.ndarray | None = None,
) -> dict:
    """Compute receiver-level exposure, sender count, local density, and competing exposure.

    Kernel matches Phantom Claims Eq. (2) / Passing the Null:
      E_i = sum_{j in sender, 0 < d_ij <= r} x_{L,j} * exp(-2 * d_ij / r).
    """
    xy = np.asarray(xy, dtype=np.float64)
    labels = np.asarray(labels, dtype=np.int64)
    lig = np.asarray(ligand_expr, dtype=np.float64)
    rec = np.asarray(receptor_expr, dtype=np.float64)
    lib = np.asarray(library_sizes, dtype=np.float64)

    lig_pos = (lig > 0) if ligand_raw_counts is None else (np.asarray(ligand_raw_counts) > 0)
    rec_pos = (rec > 0) if receptor_raw_counts is None else (np.asarray(receptor_raw_counts) > 0)

    recv_idx = np.flatnonzero(labels == receiver_id)
    n_recv = len(recv_idx)
    if n_recv == 0:
        empty = np.array([], dtype=np.float64)
        return {
            "recv_idx": recv_idx,
            "xy_recv": np.zeros((0, 2), dtype=np.float64),
            "exposure": empty,
            "sender_count": empty,
            "local_density": empty,
            "competing_exposure": empty,
            "log_lib": empty,
            "n_lr_pairs_within_r": 0,
            "n_distinct_l_senders": 0,
            "n_distinct_r_receivers": 0,
            "corr_exposure_sender_count": np.nan,
        }

    xy_recv = xy[recv_idx]
    tree_all = cKDTree(xy)
    tree_recv = cKDTree(xy_recv)
    coo = tree_recv.sparse_distance_matrix(tree_all, max_distance=radius_um, output_type="coo_matrix")

    a = coo.row.astype(np.int64)
    b = coo.col.astype(np.int64)
    d = coo.data.astype(np.float64)
    # Exclude self-loops explicitly (when sender_id == receiver_id or for local density)
    nonself = (b != recv_idx[a]) & (d > 0.0)
    a, b, d = a[nonself], b[nonself], d[nonself]

    w = np.exp(-2.0 * d / radius_um)
    is_sender = labels[b] == sender_id
    is_competing = ~is_sender

    exposure = np.bincount(a[is_sender], weights=w[is_sender] * lig[b[is_sender]], minlength=n_recv)
    sender_count = np.bincount(a[is_sender], minlength=n_recv).astype(np.float64)
    local_density = np.bincount(a, minlength=n_recv).astype(np.float64)
    competing_exposure = np.bincount(
        a[is_competing], weights=w[is_competing] * lig[b[is_competing]], minlength=n_recv
    )
    log_lib = np.log1p(np.maximum(lib[recv_idx], 0.0))

    lr_mask = is_sender & lig_pos[b] & rec_pos[recv_idx[a]]
    n_lr_pairs = int(lr_mask.sum())
    n_distinct_senders = int(np.unique(b[lr_mask]).size) if n_lr_pairs > 0 else 0
    n_distinct_receivers = int(np.unique(recv_idx[a[lr_mask]]).size) if n_lr_pairs > 0 else 0

    if np.std(exposure) > 1e-12 and np.std(sender_count) > 1e-12:
        exposed = sender_count > 0
        if exposed.sum() >= 3 and np.std(exposure[exposed]) > 1e-12 and np.std(sender_count[exposed]) > 1e-12:
            corr_es = float(np.corrcoef(exposure[exposed], sender_count[exposed])[0, 1])
        else:
            corr_es = float(np.corrcoef(exposure, sender_count)[0, 1])
    else:
        corr_es = np.nan

    return {
        "recv_idx": recv_idx,
        "xy_recv": xy_recv,
        "exposure": exposure.astype(np.float64),
        "sender_count": sender_count,
        "local_density": local_density,
        "competing_exposure": competing_exposure.astype(np.float64),
        "log_lib": log_lib.astype(np.float64),
        "n_lr_pairs_within_r": n_lr_pairs,
        "n_distinct_l_senders": n_distinct_senders,
        "n_distinct_r_receivers": n_distinct_receivers,
        "corr_exposure_sender_count": corr_es,
    }


def morans_i_effective_n(
    block_values: np.ndarray,
    block_grid_xy: np.ndarray,
) -> tuple[float, int, float]:
    """Compute rook-neighbor Moran's I and effective block count n_eff.

    Matches Passing the Null Appendix A:
      I = n * sum_{(i,j)} d_i d_j / (W * sum_i d_i^2)
      n_eff = max(2, n * (1 - I) / (1 + I))  if I > 0.2 else n.
    """
    vals = np.asarray(block_values, dtype=np.float64)
    grid = np.asarray(block_grid_xy, dtype=np.int64)
    ok = np.isfinite(vals)
    vals = vals[ok]
    grid = grid[ok]
    n = int(len(vals))
    if n < 3:
        return np.nan, n, float(n)

    dev = vals - np.mean(vals)
    denom = float(np.sum(dev * dev))
    if denom <= 1e-18:
        return 0.0, n, float(n)

    pos_to_idx = {(int(g[0]), int(g[1])): i for i, g in enumerate(grid)}
    num = 0.0
    W = 0
    for i, (gx, gy) in enumerate(grid):
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = pos_to_idx.get((int(gx) + dx, int(gy) + dy))
            if j is not None:
                num += dev[i] * dev[j]
                W += 1
    if W == 0:
        return 0.0, n, float(n)

    I = (n * num) / (W * denom)
    if np.isfinite(I) and I > 0.2:
        n_eff = max(2.0, n * (1.0 - I) / (1.0 + I))
    else:
        n_eff = float(n)
    return float(I), n, float(n_eff)


def minimum_detectable_effect_z(
    se: float,
    n_eff: float,
    alpha_star: float = 0.05,
    power: float = 0.80,
) -> float:
    """Compute 80%-power MDE_z = (t_{1-alpha*/2, nu} + t_{power, nu}) * SE."""
    if not np.isfinite(se) or se <= 0 or not np.isfinite(n_eff) or n_eff <= 1.0:
        return np.nan
    nu = max(1.0, float(n_eff) - 1.0)
    crit = float(t_dist.ppf(1.0 - alpha_star / 2.0, df=nu))
    pwr = float(t_dist.ppf(power, df=nu))
    return (crit + pwr) * float(se)


def _center_within_groups(arr: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """Subtract group mean from every column of 2D array `arr`."""
    uniq, inv = np.unique(groups, return_inverse=True)
    counts = np.bincount(inv, minlength=len(uniq)).astype(np.float64)
    out = np.empty_like(arr, dtype=np.float64)
    for c in range(arr.shape[1]):
        sums = np.bincount(inv, weights=arr[:, c], minlength=len(uniq))
        means = sums / np.maximum(counts, 1.0)
        out[:, c] = arr[:, c] - means[inv]
    return out


def _orthogonalize(A: np.ndarray, C: np.ndarray | None) -> tuple[np.ndarray, int]:
    """Project columns of A orthogonal to the column space of C via SVD."""
    if C is None or C.shape[1] == 0:
        return A, 0
    norms = np.linalg.norm(C, axis=0)
    keep = norms > 1e-12
    if not np.any(keep):
        return A, 0
    Cn = C[:, keep] / norms[keep]
    u, s, _ = np.linalg.svd(Cn, full_matrices=False)
    rank_mask = s > 1e-8
    if not np.any(rank_mask):
        return A, 0
    q = u[:, rank_mask]
    return A - q @ (q.T @ A), int(rank_mask.sum())


def _pearson_1d(x: np.ndarray, y: np.ndarray) -> float:
    nx = np.linalg.norm(x)
    ny = np.linalg.norm(y)
    if nx <= 1e-12 or ny <= 1e-12:
        return 0.0
    return float(np.clip(np.dot(x, y) / (nx * ny), -1.0, 1.0))


def partial_corr_within_tiles(
    exposure: np.ndarray,
    response: np.ndarray,
    tile_codes: np.ndarray,
    covariates: np.ndarray | None = None,
    n_perms: int = 500,
    seed: int = 42,
) -> dict:
    """Within-tile centered partial Pearson correlation with within-tile permutation null."""
    x = np.asarray(exposure, dtype=np.float64)
    y = np.asarray(response, dtype=np.float64)
    tiles = np.asarray(tile_codes, dtype=np.int64)
    n = len(x)
    if n < 5 or np.std(x) <= 1e-12 or np.std(y) <= 1e-12:
        return {"rho": np.nan, "p_plus1": np.nan, "p_two_sided": np.nan, "n_receivers": int(n), "rank_cov": 0}

    C = None
    if covariates is not None:
        cov = np.asarray(covariates, dtype=np.float64)
        if cov.ndim == 1:
            cov = cov[:, None]
        if cov.shape[1] > 0:
            C = _center_within_groups(cov, tiles)

    xy_mat = _center_within_groups(np.column_stack([x, y]), tiles)
    rx_y, rank_cov = _orthogonalize(xy_mat, C)
    xr, yr = rx_y[:, 0], rx_y[:, 1]
    if np.linalg.norm(xr) <= 1e-12 or np.linalg.norm(yr) <= 1e-12:
        return {"rho": np.nan, "p_plus1": np.nan, "p_two_sided": np.nan, "n_receivers": int(n), "rank_cov": rank_cov}

    rho_obs = _pearson_1d(xr, yr)
    if n_perms <= 0:
        return {"rho": rho_obs, "p_plus1": np.nan, "p_two_sided": np.nan, "n_receivers": int(n), "rank_cov": rank_cov}

    # Precompute group ordering for fast within-tile shuffling of raw response y
    rng = np.random.default_rng(seed)
    pos = np.argsort(tiles, kind="stable")
    # Fast exact permutation: shuffle response inside tile, re-center, re-orthogonalize against C
    ge_pos = 0
    ge_abs = 0
    has_c = C is not None and rank_cov > 0
    if has_c:
        Cn = C[:, np.linalg.norm(C, axis=0) > 1e-12]
        Cn = Cn / np.linalg.norm(Cn, axis=0)
        u, s, _ = np.linalg.svd(Cn, full_matrices=False)
        q = u[:, s > 1e-8]
    else:
        q = None
    xr_unit = xr / np.linalg.norm(xr)

    # Batch permutations moderately for speed
    for _ in range(n_perms):
        order = np.lexsort((rng.random(n), tiles))
        yp = np.empty(n, dtype=np.float64)
        yp[pos] = y[order]
        # Subtract tile mean (tile mean is invariant under within-tile shuffle of y!)
        yp_c = yp - (y - xy_mat[:, 1])
        if q is not None:
            yp_r = yp_c - q @ (q.T @ yp_c)
        else:
            yp_r = yp_c
        ny = np.linalg.norm(yp_r)
        r_p = float(np.dot(xr_unit, yp_r) / ny) if ny > 1e-12 else 0.0
        if r_p >= rho_obs - 1e-15:
            ge_pos += 1
        if abs(r_p) >= abs(rho_obs) - 1e-15:
            ge_abs += 1

    return {
        "rho": float(rho_obs),
        "p_plus1": float((ge_pos + 1) / (n_perms + 1)),
        "p_two_sided": float((ge_abs + 1) / (n_perms + 1)),
        "n_receivers": int(n),
        "rank_cov": int(rank_cov),
    }


def block_fisher_z_test(
    exposure: np.ndarray,
    response: np.ndarray,
    block_codes: np.ndarray,
    block_grid_xy: np.ndarray,
    covariates: np.ndarray | None = None,
    ref_response: np.ndarray | None = None,
    min_cells_per_block: int = 10,
    min_blocks: int = 4,
    alpha_star: float = 0.05,
) -> dict:
    """Block-wise partial correlation Fisher's z test with Moran's I n_eff & specificity check."""
    x = np.asarray(exposure, dtype=np.float64)
    y = np.asarray(response, dtype=np.float64)
    blocks = np.asarray(block_codes, dtype=np.int64)
    grid_xy = np.asarray(block_grid_xy, dtype=np.int64)
    y_ref = np.asarray(ref_response, dtype=np.float64) if ref_response is not None else None
    cov = None
    if covariates is not None:
        cov = np.asarray(covariates, dtype=np.float64)
        if cov.ndim == 1:
            cov = cov[:, None]

    z_list, z_ref_list, g_list = [], [], []
    for b_id in np.unique(blocks):
        m = blocks == b_id
        if int(m.sum()) < min_cells_per_block:
            continue
        xb = x[m] - np.mean(x[m])
        yb = y[m] - np.mean(y[m])
        if np.std(xb) <= 1e-12 or np.std(yb) <= 1e-12:
            continue
        cb = None
        if cov is not None and cov.shape[1] > 0:
            cb = cov[m] - np.mean(cov[m], axis=0, keepdims=True)
        mat = np.column_stack([xb, yb]) if y_ref is None else np.column_stack([xb, yb, y_ref[m] - np.mean(y_ref[m])])
        rmat, _ = _orthogonalize(mat, cb)
        if np.linalg.norm(rmat[:, 0]) <= 1e-12 or np.linalg.norm(rmat[:, 1]) <= 1e-12:
            continue
        rb = _pearson_1d(rmat[:, 0], rmat[:, 1])
        zb = float(np.arctanh(np.clip(rb, -0.999, 0.999)))
        z_list.append(zb)
        if y_ref is not None:
            r_ref = _pearson_1d(rmat[:, 0], rmat[:, 2])
            z_ref_list.append(float(np.arctanh(np.clip(r_ref, -0.999, 0.999))))
        g_list.append(grid_xy[b_id])

    n_blocks = len(z_list)
    if n_blocks < min_blocks:
        return {
            "mean_z": np.nan, "se_z": np.nan, "p_two_sided": np.nan, "p_pos": np.nan,
            "morans_i": np.nan, "n_blocks": n_blocks, "n_eff": float(n_blocks),
            "mde_z": np.nan, "spec_diff_mean": np.nan, "spec_ci_low": np.nan,
            "specific": None, "evaluable": False,
        }

    z_arr = np.asarray(z_list, dtype=np.float64)
    g_arr = np.asarray(g_list, dtype=np.int64)
    morans_i, _, n_eff = morans_i_effective_n(z_arr, g_arr)
    mean_z = float(np.mean(z_arr))
    sd_z = float(np.std(z_arr, ddof=1)) if n_blocks > 1 else 0.0
    se_z = float(sd_z / np.sqrt(max(n_eff, 1.0)))
    nu = max(1.0, n_eff - 1.0)
    if se_z > 1e-12:
        t_stat = mean_z / se_z
        p_two = float(2.0 * t_dist.sf(abs(t_stat), df=nu))
        p_pos = float(t_dist.sf(t_stat, df=nu))
    else:
        p_two = 0.0 if abs(mean_z) > 1e-12 else 1.0
        p_pos = 0.0 if mean_z > 1e-12 else 1.0

    mde_z = minimum_detectable_effect_z(se_z, n_eff, alpha_star=alpha_star, power=0.80)

    spec_diff_mean = np.nan
    spec_ci_low = np.nan
    specific = None
    if y_ref is not None and len(z_ref_list) == n_blocks:
        diff = np.abs(z_arr) - np.abs(np.asarray(z_ref_list, dtype=np.float64))
        spec_diff_mean = float(np.mean(diff))
        spec_se = float(np.std(diff, ddof=1) / np.sqrt(max(n_eff, 1.0)))
        t_crit = float(t_dist.ppf(0.975, df=nu))
        spec_ci_low = float(spec_diff_mean - t_crit * spec_se)
        specific = bool(spec_ci_low > 0.0)

    return {
        "mean_z": mean_z,
        "se_z": se_z,
        "p_two_sided": p_two,
        "p_pos": p_pos,
        "morans_i": morans_i,
        "n_blocks": n_blocks,
        "n_eff": n_eff,
        "mde_z": mde_z,
        "spec_diff_mean": spec_diff_mean,
        "spec_ci_low": spec_ci_low,
        "specific": specific,
        "evaluable": True,
    }


def split_half_replication(
    xy_recv: np.ndarray,
    exposure: np.ndarray,
    response: np.ndarray,
    tile_codes: np.ndarray,
    covariates: np.ndarray | None = None,
    n_perms: int = 500,
    seed: int = 42,
    p_thresh: float = 0.10,
) -> dict:
    """Test positive exposure-response replication in both left/right median-x halves."""
    if len(xy_recv) < 20:
        return {"left_rho": np.nan, "left_p": np.nan, "right_rho": np.nan, "right_p": np.nan, "replicates": False}
    med_x = float(np.median(xy_recv[:, 0]))
    left = xy_recv[:, 0] <= med_x
    right = ~left
    if int(left.sum()) < 10 or int(right.sum()) < 10:
        return {"left_rho": np.nan, "left_p": np.nan, "right_rho": np.nan, "right_p": np.nan, "replicates": False}

    cov_l = covariates[left] if (covariates is not None and len(covariates) == len(exposure)) else None
    cov_r = covariates[right] if (covariates is not None and len(covariates) == len(exposure)) else None
    rl = partial_corr_within_tiles(exposure[left], response[left], tile_codes[left], cov_l, n_perms=n_perms, seed=seed)
    rr = partial_corr_within_tiles(exposure[right], response[right], tile_codes[right], cov_r, n_perms=n_perms, seed=seed + 1)
    rep = bool(
        np.isfinite(rl["rho"]) and np.isfinite(rr["rho"])
        and rl["rho"] > 0.0 and rr["rho"] > 0.0
        and np.isfinite(rl["p_plus1"]) and np.isfinite(rr["p_plus1"])
        and rl["p_plus1"] < p_thresh and rr["p_plus1"] < p_thresh
    )
    return {
        "left_rho": rl["rho"],
        "left_p": rl["p_plus1"],
        "right_rho": rr["rho"],
        "right_p": rr["p_plus1"],
        "replicates": rep,
    }


def base_rate_false_share(pi: float, tau: float, phi: float) -> float:
    """Exact base-rate law PR+ = (1 - pi) * phi / (pi * tau + (1 - pi) * phi)."""
    denom = pi * tau + (1.0 - pi) * phi
    if denom <= 0.0:
        return np.nan
    return float(((1.0 - pi) * phi) / denom)


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact two-sided (1 - alpha) Clopper-Pearson binomial confidence interval."""
    if n <= 0:
        return np.nan, np.nan
    low = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    high = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return low, high


def compute_reporting_ceiling(
    e1_prior: bool,
    e2_status: EvidenceStatus,
    e3_status: EvidenceStatus,
    e4_status: EvidenceStatus,
) -> int:
    """Compute binding reporting ceiling lambda(c) (AAAI Bridge Eq. 4)."""
    supported_levels = [1] if e1_prior else [0]
    if e2_status == "supported":
        supported_levels.append(2)
    if e3_status == "supported":
        supported_levels.append(3)
    if e4_status == "supported":
        supported_levels.append(4)
    return int(max(supported_levels))


def evaluate_claim_evidence_ledger(
    sender: str,
    receiver: str,
    ligand: str,
    receptor: str,
    e1_prior: bool,
    e2_status: EvidenceStatus,
    e3_status: EvidenceStatus,
    xy: np.ndarray,
    labels: np.ndarray,
    sender_id: int,
    receiver_id: int,
    ligand_norm: np.ndarray,
    receptor_norm: np.ndarray,
    library_sizes: np.ndarray,
    target_matrix_norm: np.ndarray | None,
    target_matrix_raw: np.ndarray | None = None,
    ref_matrix_norm: np.ndarray | None = None,
    ligand_raw_counts: np.ndarray | None = None,
    receptor_raw_counts: np.ndarray | None = None,
    radius_um: float = 30.0,
    tile_size_um: float = 200.0,
    min_targets: int = 3,
    min_lr_pairs: int = 20,
    min_rho: float = 0.02,
    alpha: float = 0.05,
    n_perms: int = 500,
    seed: int = 42,
    min_blocks: int = 4,
) -> dict:
    """Run the full E1-E4 evidence ledger on one (sender, receiver, ligand, receptor) claim."""
    n_targets = 0 if target_matrix_norm is None else int(target_matrix_norm.shape[1])
    cov_info = compute_receiver_covariates(
        xy, labels, sender_id, receiver_id, ligand_norm, receptor_norm, library_sizes,
        radius_um=radius_um, ligand_raw_counts=ligand_raw_counts, receptor_raw_counts=receptor_raw_counts,
    )
    recv_idx = cov_info["recv_idx"]
    xy_recv = cov_info["xy_recv"]
    n_lr = cov_info["n_lr_pairs_within_r"]

    rec: dict = {
        "sender": sender,
        "receiver": receiver,
        "ligand": ligand,
        "receptor": receptor,
        "e1_prior": bool(e1_prior),
        "e2_status": e2_status,
        "e3_status": e3_status,
        "n_receivers": int(len(recv_idx)),
        "n_lr_pairs_within_r": int(n_lr),
        "n_distinct_l_senders": int(cov_info["n_distinct_l_senders"]),
        "corr_exposure_sender_count": cov_info["corr_exposure_sender_count"],
        "n_targets_present": n_targets,
        "radius_um": float(radius_um),
        "tile_size_um": float(tile_size_um),
    }

    if n_targets < min_targets:
        rec["e4_status"] = "untestable"
        rec["e4_reason"] = f"insufficient_target_readout ({n_targets} < {min_targets} curated targets)"
        rec["reporting_ceiling_lambda"] = compute_reporting_ceiling(e1_prior, e2_status, e3_status, "untestable")
        return rec

    if n_lr < min_lr_pairs or len(recv_idx) < 20:
        rec["e4_status"] = "underpowered"
        rec["e4_reason"] = f"insufficient_contacts (n_lr={n_lr} < {min_lr_pairs} or n_recv={len(recv_idx)} < 20)"
        rec["reporting_ceiling_lambda"] = compute_reporting_ceiling(e1_prior, e2_status, e3_status, "underpowered")
        return rec

    # Mean z-scored target readout (computed across receiver cells)
    t_mat = np.asarray(target_matrix_norm[recv_idx], dtype=np.float64)
    t_sd = np.std(t_mat, axis=0)
    t_z = np.where(t_sd > 1e-12, (t_mat - np.mean(t_mat, axis=0)) / np.where(t_sd > 1e-12, t_sd, 1.0), 0.0)
    resp_norm = np.mean(t_z, axis=1)

    resp_raw = None
    if target_matrix_raw is not None:
        tr = np.asarray(target_matrix_raw[recv_idx], dtype=np.float64)
        tr_sd = np.std(tr, axis=0)
        tr_z = np.where(tr_sd > 1e-12, (tr - np.mean(tr, axis=0)) / np.where(tr_sd > 1e-12, tr_sd, 1.0), 0.0)
        resp_raw = np.mean(tr_z, axis=1)

    ref_resp = None
    if ref_matrix_norm is not None and ref_matrix_norm.shape[1] >= 3:
        rf = np.asarray(ref_matrix_norm[recv_idx], dtype=np.float64)
        rf_sd = np.std(rf, axis=0)
        rf_z = np.where(rf_sd > 1e-12, (rf - np.mean(rf, axis=0)) / np.where(rf_sd > 1e-12, rf_sd, 1.0), 0.0)
        ref_resp = np.mean(rf_z, axis=1)

    tile_codes, tile_grid_xy = assign_grid_tiles(xy_recv, tile_size_um=tile_size_um)
    exp = cov_info["exposure"]
    cov_dens_lib = np.column_stack([cov_info["local_density"], cov_info["log_lib"]])
    cov_sc = np.column_stack([cov_info["local_density"], cov_info["log_lib"], cov_info["sender_count"]])
    cov_full = np.column_stack([
        cov_info["local_density"], cov_info["log_lib"], cov_info["sender_count"], cov_info["competing_exposure"]
    ])

    r_unadj = partial_corr_within_tiles(exp, resp_norm, tile_codes, None, n_perms=n_perms, seed=seed)
    r_dl = partial_corr_within_tiles(exp, resp_norm, tile_codes, cov_dens_lib, n_perms=n_perms, seed=seed)
    r_sc = partial_corr_within_tiles(exp, resp_norm, tile_codes, cov_sc, n_perms=n_perms, seed=seed)
    r_full = partial_corr_within_tiles(exp, resp_norm, tile_codes, cov_full, n_perms=n_perms, seed=seed)

    r_raw_sc = (
        partial_corr_within_tiles(exp, resp_raw, tile_codes, cov_sc, n_perms=n_perms, seed=seed)
        if resp_raw is not None
        else {"rho": np.nan, "p_plus1": np.nan}
    )

    bfz = block_fisher_z_test(
        exp, resp_norm, tile_codes, tile_grid_xy, covariates=cov_sc,
        ref_response=ref_resp, min_cells_per_block=10, min_blocks=min_blocks, alpha_star=alpha,
    )
    sh = split_half_replication(xy_recv, exp, resp_norm, tile_codes, covariates=cov_sc, n_perms=n_perms, seed=seed)

    for tag, res in (("unadj", r_unadj), ("dens_lib", r_dl), ("sender_count", r_sc), ("full_cond", r_full)):
        rec[f"e4_{tag}_rho"] = res["rho"]
        rec[f"e4_{tag}_p_plus1"] = res["p_plus1"]
    rec["e4_raw_sender_count_rho"] = r_raw_sc["rho"]
    rec["e4_raw_sender_count_p_plus1"] = r_raw_sc["p_plus1"]
    rec["e4_split_half_left_rho"] = sh["left_rho"]
    rec["e4_split_half_left_p"] = sh["left_p"]
    rec["e4_split_half_right_rho"] = sh["right_rho"]
    rec["e4_split_half_right_p"] = sh["right_p"]
    rec["e4_split_half_replicates"] = sh["replicates"]
    for k, v in bfz.items():
        rec[f"e4_block_{k}"] = v

    # E4 verdict requires passing sender-count adjustment, full competing-sender conditioning,
    # minimum rho, split-half replication, raw-count robustness (if available), and specificity (if available)
    reasons = []
    pass_sc = bool(np.isfinite(r_sc["rho"]) and r_sc["rho"] >= min_rho and np.isfinite(r_sc["p_plus1"]) and r_sc["p_plus1"] <= alpha)
    pass_full = bool(np.isfinite(r_full["rho"]) and r_full["rho"] >= min_rho and np.isfinite(r_full["p_plus1"]) and r_full["p_plus1"] <= alpha)
    pass_raw = True if resp_raw is None else bool(np.isfinite(r_raw_sc["rho"]) and r_raw_sc["rho"] > 0 and r_raw_sc["p_plus1"] <= alpha)
    pass_spec = True if bfz["specific"] is None else bool(bfz["specific"])

    if not pass_sc:
        reasons.append("fails_sender_count_adjusted")
    if not pass_full:
        reasons.append("fails_competing_sender_cond")
    if not pass_raw:
        reasons.append("fails_raw_count_check")
    if not sh["replicates"]:
        reasons.append("fails_split_half")
    if not pass_spec:
        reasons.append("fails_nontarget_specificity")

    e4_status: EvidenceStatus = "supported" if (pass_sc and pass_full and pass_raw and sh["replicates"] and pass_spec) else "not_supported"
    rec["e4_status"] = e4_status
    rec["e4_reason"] = "passed_all_e4_gates" if not reasons else ";".join(reasons)
    rec["reporting_ceiling_lambda"] = compute_reporting_ceiling(e1_prior, e2_status, e3_status, e4_status)
    return rec
