"""Six-class construct-validity Decoy Audit on real integer count tissue data.

Implements the planted controls from 'Passing the Null Is Not Enough' (AAAI 2027)
and 'Phantom Claims' (AAAI 2027):
  1. ligand_plant: target counts track sender ligand exposure E_i^(A).
  2. half_ligand_plant: binomial split L_drive + L_obs = L_counts; targets follow
     L_drive while the gate observes only L_obs.
  3. count_only_decoy: target counts track ONLY nearby sender count N_{A,i}.
  4. regional_field_decoy: target counts track smooth Gaussian KDE (150 um) of senders.
  5. carry_over_decoy: receiver gains Poisson(alpha * sum_{j in A, d<=r} c_{target,j}).
  6. shifted_sender_null: sender positions shifted uniformly by 150-400 um (wrapped).

Every planted unit operates on real tissue coordinates, cell types, and real
integer counts. No model calls are required.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import evidence_gate as eg


def normalize_library_size(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (lib_norm_log, raw_log) using AAAI formula x = log(1 + c * lbar / l)."""
    c = np.asarray(counts, dtype=np.float64)
    if c.ndim == 1:
        # Caller should pass full cell x gene matrix when computing library sizes
        raise ValueError("Pass 2D (n_cells, n_genes) integer count matrix.")
    lib = c.sum(axis=1)
    lbar = float(np.median(lib[lib > 0])) if np.any(lib > 0) else 1.0
    scale = np.where(lib > 0, lbar / np.maximum(lib, 1.0), 0.0)
    norm_log = np.log1p(c * scale[:, None])
    raw_log = np.log1p(c)
    return norm_log, raw_log


def _scale_driver_p90(driver: np.ndarray) -> np.ndarray:
    """Scale non-negative driver by its 90th percentile among positive entries, capped at 1."""
    d = np.asarray(driver, dtype=np.float64)
    pos = d > 0
    if not np.any(pos):
        return np.zeros_like(d)
    p90 = float(np.percentile(d[pos], 90))
    if p90 <= 1e-12:
        return np.zeros_like(d)
    return np.clip(d / p90, 0.0, 1.0)


def _apply_additive_poisson_plant(
    base_counts: np.ndarray,
    driver_scaled: np.ndarray,
    fold_change: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Raise expected receiver target counts to FC^s_i times baseline via Poisson addition."""
    base = np.asarray(base_counts, dtype=np.float64)
    s = np.asarray(driver_scaled, dtype=np.float64)[:, None]
    delta_mu = np.maximum(base, 0.5) * (np.power(fold_change, s) - 1.0)
    added = rng.poisson(np.maximum(delta_mu, 0.0))
    return (base + added).astype(np.float64)


def compute_gaussian_kde_field(
    xy_recv: np.ndarray,
    xy_send: np.ndarray,
    bandwidth_um: float = 150.0,
) -> np.ndarray:
    """Compute smooth Gaussian kernel density of sender positions at each receiver."""
    if len(xy_send) == 0 or len(xy_recv) == 0:
        return np.zeros(len(xy_recv), dtype=np.float64)
    # Use cKDTree with cutoff = 3 * bandwidth for fast exact-enough KDE
    tree_r = cKDTree(xy_recv)
    tree_s = cKDTree(xy_send)
    coo = tree_r.sparse_distance_matrix(tree_s, max_distance=3.0 * bandwidth_um, output_type="coo_matrix")
    w = np.exp(-0.5 * (coo.data / bandwidth_um) ** 2)
    return np.bincount(coo.row, weights=w, minlength=len(xy_recv)).astype(np.float64)


def plant_half_ligand_split(
    ligand_counts: np.ndarray,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact binomial molecule split: L_drive + L_obs == ligand_counts for every cell."""
    lc = np.asarray(ligand_counts, dtype=np.int64)
    l_drive = rng.binomial(lc, 0.5).astype(np.int64)
    l_obs = lc - l_drive
    return l_drive, l_obs


def shift_sender_positions(
    xy: np.ndarray,
    labels: np.ndarray,
    sender_id: int,
    rng: np.random.Generator,
    min_shift_um: float = 150.0,
    max_shift_um: float = 400.0,
) -> np.ndarray:
    """Shift all sender cells by a random vector, wrapped around tissue bounding box."""
    xy_new = np.asarray(xy, dtype=np.float64).copy()
    mask = labels == sender_id
    if not np.any(mask):
        return xy_new
    origin = xy.min(axis=0)
    span = np.maximum(xy.max(axis=0) - origin, 1.0)
    angle = float(rng.uniform(0.0, 2.0 * np.pi))
    mag = float(rng.uniform(min_shift_um, max_shift_um))
    shift = np.array([np.cos(angle) * mag, np.sin(angle) * mag])
    xy_new[mask] = origin + np.mod((xy_new[mask] - origin) + shift, span)
    return xy_new


def _score_planted_unit(
    xy_eval: np.ndarray,
    labels: np.ndarray,
    sender_id: int,
    receiver_id: int,
    lig_obs_norm: np.ndarray,
    rec_obs_norm: np.ndarray,
    lib_sizes: np.ndarray,
    planted_target_counts: np.ndarray,
    all_other_lib: np.ndarray,
    radius_um: float,
    tile_size_um: float,
    alpha: float,
    n_perms: int,
    seed: int,
    min_rho: float = 0.02,
) -> dict:
    """Evaluate a planted unit under all five nested AAAI gate variants."""
    cov = eg.compute_receiver_covariates(
        xy_eval, labels, sender_id, receiver_id, lig_obs_norm, rec_obs_norm, lib_sizes, radius_um=radius_um
    )
    recv_idx = cov["recv_idx"]
    if len(recv_idx) < 20:
        return {k: False for k in ("pass_unadj", "pass_dens_lib", "pass_sender_count", "pass_full_cond", "pass_full_raw_robust")}

    # Library-size normalization using updated total counts for receivers
    new_lib = np.maximum(all_other_lib[recv_idx] + planted_target_counts.sum(axis=1), 1.0)
    lbar = float(np.median(lib_sizes[lib_sizes > 0]))
    t_norm = np.log1p(planted_target_counts * (lbar / new_lib)[:, None])
    t_raw = np.log1p(planted_target_counts)

    def _mean_z(mat: np.ndarray) -> np.ndarray:
        sd = np.std(mat, axis=0)
        z = np.where(sd > 1e-12, (mat - np.mean(mat, axis=0)) / np.where(sd > 1e-12, sd, 1.0), 0.0)
        return np.mean(z, axis=1)

    y_norm = _mean_z(t_norm)
    y_raw = _mean_z(t_raw)
    tile_codes, _ = eg.assign_grid_tiles(cov["xy_recv"], tile_size_um=tile_size_um)
    exp = cov["exposure"]
    log_lib_upd = np.log1p(new_lib)

    c_dl = np.column_stack([cov["local_density"], log_lib_upd])
    c_sc = np.column_stack([cov["local_density"], log_lib_upd, cov["sender_count"]])
    c_full = np.column_stack([cov["local_density"], log_lib_upd, cov["sender_count"], cov["competing_exposure"]])

    r_u = eg.partial_corr_within_tiles(exp, y_norm, tile_codes, None, n_perms=n_perms, seed=seed)
    r_dl = eg.partial_corr_within_tiles(exp, y_norm, tile_codes, c_dl, n_perms=n_perms, seed=seed)
    r_sc = eg.partial_corr_within_tiles(exp, y_norm, tile_codes, c_sc, n_perms=n_perms, seed=seed)
    r_full = eg.partial_corr_within_tiles(exp, y_norm, tile_codes, c_full, n_perms=n_perms, seed=seed)
    r_raw = eg.partial_corr_within_tiles(exp, y_raw, tile_codes, c_full, n_perms=n_perms, seed=seed)

    def _ok(r: dict) -> bool:
        return bool(np.isfinite(r["rho"]) and r["rho"] >= min_rho and np.isfinite(r["p_plus1"]) and r["p_plus1"] <= alpha)

    p_u = _ok(r_u)
    p_dl = _ok(r_dl)
    p_sc = _ok(r_sc)
    p_full = _ok(r_full)
    p_raw = p_full and _ok(r_raw)
    return {
        "rho_unadj": r_u["rho"], "p_unadj": r_u["p_plus1"], "pass_unadj": p_u,
        "rho_dens_lib": r_dl["rho"], "p_dens_lib": r_dl["p_plus1"], "pass_dens_lib": p_dl,
        "rho_sender_count": r_sc["rho"], "p_sender_count": r_sc["p_plus1"], "pass_sender_count": p_sc,
        "rho_full_cond": r_full["rho"], "p_full_cond": r_full["p_plus1"], "pass_full_cond": p_full,
        "rho_raw_full": r_raw["rho"], "p_raw_full": r_raw["p_plus1"], "pass_full_raw_robust": p_raw,
    }


def run_decoy_audit_suite(
    counts: np.ndarray,
    gene_names: Sequence[str],
    xy: np.ndarray,
    labels: np.ndarray,
    sender_id: int,
    receiver_id: int,
    ligand_gene: str,
    receptor_gene: str,
    n_replicates: int = 30,
    n_target_genes: int = 5,
    fold_change: float = 2.0,
    carry_over_alpha: float = 0.10,
    radius_um: float = 30.0,
    tile_size_um: float = 200.0,
    alpha: float = 0.05,
    n_perms: int = 200,
    seed: int = 42,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run all 6 decoy-audit classes on real tissue integer counts."""
    rng = np.random.default_rng(seed)
    genes = list(gene_names)
    gi = {g: i for i, g in enumerate(genes)}
    lig_idx = gi[ligand_gene]
    rec_idx_g = gi[receptor_gene]

    lib = counts.sum(axis=1).astype(np.float64)
    lbar = float(np.median(lib[lib > 0]))
    scale = np.where(lib > 0, lbar / np.maximum(lib, 1.0), 0.0)
    lig_counts = counts[:, lig_idx].astype(np.int64)
    lig_norm = np.log1p(lig_counts * scale)
    rec_norm = np.log1p(counts[:, rec_idx_g] * scale)

    # Candidate target-baseline genes: non-LR genes with moderate detection in receivers
    recv_mask = labels == receiver_id
    other_idx = np.array([i for i in range(len(genes)) if i not in (lig_idx, rec_idx_g)], dtype=np.int64)
    det_recv = (counts[recv_mask][:, other_idx] > 0).mean(axis=0)
    pool = other_idx[det_recv >= 0.05]
    if len(pool) < n_target_genes:
        pool = other_idx

    base_cov = eg.compute_receiver_covariates(
        xy, labels, sender_id, receiver_id, lig_norm, rec_norm, lib, radius_um=radius_um
    )
    recv_idx = base_cov["recv_idx"]
    xy_recv = base_cov["xy_recv"]
    xy_send = xy[labels == sender_id]
    s_exp_full = _scale_driver_p90(base_cov["exposure"])
    s_cnt = _scale_driver_p90(base_cov["sender_count"])
    s_kde = _scale_driver_p90(compute_gaussian_kde_field(xy_recv, xy_send, bandwidth_um=150.0))

    # Precompute neighbor adjacency for carry-over decoy (counts copied from nearby senders)
    tree_r = cKDTree(xy_recv)
    tree_s = cKDTree(xy_send)
    send_idx = np.flatnonzero(labels == sender_id)
    coo_rs = tree_r.sparse_distance_matrix(tree_s, max_distance=radius_um, output_type="coo_matrix")

    classes = [
        "ligand_plant",
        "half_ligand_plant",
        "count_only_decoy",
        "regional_field_decoy",
        "carry_over_decoy",
        "shifted_sender_null",
    ]

    unit_rows = []
    for rep in range(n_replicates):
        tgt_cols = rng.choice(pool, size=n_target_genes, replace=False)
        base_tgt = counts[recv_idx][:, tgt_cols].astype(np.float64)
        other_lib = lib - counts[:, tgt_cols].sum(axis=1).astype(np.float64)

        for cls in classes:
            u_seed = int(seed * 10000 + rep * 100 + classes.index(cls))
            u_rng = np.random.default_rng(u_seed)
            xy_eval = xy
            l_obs_eval = lig_norm

            if cls == "ligand_plant":
                planted_tgt = _apply_additive_poisson_plant(base_tgt, s_exp_full, fold_change, u_rng)
            elif cls == "half_ligand_plant":
                l_drive, l_obs = plant_half_ligand_split(lig_counts, u_rng)
                l_drive_norm = np.log1p(l_drive * scale)
                l_obs_eval = np.log1p(l_obs * scale)
                cov_d = eg.compute_receiver_covariates(
                    xy, labels, sender_id, receiver_id, l_drive_norm, rec_norm, lib, radius_um=radius_um
                )
                s_half = _scale_driver_p90(cov_d["exposure"])
                planted_tgt = _apply_additive_poisson_plant(base_tgt, s_half, fold_change, u_rng)
            elif cls == "count_only_decoy":
                planted_tgt = _apply_additive_poisson_plant(base_tgt, s_cnt, fold_change, u_rng)
            elif cls == "regional_field_decoy":
                planted_tgt = _apply_additive_poisson_plant(base_tgt, s_kde, fold_change, u_rng)
            elif cls == "carry_over_decoy":
                # Receiver gains Poisson(alpha * summed sender target counts within r)
                send_tgt = counts[send_idx][:, tgt_cols].astype(np.float64)
                carry_mean = np.zeros_like(base_tgt)
                for j in range(n_target_genes):
                    carry_mean[:, j] = np.bincount(
                        coo_rs.row, weights=carry_over_alpha * send_tgt[coo_rs.col, j], minlength=len(recv_idx)
                    )
                planted_tgt = base_tgt + u_rng.poisson(np.maximum(carry_mean, 0.0))
            elif cls == "shifted_sender_null":
                xy_eval = shift_sender_positions(xy, labels, sender_id, u_rng, min_shift_um=150.0, max_shift_um=400.0)
                planted_tgt = base_tgt.copy()
            else:
                raise ValueError(f"Unknown decoy class: {cls}")

            res = _score_planted_unit(
                xy_eval=xy_eval,
                labels=labels,
                sender_id=sender_id,
                receiver_id=receiver_id,
                lig_obs_norm=l_obs_eval,
                rec_obs_norm=rec_norm,
                lib_sizes=lib,
                planted_target_counts=planted_tgt,
                all_other_lib=other_lib,
                radius_um=radius_um,
                tile_size_um=tile_size_um,
                alpha=alpha,
                n_perms=n_perms,
                seed=u_seed,
            )
            unit_rows.append({"replicate": rep, "claim_class": cls, "seed": u_seed, **res})

    units_df = pd.DataFrame(unit_rows)

    # Aggregate summary with exact 95% Clopper-Pearson intervals
    gates = ["pass_unadj", "pass_dens_lib", "pass_sender_count", "pass_full_cond", "pass_full_raw_robust"]
    summ_rows = []
    for cls in classes:
        d = units_df[units_df["claim_class"] == cls]
        n = int(len(d))
        for g in gates:
            k = int(d[g].sum())
            lo, hi = eg.clopper_pearson_ci(k, n, alpha=0.05)
            summ_rows.append({
                "claim_class": cls,
                "gate": g,
                "k_passed": k,
                "n_units": n,
                "pass_rate": float(k / n) if n else np.nan,
                "ci_low_95": lo,
                "ci_high_95": hi,
            })
    summ_df = pd.DataFrame(summ_rows)

    # Base-rate PR+ table using ligand_plant sensitivity (tau) vs count_only_decoy FPR (phi)
    pr_rows = []
    for g in gates:
        tau = float(summ_df[(summ_df.claim_class == "ligand_plant") & (summ_df.gate == g)]["pass_rate"].iloc[0])
        phi_cnt = float(summ_df[(summ_df.claim_class == "count_only_decoy") & (summ_df.gate == g)]["pass_rate"].iloc[0])
        phi_reg = float(summ_df[(summ_df.claim_class == "regional_field_decoy") & (summ_df.gate == g)]["pass_rate"].iloc[0])
        for pi in (0.035, 0.10, 0.25, 0.50):
            pr_rows.append({
                "gate": g,
                "prevalence_pi": pi,
                "tau_ligand_plant": tau,
                "phi_count_only": phi_cnt,
                "pr_plus_count_only": eg.base_rate_false_share(pi, tau, phi_cnt),
                "phi_regional_field": phi_reg,
                "pr_plus_regional_field": eg.base_rate_false_share(pi, tau, phi_reg),
            })
    pr_df = pd.DataFrame(pr_rows)
    return units_df, summ_df, pr_df
