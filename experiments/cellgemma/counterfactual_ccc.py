"""Model-based counterfactual perturbation propagation into matched dyadic CCC & AAAI Evidence Gate.

CRITICAL SCIENTIFIC LABELING:
  Every output produced by this module is a MODEL_BASED_COUNTERFACTUAL_HYPOTHESIS
  (predicted intracellular transcriptional shift propagated onto fixed Xenium
  tissue geometry), NOT experimentally established intercellular signaling.

Strict data-integrity invariants:
  1. Only genes in G_overlap = G_panel ∩ G_decoder are modified.
     Unmeasured genes outside G_overlap remain bit-identical to baseline (no silent zero-padding).
  2. Zero shift (Δ = 0) reproduces baseline M_exact, E, Q, and evidence ledger identically.
  3. Under multiplicative product compatibility, uniform positive scaling of a ligand
     within a sender type shifts M_exact and E proportionally while leaving spatial
     specificity ratio Q = E / M_exact mathematically invariant.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Literal, Sequence

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

MATCHED_DIR = Path(__file__).resolve().parents[1] / "matched_ccc_baseline"
if str(MATCHED_DIR) not in sys.path:
    sys.path.insert(0, str(MATCHED_DIR))

import dyadic_ccc as dc  # noqa: E402
import evidence_gate as eg  # noqa: E402

EVIDENCE_STATUS = "MODEL_BASED_COUNTERFACTUAL_HYPOTHESIS"
PropagateMode = Literal["additive_bounded", "multiplicative_clipped"]


def compute_paracrine_exposure_weights(
    xy: np.ndarray,
    labels_str: np.ndarray,
    target_cell_types: Sequence[str],
    source_signal: np.ndarray | None = None,
    source_cell_types: Sequence[str] | None = None,
    radius_um: float = 30.0,
    norm_percentile: float = 95.0,
) -> np.ndarray:
    """Compute normalized local exposure weights w_i in [0, 1] for paracrine-gated counterfactuals.

    Uses the AAAI Phantom Claims kernel exp(-2 * d_ij / r) excluding self-loops:
      e_i = sum_{j in source, 0 < d_ij <= r} s_j * exp(-2 * d_ij / r)
      w_i = I(c_i in target_cell_types) * clip(e_i / p_norm, 0, 1)

    If source_signal is None, uses indicator s_j = 1.0 for cells in source_cell_types.
    If source_cell_types is None, all non-self cells are eligible sources.
    """
    xy = np.asarray(xy, dtype=np.float64)
    labels_arr = np.asarray(labels_str, dtype=str)
    n = xy.shape[0]
    target_mask = np.isin(labels_arr, list(target_cell_types))
    if not np.any(target_mask):
        return np.zeros(n, dtype=np.float64)

    if source_cell_types is None:
        src_mask = np.ones(n, dtype=bool)
    else:
        src_mask = np.isin(labels_arr, list(source_cell_types))

    if source_signal is None:
        s_vec = np.where(src_mask, 1.0, 0.0)
    else:
        s_vec = np.where(src_mask, np.maximum(0.0, np.asarray(source_signal, dtype=np.float64)), 0.0)

    target_idx = np.flatnonzero(target_mask)
    tree_target = cKDTree(xy[target_idx])
    tree_all = cKDTree(xy)
    coo = tree_target.sparse_distance_matrix(tree_all, max_distance=radius_um, output_type="coo_matrix")

    a = coo.row.astype(np.int64)
    b = coo.col.astype(np.int64)
    d = coo.data.astype(np.float64)
    nonself = (b != target_idx[a]) & (d > 0.0) & (s_vec[b] > 0.0)
    a, b, d = a[nonself], b[nonself], d[nonself]

    exp_target = np.zeros(len(target_idx), dtype=np.float64)
    if len(a) > 0:
        contrib = s_vec[b] * np.exp(-2.0 * d / radius_um)
        np.add.at(exp_target, a, contrib)

    pos = exp_target[exp_target > 0]
    scale = float(np.percentile(pos, norm_percentile)) if len(pos) > 0 else 0.0
    w = np.zeros(n, dtype=np.float64)
    if scale > 0.0:
        w[target_idx] = np.clip(exp_target / scale, 0.0, 1.0)
    return w


def apply_counterfactual_shift(
    X_base: np.ndarray,
    panel_genes: Sequence[str],
    shift_dict: dict[str, float],
    cell_weights: np.ndarray,
    alpha: float = 1.0,
    mode: PropagateMode = "additive_bounded",
    clip_log_fc: float = 3.0,
) -> tuple[np.ndarray, list[str]]:
    """Propagate predicted Δ^CG shifts onto baseline log1p expression strictly on G_overlap.

    Returns (X_cf, modified_genes). Genes not in shift_dict remain bit-identical to X_base.
    """
    X_cf = np.array(X_base, dtype=np.float64, copy=True)
    w = np.asarray(cell_weights, dtype=np.float64).reshape(-1)
    if w.shape[0] != X_cf.shape[0]:
        raise ValueError(f"cell_weights length {w.shape[0]} != n_cells {X_cf.shape[0]}")

    shift_upper = {str(k).upper(): float(v) for k, v in shift_dict.items() if np.isfinite(v)}
    modified_genes: list[str] = []
    for j, g in enumerate(panel_genes):
        gu = str(g).upper()
        if gu not in shift_upper:
            continue
        delta = shift_upper[gu]
        if delta == 0.0:
            modified_genes.append(gu)
            continue
        eff = alpha * w * delta
        if mode == "additive_bounded":
            X_cf[:, j] = np.maximum(0.0, X_cf[:, j] + eff)
        elif mode == "multiplicative_clipped":
            eff_clipped = np.clip(eff, -clip_log_fc, clip_log_fc)
            counts_base = np.expm1(np.maximum(0.0, X_cf[:, j]))
            counts_cf = np.maximum(0.0, counts_base * np.exp(eff_clipped))
            X_cf[:, j] = np.log1p(counts_cf)
        else:
            raise ValueError(f"Unknown propagation mode: {mode}")
        modified_genes.append(gu)

    return X_cf, modified_genes


def evaluate_counterfactual_ccc(
    X_base: np.ndarray,
    X_cf: np.ndarray,
    genes: Sequence[str],
    lr_pairs: Sequence[tuple[str, str]],
    xy: np.ndarray,
    labels: np.ndarray,
    types: Sequence[str],
    rows: np.ndarray,
    cols: np.ndarray,
    dists: np.ndarray,
    tile_size_um: float = 100.0,
    compatibility: str = "product",
    kernel: str = "uniform",
    scale_um: float = 15.0,
    n_perms: int = 200,
    seed: int = 42,
    run_nulls: bool = True,
) -> pd.DataFrame:
    """Compare baseline vs counterfactual matched dyadic CCC scores on identical graph geometry."""
    genes_u = [str(g).upper() for g in genes]
    gi = {g: i for i, g in enumerate(genes_u)}
    sub_genes = sorted({g.upper() for l, r in lr_pairs for g in (l, r) if g.upper() in gi})
    sub_idx = [gi[g] for g in sub_genes]
    pairs_valid = [(l.upper(), r.upper()) for l, r in lr_pairs if l.upper() in gi and r.upper() in gi]

    setup_base = dc.prepare_dyadic_setup(
        X_base[:, sub_idx], sub_genes, pairs_valid, rows, cols, dists,
        compatibility=compatibility, kernel=kernel, scale_um=scale_um,
    )
    setup_cf = dc.prepare_dyadic_setup(
        X_cf[:, sub_idx], sub_genes, pairs_valid, rows, cols, dists,
        compatibility=compatibility, kernel=kernel, scale_um=scale_um,
    )

    n_types = len(types)
    obs_base = dc.compute_dyadic_scores(labels, n_types, setup_base, zero_fill_edge=False)
    obs_cf = dc.compute_dyadic_scores(labels, n_types, setup_cf, zero_fill_edge=False)

    null_base_df = None
    null_cf_df = None
    if run_nulls:
        interactions = [(s, r, l, rc) for (l, rc) in pairs_valid for s in types for r in types]
        null_base_df, _, _ = dc.run_null_test(
            labels=labels, n_types=n_types, types=types, setup=setup_base,
            interactions=interactions, null_mode="within_type_tile_expr",
            n_perms=n_perms, seed=seed, xy=xy, tile_size_um=tile_size_um,
        )
        null_cf_df, _, _ = dc.run_null_test(
            labels=labels, n_types=n_types, types=types, setup=setup_cf,
            interactions=interactions, null_mode="within_type_tile_expr",
            n_perms=n_perms, seed=seed, xy=xy, tile_size_um=tile_size_um,
        )
        nb_idx = null_base_df.set_index(["sender", "receiver", "ligand", "receptor"])
        nc_idx = null_cf_df.set_index(["sender", "receiver", "ligand", "receptor"])

    rows_out: list[dict] = []
    for p_i, (lig, rec) in enumerate(pairs_valid):
        for s_i, sender in enumerate(types):
            for r_i, receiver in enumerate(types):
                m_b = float(obs_base["matched_exact"][p_i, s_i, r_i])
                e_b = float(obs_base["edge"][p_i, s_i, r_i])
                q_b = float(e_b / m_b) if (np.isfinite(m_b) and m_b > 0) else np.nan

                m_c = float(obs_cf["matched_exact"][p_i, s_i, r_i])
                e_c = float(obs_cf["edge"][p_i, s_i, r_i])
                q_c = float(e_c / m_c) if (np.isfinite(m_c) and m_c > 0) else np.nan

                rec_row = {
                    "evidence_status": EVIDENCE_STATUS,
                    "sender": sender,
                    "receiver": receiver,
                    "ligand": lig,
                    "receptor": rec,
                    "M_exact_base": m_b,
                    "E_base": e_b,
                    "Q_base": q_b,
                    "M_exact_cf": m_c,
                    "E_cf": e_c,
                    "Q_cf": q_c,
                    "delta_M_exact": m_c - m_b if (np.isfinite(m_b) and np.isfinite(m_c)) else np.nan,
                    "delta_E": e_c - e_b if (np.isfinite(e_b) and np.isfinite(e_c)) else np.nan,
                    "delta_Q": q_c - q_b if (np.isfinite(q_b) and np.isfinite(q_c)) else np.nan,
                    "ratio_M_exact": m_c / m_b if (np.isfinite(m_b) and m_b > 0 and np.isfinite(m_c)) else np.nan,
                    "ratio_E": e_c / e_b if (np.isfinite(e_b) and e_b > 0 and np.isfinite(e_c)) else np.nan,
                    "ratio_Q": q_c / q_b if (np.isfinite(q_b) and q_b > 0 and np.isfinite(q_c)) else np.nan,
                }
                if run_nulls and null_base_df is not None and null_cf_df is not None:
                    key = (sender, receiver, lig, rec)
                    rb = nb_idx.loc[key]
                    rc = nc_idx.loc[key]
                    zb = float(rb["ratio_z"])
                    zc = float(rc["ratio_z"])
                    rec_row.update({
                        "z_wtt_Q_base": zb,
                        "p_wtt_Q_base": float(rb["ratio_p_plus1"]),
                        "q_bh_wtt_Q_base": float(rb["ratio_q_bh"]),
                        "z_wtt_Q_cf": zc,
                        "p_wtt_Q_cf": float(rc["ratio_p_plus1"]),
                        "q_bh_wtt_Q_cf": float(rc["ratio_q_bh"]),
                        "delta_z_wtt_Q": float(zc - zb) if (np.isfinite(zb) and np.isfinite(zc)) else np.nan,
                    })
                rows_out.append(rec_row)

    return pd.DataFrame(rows_out)


def evaluate_counterfactual_evidence_gate(
    sender: str,
    receiver: str,
    ligand: str,
    receptor: str,
    X_norm: np.ndarray,
    gene_names: Sequence[str],
    xy: np.ndarray,
    labels: np.ndarray,
    sender_id: int,
    receiver_id: int,
    library_sizes: np.ndarray,
    target_genes: Sequence[str],
    e2_status: str = "pass",
    e3_status: str = "fail",
    radius_um: float = 30.0,
    tile_size_um: float = 200.0,
    n_perms: int = 300,
    seed: int = 42,
) -> dict:
    """Run AAAI E1-E4 Claim Evidence Ledger on a counterfactual expression matrix."""
    gi = {str(g).upper(): i for i, g in enumerate(gene_names)}
    lig_u = ligand.upper()
    rec_u = receptor.upper()
    t_idx = [gi[g.upper()] for g in target_genes if g.upper() in gi]
    t_mat = X_norm[:, t_idx] if len(t_idx) > 0 else None

    ledger = eg.evaluate_claim_evidence_ledger(
        sender=sender,
        receiver=receiver,
        ligand=lig_u,
        receptor=rec_u,
        e1_prior=True,
        e2_status=e2_status,  # type: ignore[arg-type]
        e3_status=e3_status,  # type: ignore[arg-type]
        xy=xy,
        labels=labels,
        sender_id=sender_id,
        receiver_id=receiver_id,
        ligand_norm=X_norm[:, gi[lig_u]],
        receptor_norm=X_norm[:, gi[rec_u]],
        library_sizes=library_sizes,
        target_matrix_norm=t_mat,
        radius_um=radius_um,
        tile_size_um=tile_size_um,
        n_perms=n_perms,
        seed=seed,
    )
    ledger["evidence_status"] = EVIDENCE_STATUS
    return ledger
