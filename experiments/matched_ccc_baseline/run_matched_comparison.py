"""Controlled comparison and sensitivity suite for the matched dyadic CCC framework.

Runs exclusively on read-only inputs and writes only to:
  - experiments/matched_ccc_baseline/outputs/
  - results/provenance/reproduction_check.json
  - results/benchmark_summary.csv
  - results/figures/matched_ccc_*

Never overwrites any historical result file.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(REPO_ROOT / "src"))

import dyadic_ccc as dc  # noqa: E402
from spatial_null import generate_label_permutations  # noqa: E402

H5AD_PATH = REPO_ROOT / "data" / "processed" / "xenium_breast_baseline.h5ad"
OUT_DIR = Path(__file__).resolve().parent / "outputs"
PROV_DIR = REPO_ROOT / "results" / "provenance"
FIG_DIR = REPO_ROOT / "results" / "figures"

SEED = 42
LR_PAIRS: list[tuple[str, str]] = [
    ("CXCL12", "CXCR4"),
    ("CD274", "PDCD1"),
    ("CD86", "CTLA4"),
    ("PTN", "SDC4"),
]
# Canonical axes from prior thesis multi-axis evaluation + high-Q epithelial->fibroblast axes
FOCAL_AXES: list[tuple[str, str, str, str]] = [
    ("fibroblast", "immune", "CXCL12", "CXCR4"),
    ("fibroblast", "epithelial", "PTN", "SDC4"),
    ("immune", "immune", "CD86", "CTLA4"),
    ("epithelial", "immune", "CD274", "PDCD1"),
    ("epithelial", "fibroblast", "CXCL12", "CXCR4"),
    ("epithelial", "immune", "CXCL12", "CXCR4"),
    ("epithelial", "fibroblast", "PTN", "SDC4"),
    ("fibroblast", "fibroblast", "CXCL12", "CXCR4"),
]
MARKERS = {
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19"],
    "immune": ["PTPRC", "CD74", "HLA-DRA", "LYZ"],
    "endothelial": ["PECAM1", "VWF", "EMCN", "KDR"],
    "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
}


def save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=200, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def run_reproduction_check(adata: ad.AnnData, xy: np.ndarray, X_lr: np.ndarray, genes: list[str]) -> dict:
    """Non-destructively reproduce historical 6-NN paper22 and 15-um 4-axis outputs."""
    t0 = time.perf_counter()
    labels_str = np.asarray(adata.obs["cell_type"].astype(str).to_numpy())
    lab, types = dc.encode_labels(labels_str)
    rows_6nn, cols_6nn, d_6nn = dc.extract_stored_graph(adata, xy=xy)

    # 1) Reproduce paper22 6-NN using exact historical permutation generator
    paper_prev = pd.read_csv(REPO_ROOT / "results" / "pdac" / "phase1" / "breast_matched_baseline_paper22.csv")
    edge_prev = pd.read_csv(REPO_ROOT / "results" / "spatial_edge_null.csv")
    paper_pairs = [("CXCL12", "CXCR4"), ("CD274", "PDCD1")]
    paper_inter = [(r.sender, r.receiver, r.ligand, r.receptor) for r in paper_prev.itertuples()]

    ti = {t: i for i, t in enumerate(types)}
    gi = {g: i for i, g in enumerate(genes)}
    sub_genes = sorted({g for p in paper_pairs for g in p})
    X_sub = X_lr[:, [gi[g] for g in sub_genes]]
    setup_6nn = dc.prepare_dyadic_setup(X_sub, sub_genes, paper_pairs, rows_6nn, cols_6nn, d_6nn)

    perms_str = generate_label_permutations(labels_str, n_perms=500, seed=SEED)
    perms = [np.array([ti[x] for x in p], dtype=np.int64) for p in perms_str]

    obs = dc.compute_dyadic_scores(lab, len(types), setup_6nn, zero_fill_edge=False)
    n_perms = len(perms)
    P = len(paper_pairs)
    T = len(types)
    null_c = np.empty((n_perms, P, T, T))
    null_m = np.empty((n_perms, P, T, T))
    null_e = np.empty((n_perms, P, T, T))
    null_q = np.empty((n_perms, P, T, T))
    for k, pl in enumerate(perms):
        res = dc.compute_dyadic_scores(pl, T, setup_6nn, zero_fill_edge=True)
        null_c[k] = res["comp"]
        null_m[k] = res["matched_legacy"]
        null_e[k] = res["edge"]
        null_q[k] = np.where(res["matched_legacy"] > 0, res["edge"] / res["matched_legacy"], np.nan)

    pi = {p: i for i, p in enumerate(paper_pairs)}
    idx = [(pi[(l, r)], ti[s], ti[rc]) for s, rc, l, r in paper_inter]
    rec = []
    for row_i, (p, a, b) in enumerate(idx):
        s, rc, l, r = paper_inter[row_i]
        sc = dc.empirical_stats(np.array([obs["comp"][p, a, b]]), null_c[:, p, a, b][:, None])
        sm = dc.empirical_stats(np.array([obs["matched_legacy"][p, a, b]]), null_m[:, p, a, b][:, None])
        se = dc.empirical_stats(np.array([obs["edge"][p, a, b]]), null_e[:, p, a, b][:, None])
        q_obs = obs["edge"][p, a, b] / obs["matched_legacy"][p, a, b] if obs["matched_legacy"][p, a, b] > 0 else np.nan
        sq = dc.empirical_stats(np.array([q_obs]), null_q[:, p, a, b][:, None])
        rec.append({
            "sender": s, "receiver": rc, "ligand": l, "receptor": r,
            "comp_obs_new": obs["comp"][p, a, b], "comp_z_new": float(sc["z"][0]), "comp_p_plus1_new": float(sc["p_plus1"][0]),
            "matched_obs_new": obs["matched_legacy"][p, a, b], "matched_z_new": float(sm["z"][0]),
            "edge_obs_new": obs["edge"][p, a, b], "edge_z_new": float(se["z"][0]), "edge_p_legacy_new": float(se["p_legacy"][0]),
            "ratio_obs_new": float(q_obs), "ratio_z_new": float(sq["z"][0]),
        })
    chk = pd.DataFrame(rec).merge(
        paper_prev[["sender", "receiver", "ligand", "receptor", "comp_obs", "comp_z", "comp_p_plus1",
                    "matched_obs", "matched_z", "edge_obs", "edge_z", "edge_p_legacy", "ratio_obs", "ratio_z"]],
        on=["sender", "receiver", "ligand", "receptor"],
    ).merge(
        edge_prev[["sender", "receiver", "ligand", "receptor", "edge_observed_score", "edge_z_score"]],
        on=["sender", "receiver", "ligand", "receptor"],
    )

    repro_6nn = {
        "n_rows_matched": int(len(chk)),
        "max_abs_diff_comp_obs": float(np.max(np.abs(chk["comp_obs_new"] - chk["comp_obs"]))),
        "max_abs_diff_comp_z": float(np.max(np.abs(chk["comp_z_new"] - chk["comp_z"]))),
        "max_abs_diff_comp_p_plus1": float(np.max(np.abs(chk["comp_p_plus1_new"] - chk["comp_p_plus1"]))),
        "max_abs_diff_matched_legacy_obs": float(np.max(np.abs(chk["matched_obs_new"] - chk["matched_obs"]))),
        "max_abs_diff_matched_legacy_z": float(np.max(np.abs(chk["matched_z_new"] - chk["matched_z"]))),
        "max_abs_diff_edge_obs": float(np.max(np.abs(chk["edge_obs_new"] - chk["edge_obs"]))),
        "max_abs_diff_edge_z": float(np.max(np.abs(chk["edge_z_new"] - chk["edge_z"]))),
        "max_abs_diff_edge_p_legacy": float(np.max(np.abs(chk["edge_p_legacy_new"] - chk["edge_p_legacy"]))),
        "max_abs_diff_ratio_obs": float(np.max(np.abs(chk["ratio_obs_new"] - chk["ratio_obs"]))),
        "max_abs_diff_ratio_z": float(np.max(np.abs(chk["ratio_z_new"] - chk["ratio_z"]))),
        "max_abs_diff_vs_spatial_edge_null_obs": float(np.max(np.abs(chk["edge_obs_new"] - chk["edge_observed_score"]))),
        "max_abs_diff_vs_spatial_edge_null_z": float(np.max(np.abs(chk["edge_z_new"] - chk["edge_z_score"]))),
    }

    # 2) Reproduce 15 um 4-axis multi_axis_summary.csv (RandomState(42), 200 perms)
    prior_15 = pd.read_csv(REPO_ROOT / "results" / "multi_axis_expansion" / "multi_axis_summary.csv").query("radius_um == 15.0")
    unique_types, types_int = np.unique(labels_str, return_inverse=True)
    type_to_id = {t: int(np.where(unique_types == t)[0][0]) for t in unique_types}
    nn = NearestNeighbors(metric="euclidean", n_jobs=4).fit(xy)
    adj = nn.radius_neighbors(xy, radius=15.0, return_distance=False)
    rl, cl = [], []
    for i, neighs in enumerate(adj):
        m = neighs != i
        rl.extend([i] * int(m.sum()))
        cl.extend(neighs[m])
    r15 = np.asarray(rl, dtype=np.int64)
    c15 = np.asarray(cl, dtype=np.int64)
    rng_rs = np.random.RandomState(SEED)
    perm_list = [rng_rs.permutation(types_int) for _ in range(200)]

    axes_15 = [
        ("CXCL12 -> CXCR4", "CXCL12", "CXCR4", "fibroblast", "immune"),
        ("PTN -> SDC4", "PTN", "SDC4", "fibroblast", "epithelial"),
        ("CD86 -> CTLA4", "CD86", "CTLA4", "immune", "immune"),
        ("CD274 -> PDCD1", "CD274", "PDCD1", "epithelial", "immune"),
    ]
    rows_15 = []
    for ax_name, lig, rec_g, s, rcv in axes_15:
        prod = X_lr[r15, gi[lig]] * X_lr[c15, gi[rec_g]]
        sid, rid = type_to_id[s], type_to_id[rcv]
        mask = (types_int[r15] == sid) & (types_int[c15] == rid)
        obs_s = float(prod[mask].mean()) if mask.any() else 0.0
        null_s = np.zeros(200)
        for k, pl in enumerate(perm_list):
            pm = (pl[r15] == sid) & (pl[c15] == rid)
            if pm.any():
                null_s[k] = prod[pm].mean()
        sd = float(np.std(null_s, ddof=1))
        z = (obs_s - null_s.mean()) / sd if sd > 1e-9 else 0.0
        p_leg = float(np.mean(null_s >= obs_s))
        p_p1 = float((np.sum(null_s >= obs_s) + 1) / 201.0)
        pr = prior_15[prior_15["axis_name"] == ax_name].iloc[0]
        rows_15.append({
            "axis": ax_name,
            "n_edges": int(mask.sum()),
            "obs_score": obs_s,
            "z_recomputed": z,
            "z_reported": float(pr["z_score"]),
            "p_legacy_recomputed": p_leg,
            "p_legacy_reported": float(pr["p_value"]),
            "p_plus1": p_p1,
            "exact_match_rounded": bool(round(z, 2) == float(pr["z_score"]) and p_leg == float(pr["p_value"])),
        })

    out = {
        "dataset": str(H5AD_PATH.relative_to(REPO_ROOT)),
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_edges_6nn": int(len(rows_6nn)),
        "n_edges_15um": int(len(r15)),
        "reproduction_6nn_vs_phase1_and_edge_null": repro_6nn,
        "reproduction_6nn_pass_1e_8": bool(max(repro_6nn[k] for k in repro_6nn if k.startswith("max_abs_diff")) < 1e-8),
        "reproduction_15um_4axes": rows_15,
        "reproduction_15um_all_exact_match": bool(all(r["exact_match_rounded"] for r in rows_15)),
        "runtime_sec": round(time.perf_counter() - t0, 3),
    }
    PROV_DIR.mkdir(parents=True, exist_ok=True)
    with open(PROV_DIR / "reproduction_check.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out


def run_all_nulls_for_graph(
    tag: str,
    X_lr: np.ndarray,
    genes: list[str],
    xy: np.ndarray,
    labels: np.ndarray,
    types: list[str],
    rows: np.ndarray,
    cols: np.ndarray,
    dists: np.ndarray,
    interactions: list[tuple[str, str, str, str]],
    n_perms: int = 500,
) -> pd.DataFrame:
    """Run all 4 separated nulls + exp(15 um) distance-weighted within_type_expr on one graph."""
    setup_u = dc.prepare_dyadic_setup(X_lr, genes, LR_PAIRS, rows, cols, dists, kernel="uniform")
    setup_exp15 = dc.prepare_dyadic_setup(X_lr, genes, LR_PAIRS, rows, cols, dists, kernel="exp", scale_um=15.0)

    id_cols = ["sender", "receiver", "ligand", "receptor", "n_qualifying_edges", "edge_status",
               "self_loop_bias_abs", "self_loop_bias_pct",
               "comp_obs", "matched_legacy_obs", "matched_exact_obs", "edge_obs", "ratio_obs", "delta_obs"]

    df_g, _, _ = dc.run_null_test(labels, len(types), types, setup_u, interactions,
                                  null_mode="global_label", n_perms=n_perms, seed=SEED)
    df_w, _, _ = dc.run_null_test(labels, len(types), types, setup_u, interactions,
                                  null_mode="within_type_expr", n_perms=n_perms, seed=SEED)
    df_b, _, _ = dc.run_null_test(labels, len(types), types, setup_u, interactions,
                                  null_mode="block_label", n_perms=n_perms, seed=SEED, xy=xy, tile_size_um=100.0)
    df_wt, _, _ = dc.run_null_test(labels, len(types), types, setup_u, interactions,
                                   null_mode="within_type_tile_expr", n_perms=n_perms, seed=SEED, xy=xy, tile_size_um=100.0)
    df_exp, _, _ = dc.run_null_test(labels, len(types), types, setup_exp15, interactions,
                                    null_mode="within_type_expr", n_perms=n_perms, seed=SEED)

    out = df_g[id_cols].copy()
    out.insert(0, "graph", tag)
    out["n_perms"] = n_perms

    # Attach key stats from each null
    for prefix, src, keys in [
        ("glob", df_g, ["comp", "matched_legacy", "matched_exact", "edge", "ratio"]),
        ("wt", df_w, ["edge", "ratio", "delta"]),
        ("blk100", df_b, ["matched_exact", "edge", "ratio"]),
        ("wtt100", df_wt, ["edge", "ratio", "delta"]),
    ]:
        for k in keys:
            for stat in ("null_mean", "null_sd", "z", "p_plus1", "q_bh", "sig"):
                out[f"{prefix}_{k}_{stat}"] = src[f"{k}_{stat}"]

    # Distance-weighted exp(15 um) summary
    out["exp15_edge_obs"] = df_exp["edge_obs"]
    out["exp15_ratio_obs"] = df_exp["ratio_obs"]
    out["exp15_wt_ratio_z"] = df_exp["ratio_z"]
    out["exp15_wt_ratio_p_plus1"] = df_exp["ratio_p_plus1"]
    out["exp15_wt_ratio_q_bh"] = df_exp["ratio_q_bh"]
    out["exp15_wt_ratio_sig"] = df_exp["ratio_sig"]

    # Clean disentangled verdict per interaction (unweighted primary)
    def classify_row(r) -> str:
        if r["edge_status"] != "evaluated" or r["n_qualifying_edges"] < 10:
            return "insufficient_edges"
        if not np.isfinite(r["ratio_obs"]):
            return "untestable_zero_expression"
        m_sig = bool(r["glob_matched_exact_sig"])
        wt_sig = bool(r["wt_ratio_sig"]) and (r["ratio_obs"] > 1.0)
        wtt_sig = bool(r["wtt100_ratio_sig"]) and (r["ratio_obs"] > 1.0)
        if wtt_sig:
            return "local_spatial_coupling_beyond_zonation"
        if wt_sig and not wtt_sig:
            return "regional_expression_zonation"
        if m_sig and not wt_sig:
            return "expression_compatibility_only"
        return "no_enrichment"

    out["disentangled_class"] = out.apply(classify_row, axis=1)
    return out


def compute_leiden_consensus_labels(adata: ad.AnnData) -> np.ndarray:
    """Reconstruct Leiden-consensus labels identically to src/pdac/phase1_matched_baseline.py."""
    scores = {}
    for lbl, markers in MARKERS.items():
        present = [g for g in markers if g in adata.var_names]
        scores[lbl] = np.asarray(adata[:, present].X.mean(axis=1)).ravel()
    sf = pd.DataFrame(scores, index=adata.obs_names)
    consensus = sf.groupby(adata.obs["leiden"], observed=False).mean().idxmax(axis=1)
    return np.asarray(adata.obs["leiden"].map(consensus).astype(str).to_numpy())


def main() -> None:
    t_total = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    PROV_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(H5AD_PATH)
    xy = np.asarray(adata.obsm["spatial"], dtype=np.float64)
    genes = sorted({g for p in LR_PAIRS for g in p})
    X_lr = dc.extract_expression_matrix(adata, genes, use_raw=True)
    labels_str = np.asarray(adata.obs["cell_type"].astype(str).to_numpy())
    labels, types = dc.encode_labels(labels_str)
    all_64 = [(s, r, l, rc) for (l, rc) in LR_PAIRS for s in types for r in types]

    print(f"Loaded {H5AD_PATH.name}: {adata.n_obs} cells, types={dict(zip(*np.unique(labels_str, return_counts=True)))}")

    # 1. Reproduction check
    print("\n[1/7] Running non-destructive reproduction check...")
    repro = run_reproduction_check(adata, xy, X_lr, genes)
    print(f"  6-NN pass (<1e-8): {repro['reproduction_6nn_pass_1e_8']} | "
          f"max diff comp_z={repro['reproduction_6nn_vs_phase1_and_edge_null']['max_abs_diff_comp_z']:.2e}, "
          f"edge_z={repro['reproduction_6nn_vs_phase1_and_edge_null']['max_abs_diff_edge_z']:.2e}")
    print(f"  15-um 4-axis exact match: {repro['reproduction_15um_all_exact_match']}")
    if not repro["reproduction_6nn_pass_1e_8"]:
        raise RuntimeError(f"6-NN reproduction failed tolerance: {repro['reproduction_6nn_vs_phase1_and_edge_null']}")

    # 2. Main controlled comparison: 6-NN and 15 um graphs x all 4 nulls (64 interactions)
    print("\n[2/7] Running main controlled comparison (6-NN & 15 um x 4 nulls, 64 interactions, 500 perms)...")
    t0 = time.perf_counter()
    r6, c6, d6 = dc.extract_stored_graph(adata, xy=xy)
    main_6nn = run_all_nulls_for_graph("6nn", X_lr, genes, xy, labels, types, r6, c6, d6, all_64, n_perms=500)
    main_6nn.to_csv(OUT_DIR / "main_6nn_all_nulls.csv", index=False)

    r15, c15, d15 = dc.build_radius_graph(xy, radius_um=15.0)
    main_15um = run_all_nulls_for_graph("15um", X_lr, genes, xy, labels, types, r15, c15, d15, all_64, n_perms=500)
    main_15um.to_csv(OUT_DIR / "main_15um_all_nulls.csv", index=False)
    print(f"  Done in {time.perf_counter() - t0:.1f}s")

    # 3. Neighborhood sweeps: radii and k-NN
    print("\n[3/7] Running radius sweep (15..200 um) and k-NN sweep (4..30)...")
    t0 = time.perf_counter()
    rad_records = []
    for rad in [15.0, 25.0, 30.0, 50.0, 100.0, 200.0]:
        tr = time.perf_counter()
        rr, cc, dd = dc.build_radius_graph(xy, radius_um=rad)
        n_p = 500 if rad <= 50.0 else 200
        setup_r = dc.prepare_dyadic_setup(X_lr, genes, LR_PAIRS, rr, cc, dd, kernel="uniform")
        df_g, _, _ = dc.run_null_test(labels, len(types), types, setup_r, FOCAL_AXES,
                                      null_mode="global_label", n_perms=n_p, seed=SEED)
        df_w, _, _ = dc.run_null_test(labels, len(types), types, setup_r, FOCAL_AXES,
                                      null_mode="within_type_expr", n_perms=n_p, seed=SEED)
        df_wt, _, _ = dc.run_null_test(labels, len(types), types, setup_r, FOCAL_AXES,
                                       null_mode="within_type_tile_expr", n_perms=n_p, seed=SEED, xy=xy, tile_size_um=100.0)
        for i in range(len(FOCAL_AXES)):
            rg, rw, rwt = df_g.iloc[i], df_w.iloc[i], df_wt.iloc[i]
            rad_records.append({
                "radius_um": rad, "total_directed_edges": int(len(rr)), "n_perms": n_p,
                "sender": rg["sender"], "receiver": rg["receiver"],
                "ligand": rg["ligand"], "receptor": rg["receptor"],
                "n_qualifying_edges": int(rg["n_qualifying_edges"]),
                "matched_exact_obs": float(rg["matched_exact_obs"]),
                "edge_obs": float(rg["edge_obs"]),
                "ratio_obs": float(rg["ratio_obs"]),
                "glob_edge_z": float(rg["edge_z"]), "glob_edge_p_plus1": float(rg["edge_p_plus1"]),
                "glob_edge_null_sd": float(rg["edge_null_sd"]),
                "glob_ratio_z": float(rg["ratio_z"]), "glob_ratio_p_plus1": float(rg["ratio_p_plus1"]),
                "wt_ratio_z": float(rw["ratio_z"]), "wt_ratio_p_plus1": float(rw["ratio_p_plus1"]),
                "wtt100_ratio_z": float(rwt["ratio_z"]), "wtt100_ratio_p_plus1": float(rwt["ratio_p_plus1"]),
            })
        print(f"    r={rad:.0f} um ({len(rr):,} edges, {n_p} perms) in {time.perf_counter() - tr:.1f}s")
    rad_df = pd.DataFrame(rad_records)
    rad_df.to_csv(OUT_DIR / "neighborhood_radius_sweep.csv", index=False)

    knn_records = []
    for k in [4, 6, 10, 15, 30]:
        rk, ck, dk = dc.build_knn_graph(xy, k=k)
        setup_k = dc.prepare_dyadic_setup(X_lr, genes, LR_PAIRS, rk, ck, dk, kernel="uniform")
        df_g, _, _ = dc.run_null_test(labels, len(types), types, setup_k, FOCAL_AXES,
                                      null_mode="global_label", n_perms=500, seed=SEED)
        df_w, _, _ = dc.run_null_test(labels, len(types), types, setup_k, FOCAL_AXES,
                                      null_mode="within_type_expr", n_perms=500, seed=SEED)
        df_wt, _, _ = dc.run_null_test(labels, len(types), types, setup_k, FOCAL_AXES,
                                       null_mode="within_type_tile_expr", n_perms=500, seed=SEED, xy=xy, tile_size_um=100.0)
        for i in range(len(FOCAL_AXES)):
            rg, rw, rwt = df_g.iloc[i], df_w.iloc[i], df_wt.iloc[i]
            knn_records.append({
                "k_nn": k, "total_directed_edges": int(len(rk)), "n_perms": 500,
                "median_edge_dist_um": float(np.median(dk)),
                "sender": rg["sender"], "receiver": rg["receiver"],
                "ligand": rg["ligand"], "receptor": rg["receptor"],
                "n_qualifying_edges": int(rg["n_qualifying_edges"]),
                "matched_exact_obs": float(rg["matched_exact_obs"]),
                "edge_obs": float(rg["edge_obs"]),
                "ratio_obs": float(rg["ratio_obs"]),
                "glob_edge_z": float(rg["edge_z"]), "glob_edge_p_plus1": float(rg["edge_p_plus1"]),
                "wt_ratio_z": float(rw["ratio_z"]), "wt_ratio_p_plus1": float(rw["ratio_p_plus1"]),
                "wtt100_ratio_z": float(rwt["ratio_z"]), "wtt100_ratio_p_plus1": float(rwt["ratio_p_plus1"]),
            })
    knn_df = pd.DataFrame(knn_records)
    knn_df.to_csv(OUT_DIR / "neighborhood_knn_sweep.csv", index=False)
    print(f"  Sweeps done in {time.perf_counter() - t0:.1f}s")

    # 4. Distance kernel sensitivity (on 50 um radius graph)
    print("\n[4/7] Running distance kernel sensitivity on 50 um radius graph...")
    t0 = time.perf_counter()
    r50, c50, d50 = dc.build_radius_graph(xy, radius_um=50.0)
    kern_records = []
    for kname, kernel, scale in [
        ("uniform", "uniform", 0.0),
        ("exp_15um", "exp", 15.0),
        ("exp_30um", "exp", 30.0),
        ("exp_50um", "exp", 50.0),
        ("inv_15um", "inv", 15.0),
        ("inv_30um", "inv", 30.0),
    ]:
        sc_arg = 15.0 if kernel == "uniform" else scale
        setup_kn = dc.prepare_dyadic_setup(X_lr, genes, LR_PAIRS, r50, c50, d50, kernel=kernel, scale_um=sc_arg)
        df_w, _, _ = dc.run_null_test(labels, len(types), types, setup_kn, FOCAL_AXES,
                                      null_mode="within_type_expr", n_perms=500, seed=SEED)
        df_wt, _, _ = dc.run_null_test(labels, len(types), types, setup_kn, FOCAL_AXES,
                                       null_mode="within_type_tile_expr", n_perms=500, seed=SEED, xy=xy, tile_size_um=100.0)
        for i in range(len(FOCAL_AXES)):
            rw, rwt = df_w.iloc[i], df_wt.iloc[i]
            kern_records.append({
                "kernel_label": kname, "kernel": kernel, "scale_um": scale,
                "sender": rw["sender"], "receiver": rw["receiver"],
                "ligand": rw["ligand"], "receptor": rw["receptor"],
                "n_qualifying_edges": int(rw["n_qualifying_edges"]),
                "edge_wsum": float(rw["edge_wsum"]),
                "matched_exact_obs": float(rw["matched_exact_obs"]),
                "edge_obs": float(rw["edge_obs"]),
                "ratio_obs": float(rw["ratio_obs"]),
                "wt_ratio_z": float(rw["ratio_z"]), "wt_ratio_p_plus1": float(rw["ratio_p_plus1"]),
                "wtt100_ratio_z": float(rwt["ratio_z"]), "wtt100_ratio_p_plus1": float(rwt["ratio_p_plus1"]),
            })
    kern_df = pd.DataFrame(kern_records)
    kern_df.to_csv(OUT_DIR / "distance_kernel_sensitivity.csv", index=False)
    print(f"  Done in {time.perf_counter() - t0:.1f}s")

    # 5. Compatibility function & zero-expression sensitivity (6-NN)
    print("\n[5/7] Running compatibility function & zero-expression sensitivity...")
    t0 = time.perf_counter()
    gi = {g: i for i, g in enumerate(genes)}
    compat_records = []
    for mode in dc.COMPATIBILITY_MODES:
        setup_cm = dc.prepare_dyadic_setup(X_lr, genes, LR_PAIRS, r6, c6, d6, compatibility=mode, kernel="uniform")
        df_g, _, _ = dc.run_null_test(labels, len(types), types, setup_cm, FOCAL_AXES,
                                      null_mode="global_label", n_perms=500, seed=SEED)
        df_w, _, _ = dc.run_null_test(labels, len(types), types, setup_cm, FOCAL_AXES,
                                      null_mode="within_type_expr", n_perms=500, seed=SEED)
        df_wt, _, _ = dc.run_null_test(labels, len(types), types, setup_cm, FOCAL_AXES,
                                       null_mode="within_type_tile_expr", n_perms=500, seed=SEED, xy=xy, tile_size_um=100.0)
        ti = {t: i for i, t in enumerate(types)}
        for i, (s, rc, lig, rec_g) in enumerate(FOCAL_AXES):
            rg, rw, rwt = df_g.iloc[i], df_w.iloc[i], df_wt.iloc[i]
            em = (labels[r6] == ti[s]) & (labels[c6] == ti[rc])
            L_e = X_lr[r6[em], gi[lig]]
            R_e = X_lr[c6[em], gi[rec_g]]
            pos_m = (L_e > 0) & (R_e > 0)
            cond_pos_mean = float(np.mean(L_e[pos_m] * R_e[pos_m])) if pos_m.any() else np.nan
            s_det = float((X_lr[labels == ti[s], gi[lig]] > 0).mean())
            r_det = float((X_lr[labels == ti[rc], gi[rec_g]] > 0).mean())
            compat_records.append({
                "compatibility": mode,
                "sender": s, "receiver": rc, "ligand": lig, "receptor": rec_g,
                "n_qualifying_edges": int(rg["n_qualifying_edges"]),
                "sender_lig_det_rate": s_det, "receiver_rec_det_rate": r_det,
                "edge_codetection_frac": float(pos_m.mean()) if em.any() else np.nan,
                "cond_pos_product_mean": cond_pos_mean,
                "matched_exact_obs": float(rg["matched_exact_obs"]),
                "matched_legacy_obs": float(rg["matched_legacy_obs"]),
                "self_loop_bias_pct": float(rg["self_loop_bias_pct"]),
                "edge_obs": float(rg["edge_obs"]),
                "ratio_obs": float(rg["ratio_obs"]),
                "glob_matched_z": float(rg["matched_exact_z"]),
                "glob_edge_z": float(rg["edge_z"]),
                "wt_ratio_z": float(rw["ratio_z"]), "wt_ratio_p_plus1": float(rw["ratio_p_plus1"]),
                "wtt100_ratio_z": float(rwt["ratio_z"]), "wtt100_ratio_p_plus1": float(rwt["ratio_p_plus1"]),
            })
    compat_df = pd.DataFrame(compat_records)
    compat_df.to_csv(OUT_DIR / "compatibility_and_zero_sensitivity.csv", index=False)
    print(f"  Done in {time.perf_counter() - t0:.1f}s")

    # 6. Boundary sensitivity, annotation sensitivity, opportunity & spillover check
    print("\n[6/7] Running boundary, annotation, physical opportunity, and spillover checks...")
    t0 = time.perf_counter()
    # Boundary sensitivity
    bnd_records = []
    for margin in [0.0, 20.0, 50.0]:
        imask = dc.interior_cell_mask(xy, margin_um=margin)
        idx_map = np.flatnonzero(imask)
        sub_xy = xy[imask]
        sub_X = X_lr[imask]
        sub_lab = labels[imask]
        for gname in ("6nn", "15um"):
            if gname == "6nn":
                rg_b, cg_b, dg_b = dc.build_knn_graph(sub_xy, k=6)
            else:
                rg_b, cg_b, dg_b = dc.build_radius_graph(sub_xy, radius_um=15.0)
            setup_b = dc.prepare_dyadic_setup(sub_X, genes, LR_PAIRS, rg_b, cg_b, dg_b)
            df_w, _, _ = dc.run_null_test(sub_lab, len(types), types, setup_b, FOCAL_AXES,
                                          null_mode="within_type_expr", n_perms=500, seed=SEED)
            df_g, _, _ = dc.run_null_test(sub_lab, len(types), types, setup_b, FOCAL_AXES,
                                          null_mode="global_label", n_perms=500, seed=SEED)
            for i in range(len(FOCAL_AXES)):
                rw, rg = df_w.iloc[i], df_g.iloc[i]
                bnd_records.append({
                    "margin_um": margin, "n_cells_retained": int(imask.sum()),
                    "frac_cells_retained": float(imask.mean()), "graph": gname,
                    "sender": rw["sender"], "receiver": rw["receiver"],
                    "ligand": rw["ligand"], "receptor": rw["receptor"],
                    "n_qualifying_edges": int(rw["n_qualifying_edges"]),
                    "matched_exact_obs": float(rw["matched_exact_obs"]),
                    "edge_obs": float(rw["edge_obs"]),
                    "ratio_obs": float(rw["ratio_obs"]),
                    "glob_edge_z": float(rg["edge_z"]),
                    "wt_ratio_z": float(rw["ratio_z"]), "wt_ratio_p_plus1": float(rw["ratio_p_plus1"]),
                })
    bnd_df = pd.DataFrame(bnd_records)
    bnd_df.to_csv(OUT_DIR / "boundary_sensitivity.csv", index=False)

    # Annotation sensitivity: Leiden-consensus labels
    lab_leid_str = compute_leiden_consensus_labels(adata)
    lab_leid, types_leid = dc.encode_labels(lab_leid_str)
    inter_leid = [(s, r, l, rc) for (l, rc) in LR_PAIRS for s in types_leid for r in types_leid]
    ann_leid = run_all_nulls_for_graph("6nn_leiden", X_lr, genes, xy, lab_leid, types_leid, r6, c6, d6, inter_leid, n_perms=500)
    ann_marker = main_6nn.copy()
    ann_marker["annotation"] = "per_cell_marker"
    ann_leid["annotation"] = "leiden_consensus"
    ann_df = pd.concat([ann_marker, ann_leid], ignore_index=True)
    ann_df.to_csv(OUT_DIR / "annotation_sensitivity.csv", index=False)

    # Physical opportunity + distance-stratified spillover check
    opp_6nn = dc.compute_physical_opportunity(r6, c6, d6, labels, types)
    opp_6nn.insert(0, "graph", "6nn")
    opp_15 = dc.compute_physical_opportunity(r15, c15, d15, labels, types)
    opp_15.insert(0, "graph", "15um")
    opp_df = pd.concat([opp_6nn, opp_15], ignore_index=True)
    opp_df.to_csv(OUT_DIR / "physical_opportunity_summary.csv", index=False)

    spill_df = dc.compute_spillover_stratified_scores(
        xy, X_lr, genes, labels, types, FOCAL_AXES,
        bins_um=[(0.0, 12.0), (12.0, 30.0), (30.0, 60.0)],
        compatibility="product",
    )
    spill_df.to_csv(OUT_DIR / "distance_and_spillover_stratified.csv", index=False)

    # Build unified results/benchmark_summary.csv
    bench_rows = []
    for tag, df_m in [("6nn_marker", main_6nn), ("15um_marker", main_15um), ("6nn_leiden", ann_leid)]:
        ev = df_m[df_m["edge_status"] == "evaluated"]
        bench_rows.append({
            "setting": tag,
            "n_interactions": int(len(df_m)),
            "n_evaluated": int(len(ev)),
            "n_glob_comp_sig": int(ev["glob_comp_sig"].sum()),
            "n_glob_matched_exact_sig": int(ev["glob_matched_exact_sig"].sum()),
            "n_glob_edge_sig": int(ev["glob_edge_sig"].sum()),
            "n_glob_ratio_sig": int(ev["glob_ratio_sig"].sum()),
            "n_wt_ratio_sig": int(ev["wt_ratio_sig"].sum()),
            "n_wt_ratio_sig_bh": int((ev["wt_ratio_q_bh"] < 0.05).sum()),
            "n_wtt100_ratio_sig": int(ev["wtt100_ratio_sig"].sum()),
            "n_wtt100_ratio_sig_bh": int((ev["wtt100_ratio_q_bh"] < 0.05).sum()),
            "n_exp15_wt_ratio_sig_bh": int((ev["exp15_wt_ratio_q_bh"] < 0.05).sum()),
            "n_blk100_ratio_sig": int(ev["blk100_ratio_sig"].sum()),
            "n_disentangled_local_beyond_zonation": int((ev["disentangled_class"] == "local_spatial_coupling_beyond_zonation").sum()),
            "n_disentangled_zonation": int((ev["disentangled_class"] == "regional_expression_zonation").sum()),
            "n_disentangled_expression_only": int((ev["disentangled_class"] == "expression_compatibility_only").sum()),
            "max_abs_self_loop_bias_pct": float(np.nanmax(np.abs(ev["self_loop_bias_pct"]))),
        })
    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(REPO_ROOT / "results" / "benchmark_summary.csv", index=False)
    print(f"  Done in {time.perf_counter() - t0:.1f}s")

    # 7. Publication-grade figures
    print("\n[7/7] Generating figures...")
    make_figures(main_6nn, rad_df, knn_df, opp_6nn, spill_df)
    print(f"\nAll Phase 1 matched dyadic outputs complete in {time.perf_counter() - t_total:.1f}s.")


def make_figures(
    main_6nn: pd.DataFrame,
    rad_df: pd.DataFrame,
    knn_df: pd.DataFrame,
    opp_6nn: pd.DataFrame,
    spill_df: pd.DataFrame,
) -> None:
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # Figure 1: Null decomposition across 4 nulls on key non-sparse axes (6-NN)
    sub = main_6nn[main_6nn["n_qualifying_edges"] >= 15].copy()
    sub = sub[sub["ligand"].isin(["CXCL12", "PTN", "CD86"])]
    sub = sub.sort_values("glob_matched_exact_z", ascending=True).tail(18).reset_index(drop=True)
    y = np.arange(len(sub))
    labels_y = [f"{r.ligand}→{r.receptor}  {r.sender}→{r.receiver} (n={r.n_qualifying_edges})" for r in sub.itertuples()]

    fig, axes = plt.subplots(1, 2, figsize=(14, 7.5), sharey=True, gridspec_kw={"width_ratios": [1.3, 1.0]})
    ax = axes[0]
    ax.scatter(sub["glob_comp_z"], y, c="#7f7f7f", marker="o", s=34, label="Global: C (sum)")
    ax.scatter(sub["glob_matched_exact_z"], y, c="#1f77b4", marker="D", s=34, label="Global: M_exact (no graph)")
    ax.scatter(sub["glob_edge_z"], y, c="#d62728", marker="s", s=34, label="Global: E (6-NN)")
    ax.axvline(0, color="k", lw=0.6)
    ax.axvline(1.645, color="#888", ls="--", lw=0.8)
    ax.set_xscale("symlog", linthresh=2)
    ax.set_yticks(y)
    ax.set_yticklabels(labels_y, fontsize=7.5)
    ax.set_xlabel("z-score (global label permutation, symlog)")
    ax.set_title("A. Expression + Layout Confounded (Global Null)")
    ax.legend(fontsize=7.5, loc="lower right")

    ax2 = axes[1]
    ax2.scatter(sub["glob_ratio_z"], y, c="#d62728", marker="s", s=32, alpha=0.75, label="Q: global_label")
    ax2.scatter(sub["wt_ratio_z"], y, c="#2ca02c", marker="^", s=36, label="Q: within_type_expr")
    ax2.scatter(sub["wtt100_ratio_z"], y, c="#9467bd", marker="o", s=34, label="Q: within_type_tile_100µm")
    ax2.axvline(0, color="k", lw=0.6)
    ax2.axvline(1.645, color="#888", ls="--", lw=0.8)
    ax2.set_xscale("symlog", linthresh=2)
    ax2.set_xlabel("z-score of Q = E / M_exact (symlog)")
    ax2.set_title("B. Disentangled Spatial Coupling (Q = E / M_exact)")
    ax2.legend(fontsize=7.5, loc="lower right")
    fig.suptitle("Matched Dyadic CCC Decomposition — Breast Xenium (7,163 cells, 6-NN, 500 perms)", y=0.995)
    fig.tight_layout()
    save_fig(fig, "matched_ccc_null_decomposition")

    # Figure 2: Radius & k-NN sensitivity — showing z_E inflation vs Q stability
    key_axes = [
        ("fibroblast", "immune", "CXCL12", "CXCR4", "#1f77b4", "CXCL12→CXCR4 (fib→imm)"),
        ("epithelial", "fibroblast", "CXCL12", "CXCR4", "#d62728", "CXCL12→CXCR4 (epi→fib)"),
        ("fibroblast", "epithelial", "PTN", "SDC4", "#2ca02c", "PTN→SDC4 (fib→epi)"),
        ("immune", "immune", "CD86", "CTLA4", "#ff7f0e", "CD86→CTLA4 (imm→imm)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    for s, r, l, rc, col, lab in key_axes:
        d = rad_df[(rad_df.sender == s) & (rad_df.receiver == r) & (rad_df.ligand == l) & (rad_df.receptor == rc)]
        axes[0].plot(d["radius_um"], d["glob_edge_z"], "-o", color=col, label=lab)
        axes[1].plot(d["radius_um"], d["ratio_obs"], "-o", color=col, label=lab)
        axes[2].plot(d["radius_um"], d["wtt100_ratio_z"], "-o", color=col, label=lab)
    axes[0].set_title("A. Global-Null z(E) Inflates with Radius")
    axes[0].set_ylabel("z(E) under global_label")
    axes[1].set_title("B. Matched Ratio Q = E / M_exact")
    axes[1].set_ylabel("Q = E / M_exact")
    axes[1].axhline(1.0, color="k", ls="--", lw=0.8)
    axes[2].set_title("C. Tile-Constrained z(Q) (within_type_tile 100µm)")
    axes[2].set_ylabel("z(Q) under within_type_tile_expr")
    axes[2].axhline(0.0, color="k", ls="--", lw=0.8)
    axes[2].axhline(1.645, color="#888", ls=":", lw=0.8)
    for ax in axes:
        ax.set_xlabel("Neighborhood radius (µm)")
    axes[0].legend(fontsize=7.2, loc="best")
    fig.suptitle("Scale Sensitivity: Edge-Count Inflation vs Matched Spatial Coupling (Breast Xenium)", y=1.02)
    fig.tight_layout()
    save_fig(fig, "matched_ccc_radius_knn_sensitivity")

    # Figure 3: Physical opportunity vs expression compatibility + touching vs separated spillover check
    m = main_6nn.merge(
        opp_6nn[["sender", "receiver", "contact_enrichment_ratio", "edge_dist_median_um"]],
        on=["sender", "receiver"], how="left",
    )
    m_plot = m[(m["ligand"].isin(["CXCL12", "PTN", "CD86"])) & (m["n_qualifying_edges"] >= 15)]
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))
    ax = axes[0]
    sc = ax.scatter(
        m_plot["contact_enrichment_ratio"],
        m_plot["glob_matched_exact_z"],
        c=np.clip(m_plot["ratio_obs"], 0.4, 2.8),
        cmap="coolwarm", s=65, edgecolors="k", linewidths=0.4,
    )
    ax.axvline(1.0, color="#666", ls="--", lw=0.8)
    ax.axhline(0.0, color="#666", ls="--", lw=0.8)
    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label("Proximity Ratio Q = E / M_exact")
    for _, row in m_plot.iterrows():
        if (row["contact_enrichment_ratio"] > 1.5 and row["glob_matched_exact_z"] > 10) or row["ratio_obs"] > 1.8:
            ax.annotate(f"{row['ligand']}\n{row['sender'][:3]}→{row['receiver'][:3]}",
                        (row["contact_enrichment_ratio"], row["glob_matched_exact_z"]),
                        fontsize=6.5, xytext=(4, 2), textcoords="offset points")
    ax.set_xlabel("Physical Contact Enrichment (Obs / Global-Null Edges)")
    ax.set_ylabel("Expression Compatibility z(M_exact) [global null]")
    ax.set_title("A. Physical Opportunity vs Expression Compatibility (6-NN)")

    ax2 = axes[1]
    sp_axes = [
        ("fibroblast", "immune", "CXCL12", "CXCR4", "CXCL12 fib→imm"),
        ("epithelial", "fibroblast", "CXCL12", "CXCR4", "CXCL12 epi→fib"),
        ("epithelial", "immune", "CXCL12", "CXCR4", "CXCL12 epi→imm"),
        ("epithelial", "fibroblast", "PTN", "SDC4", "PTN epi→fib"),
        ("fibroblast", "epithelial", "PTN", "SDC4", "PTN fib→epi"),
        ("immune", "immune", "CD86", "CTLA4", "CD86 imm→imm"),
    ]
    bins = ["(0, 12]", "(12, 30]", "(30, 60]"]
    x_pos = np.arange(len(bins))
    for s, r, l, rc, lab in sp_axes:
        d = spill_df[(spill_df.sender == s) & (spill_df.receiver == r) & (spill_df.ligand == l) & (spill_df.receptor == rc)]
        d = d.set_index("dist_bin_um").reindex(bins)
        ax2.plot(x_pos, d["ratio_Q"].to_numpy(), "-o", label=lab)
    ax2.axhline(1.0, color="k", ls="--", lw=0.8)
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(["Touching\n(0–12 µm]", "Near\n(12–30 µm]", "Distal\n(30–60 µm]"])
    ax2.set_ylabel("Proximity Ratio Q = E / M_exact")
    ax2.set_title("B. Distance-Ring Check (Spillover vs Zonation)")
    ax2.legend(fontsize=7.2, loc="best")
    fig.suptitle("Separating Physical Opportunity, Expression Compatibility, and Distance Decay", y=1.01)
    fig.tight_layout()
    save_fig(fig, "matched_ccc_opportunity_vs_expression")


if __name__ == "__main__":
    main()
