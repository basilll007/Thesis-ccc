"""Cycle 2: Real-tissue AAAI evidence ledger, library-density audit, and 6-class decoy audit.

Reads read-only inputs:
  - data/processed/xenium_breast_baseline.h5ad (7,163 x 280)
  - data/raw/10x_xenium_breast/cell_feature_matrix.h5 (aligned raw integer counts)
  - experiments/matched_ccc_baseline/outputs/main_6nn_all_nulls.csv (E2/E3 records)

Writes strictly to:
  - experiments/matched_ccc_baseline/outputs/aaai_*
  - results/figures/aaai_*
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
import scanpy as sc
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))

import decoy_audit as da  # noqa: E402
import evidence_gate as eg  # noqa: E402

H5AD_PATH = REPO_ROOT / "data" / "processed" / "xenium_breast_baseline.h5ad"
RAW_H5_PATH = REPO_ROOT / "data" / "raw" / "10x_xenium_breast" / "cell_feature_matrix.h5"
MAIN_6NN_CSV = Path(__file__).resolve().parent / "outputs" / "main_6nn_all_nulls.csv"
OUT_DIR = Path(__file__).resolve().parent / "outputs"
FIG_DIR = REPO_ROOT / "results" / "figures"

SEED = 42
RADIUS_UM = 30.0
TILE_SIZE_UM = 200.0  # 2-FOV section is 1224 x 742 um -> ~6x4=24 tiles (vs 250 um on full sections)

# Existing thesis curated downstream candidate genes for CXCR4 (from src/cxcr4_downstream_response_validation.py)
CXCR4_TARGETS = [
    "DUSP2", "DUSP5", "MAP3K8", "PIM1", "CDC42EP1", "CTTN",
    "S100A4", "MMP2", "SNAI1", "CCND1", "MKI67",
]
FOCAL_AXES = [
    ("fibroblast", "immune", "CXCL12", "CXCR4"),
    ("epithelial", "fibroblast", "CXCL12", "CXCR4"),
    ("epithelial", "immune", "CXCL12", "CXCR4"),
    ("fibroblast", "fibroblast", "CXCL12", "CXCR4"),
    ("fibroblast", "epithelial", "PTN", "SDC4"),
    ("epithelial", "fibroblast", "PTN", "SDC4"),
    ("immune", "immune", "CD86", "CTLA4"),
    ("epithelial", "immune", "CD274", "PDCD1"),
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


def load_aligned_counts(adata: ad.AnnData) -> np.ndarray:
    raw = sc.read_10x_h5(RAW_H5_PATH)
    raw.var_names_make_unique()
    sub = raw[adata.obs_names, adata.var_names]
    X = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    if not np.all(X == np.floor(X)):
        raise ValueError("Aligned raw matrix contains non-integer values.")
    if not np.allclose(X.sum(axis=1), adata.obs["n_counts"].to_numpy()):
        raise ValueError("Aligned raw counts do not match adata.obs['n_counts'].")
    return X.astype(np.int64)


def run_library_density_audit(xy: np.ndarray, labels_str: np.ndarray, lib: np.ndarray) -> tuple[pd.DataFrame, np.ndarray]:
    """Compute Spearman rho(library_size, local_density_30um) overall and per cell type."""
    tree = cKDTree(xy)
    counts_nbr = np.array([len(idx) - 1 for idx in tree.query_ball_point(xy, r=RADIUS_UM)], dtype=np.float64)
    rows = []
    rho_all, p_all = spearmanr(counts_nbr, lib)
    rows.append({
        "group": "ALL",
        "n_cells": int(len(lib)),
        "median_neighbors_30um": float(np.median(counts_nbr)),
        "median_library_size": float(np.median(lib)),
        "spearman_rho_lib_vs_density": float(rho_all),
        "p_value": float(p_all),
    })
    for ct in sorted(set(labels_str.tolist())):
        m = labels_str == ct
        rho, pval = spearmanr(counts_nbr[m], lib[m])
        rows.append({
            "group": ct,
            "n_cells": int(m.sum()),
            "median_neighbors_30um": float(np.median(counts_nbr[m])),
            "median_library_size": float(np.median(lib[m])),
            "spearman_rho_lib_vs_density": float(rho),
            "p_value": float(pval),
        })
    return pd.DataFrame(rows), counts_nbr


def select_nontarget_ref_genes(
    norm_log: np.ndarray,
    counts: np.ndarray,
    gene_names: list[str],
    labels: np.ndarray,
    sender_id: int,
    receiver_id: int,
    exclude: set[str],
    n_ref: int = 20,
) -> list[int]:
    """Pick top receiver-enriched non-target, non-LR genes as specificity reference set."""
    s_mask = labels == sender_id
    r_mask = labels == receiver_id
    cands = []
    for idx, g in enumerate(gene_names):
        if g in exclude:
            continue
        if (counts[r_mask, idx] > 0).mean() < 0.05:
            continue
        diff = float(norm_log[r_mask, idx].mean() - norm_log[s_mask, idx].mean())
        cands.append((diff, idx))
    cands.sort(key=lambda x: x[0], reverse=True)
    return [idx for _, idx in cands[:n_ref]]


def main() -> None:
    t_total = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(H5AD_PATH)
    counts = load_aligned_counts(adata)
    genes = list(adata.var_names)
    gi = {g: i for i, g in enumerate(genes)}
    xy = np.asarray(adata.obsm["spatial"], dtype=np.float64)
    labels_str = np.asarray(adata.obs["cell_type"].astype(str).to_numpy())
    types = sorted(set(labels_str.tolist()))
    ti = {t: i for i, t in enumerate(types)}
    labels = np.array([ti[x] for x in labels_str], dtype=np.int64)
    lib = counts.sum(axis=1).astype(np.float64)
    norm_log, raw_log = da.normalize_library_size(counts)

    print(f"Loaded & aligned Breast Xenium: {counts.shape[0]} cells x {counts.shape[1]} genes (exact integers verified)")

    # 1. Library-size vs local-density confound audit (Phantom Claims Fig. 12 analogue)
    print("\n[1/4] Library-size vs local-density confound audit (r=30 um)...")
    dens_df, nbr30 = run_library_density_audit(xy, labels_str, lib)
    dens_df.to_csv(OUT_DIR / "aaai_library_density_confound.csv", index=False)
    print(dens_df.to_string(index=False))

    # 2. Real-tissue E1-E4 Evidence Ledger (1,000 perms)
    print("\n[2/4] Evaluating E1-E4 Evidence Ledger on 8 focal breast axes (tile=200 um, r=30 um, 1,000 perms)...")
    main6 = pd.read_csv(MAIN_6NN_CSV)
    cxcr4_present = [g for g in CXCR4_TARGETS if g in gi]
    ledger_rows = []
    for s, r, lig, rec_g in FOCAL_AXES:
        m_row = main6[(main6.sender == s) & (main6.receiver == r) & (main6.ligand == lig) & (main6.receptor == rec_g)].iloc[0]
        e2_st = "supported" if bool(m_row["glob_matched_exact_sig"]) else "not_supported"
        if m_row["edge_status"] != "evaluated" or int(m_row["n_qualifying_edges"]) < 10:
            e3_st = "underpowered"
        elif m_row["disentangled_class"] == "local_spatial_coupling_beyond_zonation":
            e3_st = "supported"
        else:
            e3_st = "not_supported"

        if lig == "CXCL12" and rec_g == "CXCR4":
            # Exclude ligand, receptor, and sender-type marker genes per Passing the Null R3
            sender_markers = set(MARKERS.get(s, []))
            tgt_genes = [g for g in cxcr4_present if g not in ({lig, rec_g} | sender_markers)]
            t_idx = [gi[g] for g in tgt_genes]
            t_norm = norm_log[:, t_idx]
            t_raw = raw_log[:, t_idx]
            excl = set(tgt_genes) | {lig, rec_g} | sender_markers
            ref_idx = select_nontarget_ref_genes(norm_log, counts, genes, labels, ti[s], ti[r], excl, n_ref=20)
            ref_norm = norm_log[:, ref_idx] if len(ref_idx) >= 3 else None
        else:
            t_norm = None
            t_raw = None
            ref_norm = None

        rec = eg.evaluate_claim_evidence_ledger(
            sender=s, receiver=r, ligand=lig, receptor=rec_g,
            e1_prior=True, e2_status=e2_st, e3_status=e3_st,
            xy=xy, labels=labels, sender_id=ti[s], receiver_id=ti[r],
            ligand_norm=norm_log[:, gi[lig]], receptor_norm=norm_log[:, gi[rec_g]],
            library_sizes=lib,
            target_matrix_norm=t_norm, target_matrix_raw=t_raw, ref_matrix_norm=ref_norm,
            ligand_raw_counts=counts[:, gi[lig]], receptor_raw_counts=counts[:, gi[rec_g]],
            radius_um=RADIUS_UM, tile_size_um=TILE_SIZE_UM,
            min_targets=3, min_lr_pairs=20, min_rho=0.02, alpha=0.05,
            n_perms=1000, seed=SEED, min_blocks=4,
        )
        rec["cycle1_disentangled_class"] = str(m_row["disentangled_class"])
        rec["cycle1_6nn_Q"] = float(m_row["ratio_obs"]) if pd.notna(m_row["ratio_obs"]) else np.nan
        rec["cycle1_6nn_wtt100_q_bh"] = float(m_row["wtt100_ratio_q_bh"]) if pd.notna(m_row["wtt100_ratio_q_bh"]) else np.nan
        ledger_rows.append(rec)

    ledger_df = pd.DataFrame(ledger_rows)
    ledger_df.to_csv(OUT_DIR / "aaai_real_breast_evidence_ledger.csv", index=False)
    with open(OUT_DIR / "aaai_real_breast_evidence_ledger.json", "w", encoding="utf-8") as f:
        json.dump(ledger_rows, f, indent=2, default=lambda x: None if isinstance(x, float) and np.isnan(x) else x)

    show_cols = ["sender", "receiver", "ligand", "n_targets_present", "n_lr_pairs_within_r",
                 "e2_status", "e3_status", "e4_status", "reporting_ceiling_lambda", "e4_reason"]
    print(ledger_df[show_cols].to_string(index=False))

    # 3. Real-tissue 6-class Decoy Audit on fibroblast -> immune (CXCL12-CXCR4 geometry)
    print("\n[3/4] Running 6-class Decoy Audit on real Breast Xenium integer counts "
          "(fibroblast->immune, CXCL12-CXCR4, 30 reps x 6 classes = 180 units, FC=2.0, 200 perms)...")
    t0 = time.perf_counter()
    units_df, summ_df, pr_df = da.run_decoy_audit_suite(
        counts=counts, gene_names=genes, xy=xy, labels=labels,
        sender_id=ti["fibroblast"], receiver_id=ti["immune"],
        ligand_gene="CXCL12", receptor_gene="CXCR4",
        n_replicates=30, n_target_genes=5, fold_change=2.0, carry_over_alpha=0.10,
        radius_um=RADIUS_UM, tile_size_um=TILE_SIZE_UM, alpha=0.05, n_perms=200, seed=SEED,
    )
    units_df.to_csv(OUT_DIR / "aaai_decoy_audit_units.csv", index=False)
    summ_df.to_csv(OUT_DIR / "aaai_decoy_audit_summary.csv", index=False)
    pr_df.to_csv(OUT_DIR / "aaai_base_rate_pr_plus.csv", index=False)
    print(f"  Decoy audit done in {time.perf_counter() - t0:.1f}s")
    piv = summ_df.pivot(index="claim_class", columns="gate", values="pass_rate")
    print(piv[["pass_unadj", "pass_dens_lib", "pass_sender_count", "pass_full_cond", "pass_full_raw_robust"]].round(3).to_string())

    # 4. Figures
    print("\n[4/4] Generating Cycle 2 AAAI figures...")
    make_decoy_figure(summ_df, pr_df)
    make_ledger_and_density_figure(labels_str, lib, nbr30, dens_df, ledger_df)
    print(f"\nCycle 2 AAAI audit complete in {time.perf_counter() - t_total:.1f}s.")


def make_decoy_figure(summ_df: pd.DataFrame, pr_df: pd.DataFrame) -> None:
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), gridspec_kw={"width_ratios": [1.45, 1.0]})

    ax = axes[0]
    cls_order = [
        "ligand_plant", "half_ligand_plant",
        "count_only_decoy", "regional_field_decoy", "carry_over_decoy", "shifted_sender_null",
    ]
    cls_labels = [
        "Ligand\nplant", "Half-ligand\nplant",
        "Count-only\ndecoy", "Regional-field\ndecoy", "Carry-over\ndecoy", "Shifted-sender\nnull",
    ]
    gate_specs = [
        ("pass_unadj", "Unadjusted (tile-centered)", "#d62728", "o", -0.24),
        ("pass_dens_lib", "+ density & log-lib", "#ff7f0e", "s", -0.08),
        ("pass_sender_count", "+ sender count (Adj. L4)", "#1f77b4", "D", 0.08),
        ("pass_full_raw_robust", "+ competing & raw check", "#2ca02c", "^", 0.24),
    ]
    # Background shading: green = should pass, red = should reject
    ax.axvspan(-0.5, 1.5, color="#e8f5e9", alpha=0.6, zorder=0)
    ax.axvspan(1.5, 5.5, color="#ffebee", alpha=0.5, zorder=0)
    for gkey, glabel, col, mk, dx in gate_specs:
        d = summ_df[summ_df.gate == gkey].set_index("claim_class").reindex(cls_order)
        x = np.arange(len(cls_order)) + dx
        y = d["pass_rate"].to_numpy() * 100.0
        lo = (d["pass_rate"] - d["ci_low_95"]).to_numpy() * 100.0
        hi = (d["ci_high_95"] - d["pass_rate"]).to_numpy() * 100.0
        ax.errorbar(x, y, yerr=[lo, hi], fmt=mk, color=col, markersize=5.5, capsize=2.5,
                    lw=1.1, label=glabel, zorder=3)
    ax.set_xticks(np.arange(len(cls_order)))
    ax.set_xticklabels(cls_labels, fontsize=8)
    ax.set_ylim(-5, 108)
    ax.set_ylabel("Units passed (%) [95% Clopper-Pearson CI]")
    ax.text(0.5, 102, "Valid gate PASSES", ha="center", fontsize=8, color="#1b5e20", fontweight="bold")
    ax.text(3.5, 102, "Valid gate REJECTS", ha="center", fontsize=8, color="#b71c1c", fontweight="bold")
    ax.set_title("A. Six-Class Decoy Audit (Breast Xenium, 30 units/class, FC=2.0)")
    ax.legend(fontsize=7.3, loc="upper right", bbox_to_anchor=(0.99, 0.94))

    ax2 = axes[1]
    pis = np.linspace(0.01, 0.60, 200)
    for gkey, glabel, col, _, _ in gate_specs:
        row = pr_df[pr_df.gate == gkey].iloc[0]
        tau = float(row["tau_ligand_plant"])
        phi = float(row["phi_count_only"])
        vals = [eg.base_rate_false_share(p, tau, phi) for p in pis]
        ax2.plot(pis, vals, color=col, lw=1.8, label=f"{glabel} (τ={tau:.2f}, φ={phi:.2f})")
    ax2.set_xscale("log")
    ax2.set_xlabel("True-claim prevalence π in candidate list (log scale)")
    ax2.set_ylabel("Post-gate false share PR⁺ (count-only decoys)")
    ax2.set_ylim(-0.03, 1.03)
    ax2.set_title("B. Base-Rate Law (PR⁺ vs Candidate Prevalence)")
    ax2.legend(fontsize=7.1, loc="lower left")

    fig.suptitle("AAAI Construct-Validity Decoy Audit Applied to Real Breast Xenium Data", y=1.01)
    fig.tight_layout()
    save_fig(fig, "aaai_decoy_audit_comparison")


def make_ledger_and_density_figure(
    labels_str: np.ndarray,
    lib: np.ndarray,
    nbr30: np.ndarray,
    dens_df: pd.DataFrame,
    ledger_df: pd.DataFrame,
) -> None:
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.0), gridspec_kw={"width_ratios": [1.0, 1.35]})

    ax = axes[0]
    med_lib = float(np.median(lib))
    bins = np.quantile(nbr30, np.linspace(0, 1, 9))
    bins = np.unique(bins)
    palette = {"epithelial": "#d62728", "fibroblast": "#2ca02c", "immune": "#1f77b4", "endothelial": "#9467bd"}
    for ct in ["epithelial", "fibroblast", "immune", "endothelial"]:
        m = labels_str == ct
        xs, ys = [], []
        for i in range(len(bins) - 1):
            bm = m & (nbr30 >= bins[i]) & (nbr30 < bins[i + 1] if i < len(bins) - 2 else nbr30 <= bins[i + 1])
            if bm.sum() >= 10:
                xs.append(float(np.median(nbr30[bm])))
                ys.append(float(np.median(lib[bm]) / med_lib))
        rho = float(dens_df[dens_df.group == ct]["spearman_rho_lib_vs_density"].iloc[0])
        if xs:
            ax.plot(xs, ys, "-o", color=palette[ct], label=f"{ct} (ρ={rho:+.2f})")
    ax.axhline(1.0, color="#666", ls="--", lw=0.8)
    ax.set_xlabel("Local cell density (neighbours within 30 µm)")
    ax.set_ylabel("Median library size / section median")
    ax.set_title("A. Library Size vs Local Density (Breast Xenium)")
    ax.legend(fontsize=7.8, loc="best")

    ax2 = axes[1]
    status_color = {
        "supported": "#2e7d32",
        "not_supported": "#c62828",
        "underpowered": "#f9a825",
        "untestable": "#90a4ae",
    }
    n = len(ledger_df)
    for i, r in ledger_df.iterrows():
        for j, col in enumerate(["e1_prior", "e2_status", "e3_status", "e4_status"]):
            st = ("supported" if r[col] else "not_supported") if col == "e1_prior" else str(r[col])
            ax2.scatter(j, n - 1 - i, s=260, marker="s", color=status_color.get(st, "#ccc"),
                        edgecolors="k", linewidths=0.5)
            short = {"supported": "SUP", "not_supported": "NO", "underpowered": "LOW", "untestable": "N/T"}[st]
            ax2.text(j, n - 1 - i, short, ha="center", va="center", fontsize=6.5,
                     color="white" if st in ("supported", "not_supported") else "black", fontweight="bold")
        ax2.text(3.65, n - 1 - i, f"λ={int(r['reporting_ceiling_lambda'])}", ha="left", va="center",
                 fontsize=8.2, fontweight="bold")

    y_labels = [f"{r.ligand}→{r.receptor}  ({r.sender[:3]}→{r.receiver[:3]})" for r in ledger_df.itertuples()]
    ax2.set_yticks(np.arange(n)[::-1])
    ax2.set_yticklabels(y_labels, fontsize=8)
    ax2.set_xticks([0, 1, 2, 3])
    ax2.set_xticklabels(["E1\nPrior", "E2\nExpr (M)", "E3\nSpatial (Q)", "E4\nResponse"], fontsize=8.5)
    ax2.set_xlim(-0.5, 4.35)
    ax2.set_ylim(-0.6, n - 0.4)
    ax2.set_title("B. E1–E4 Evidence Ledger & Binding Ceiling λ(c)")

    fig.suptitle("AAAI Evidence Ledger & Normalization-Density Check on Breast Xenium", y=1.01)
    fig.tight_layout()
    save_fig(fig, "aaai_evidence_ledger_and_density")


if __name__ == "__main__":
    main()
