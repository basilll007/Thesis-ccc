"""Generate publication-ready figures for Phase 2 CellGemma Experiments B & C.

Outputs (PNG 300 DPI + PDF):
  - results/figures/cellgemma_perturbation_lr_heatmap.png/.pdf
  - results/figures/cellgemma_counterfactual_ccc.png/.pdf

Every figure explicitly labels outputs as model-based predictions / counterfactual hypotheses.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

THIS_DIR = Path(__file__).resolve().parent
OUT_DIR = THIS_DIR / "outputs"
FIG_DIR = THIS_DIR.parents[1] / "results" / "figures"

TARGET_LR_ORDER = ["CXCL12", "CXCR4", "CD274", "PDCD1", "CD86", "CTLA4", "PTN", "SDC4"]
EXTRA_MARKERS = ["STAT1", "IRF1", "CXCL9", "CXCL10", "HLA-DRA", "VIM", "FN1", "MMP2", "SNAI1", "S100A4", "MKI67", "CCND1"]
PERT_SHORT = {
    "tahoe_panobinostat": "Panobinostat\n(Tahoe, HDACi)",
    "tahoe_trametinib": "Trametinib\n(Tahoe, MEKi)",
    "tahoe_palbociclib": "Palbociclib\n(Tahoe, CDK4/6i)",
    "tahoe_ifng_zeroshot": "IFNG*\n(Tahoe zero-shot)",
    "tahoe_tgfb1_zeroshot": "TGFB1*\n(Tahoe zero-shot)",
    "k562_cxcr4_kd": "CXCR4 KD\n(K562, CRISPRi)",
    "k562_myc_kd": "MYC KD\n(K562, CRISPRi)",
}


def save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_lr_heatmap() -> None:
    lr_df = pd.read_csv(OUT_DIR / "exp_b_lr_gene_shifts.csv")
    pw_df = pd.read_csv(OUT_DIR / "exp_b_pathway_summary.csv")

    perts = [p for p in PERT_SHORT if p in set(lr_df["pert_id"])]
    panel_genes_present = set(lr_df["gene"])
    genes = [g for g in TARGET_LR_ORDER + EXTRA_MARKERS if g in panel_genes_present]

    mat = np.full((len(genes), len(perts)), np.nan)
    deg_flag = np.zeros((len(genes), len(perts)), dtype=int)
    in_dec = np.ones((len(genes), len(perts)), dtype=bool)
    for j, pid in enumerate(perts):
        sub = lr_df[lr_df["pert_id"] == pid].set_index("gene")
        for i, g in enumerate(genes):
            if g not in sub.index:
                continue
            row = sub.loc[g]
            in_dec[i, j] = bool(row["in_decoder"])
            if in_dec[i, j]:
                mat[i, j] = float(row["mean_pred_lfc"])
                deg_flag[i, j] = int(row["n_seeds_in_deg_list"])

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.2, 6.8), gridspec_kw={"width_ratios": [1.85, 1.0]}
    )

    vmax = float(np.nanmax(np.abs(mat))) if np.any(np.isfinite(mat)) else 0.1
    vmax = max(vmax, 0.05)
    im = ax1.imshow(np.nan_to_num(mat, nan=0.0), cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    for i in range(len(genes)):
        for j in range(len(perts)):
            if not in_dec[i, j]:
                ax1.text(j, i, "NA", ha="center", va="center", fontsize=6.5, color="#666666", style="italic")
            else:
                val = mat[i, j]
                star = "*" if deg_flag[i, j] > 0 else ""
                if abs(val) >= 0.005 or deg_flag[i, j] > 0:
                    tc = "white" if abs(val) > 0.6 * vmax else "black"
                    ax1.text(j, i, f"{val:+.2f}{star}", ha="center", va="center", fontsize=6.0, color=tc)

    n_lr = sum(1 for g in TARGET_LR_ORDER if g in panel_genes_present)
    ax1.axhline(n_lr - 0.5, color="black", lw=1.2, ls="--")
    ax1.set_xticks(range(len(perts)))
    ax1.set_xticklabels([PERT_SHORT[p] for p in perts], rotation=28, ha="right", fontsize=8)
    ax1.set_yticks(range(len(genes)))
    ax1.set_yticklabels(genes, fontsize=8)
    ax1.set_title("A. CellGemma Predicted LFC (Panel LR & Pathway Genes)", fontsize=10, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax1, shrink=0.72, pad=0.02)
    cbar.set_label("Mean predicted LFC (expr − ctrl)", fontsize=8)

    # Panel B: pathway summary heatmap
    pw_order = ["ifng_pdl1_axis", "tgfb_caf_emt_axis", "cxcr4_downstream", "cell_cycle_prolif"]
    pw_labels = ["IFN-γ / PD-L1", "TGF-β / CAF / EMT", "CXCR4 targets", "Cell cycle / prolif"]
    pmat = np.full((len(pw_order), len(perts)), np.nan)
    for j, pid in enumerate(perts):
        sub = pw_df[pw_df["pert_id"] == pid].set_index("pathway")
        for i, pw in enumerate(pw_order):
            if pw in sub.index:
                pmat[i, j] = float(sub.loc[pw, "mean_pred_lfc"])
    pvmax = float(np.nanmax(np.abs(pmat))) if np.any(np.isfinite(pmat)) else 0.05
    pvmax = max(pvmax, 0.02)
    im2 = ax2.imshow(np.nan_to_num(pmat, nan=0.0), cmap="RdBu_r", vmin=-pvmax, vmax=pvmax, aspect="auto")
    for i in range(len(pw_order)):
        for j in range(len(perts)):
            if np.isfinite(pmat[i, j]):
                val = pmat[i, j]
                tc = "white" if abs(val) > 0.6 * pvmax else "black"
                ax2.text(j, i, f"{val:+.3f}", ha="center", va="center", fontsize=6.5, color=tc)
    ax2.set_xticks(range(len(perts)))
    ax2.set_xticklabels([PERT_SHORT[p].replace("\n", " ") for p in perts], rotation=40, ha="right", fontsize=6.8)
    ax2.set_yticks(range(len(pw_order)))
    ax2.set_yticklabels(pw_labels, fontsize=8)
    ax2.set_title("B. Mean Pathway LFC (Full Decoder)", fontsize=10, fontweight="bold")
    cbar2 = fig.colorbar(im2, ax=ax2, shrink=0.55, pad=0.03)
    cbar2.set_label("Mean LFC", fontsize=8)

    fig.suptitle(
        "CellGemma (google/cellgemma-e4b, 4-bit NF4, RTX 5060) — Model-Predicted Expression Shifts\n"
        "* = gene appeared in residual DEG list (≥1 seed); NA = absent from decoder (not imputed); "
        "IFNG*/TGFB1* = zero-shot cross-perturbation-type transfer",
        fontsize=9.5,
        y=1.03,
    )
    fig.tight_layout()
    save_fig(fig, "cellgemma_perturbation_lr_heatmap")


def plot_counterfactual_ccc() -> None:
    ccc = pd.read_csv(OUT_DIR / "exp_c_counterfactual_ccc.csv")
    led = pd.read_csv(OUT_DIR / "exp_c_evidence_ceiling_comparison.csv")

    prim = ccc[(ccc["graph"] == "6nn") & (ccc["alpha"] == 1.0) & (ccc["propagate_mode"] == "additive_bounded")].copy()
    prim["axis"] = prim["sender"] + "→" + prim["receiver"] + " (" + prim["ligand"] + "→" + prim["receptor"] + ")"

    # Pick top 12 axes by max |delta_M_exact| or |delta_Q|
    score = prim.groupby("axis").apply(
        lambda g: max(np.nanmax(np.abs(g["delta_M_exact"])), np.nanmax(np.abs(g["delta_Q"]))),
        include_groups=False,
    )
    top_axes = score.sort_values(ascending=False).head(10).index.tolist()
    sub = prim[prim["axis"].isin(top_axes)]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.8))

    # Panel A: delta_M_exact vs delta_Q scatter (uniform vs paracrine-gated)
    for mode, color, marker, label in [
        ("uniform_cell_type", "#1f77b4", "o", "Uniform cell-type (systemic)"),
        ("paracrine_gated_30um", "#d62728", "^", "Paracrine-gated (30 μm exp(-2d/r))"),
    ]:
        m = sub[sub["counterfactual_mode"] == mode]
        ax1.scatter(m["delta_M_exact"], m["delta_Q"], c=color, marker=marker, s=38, alpha=0.72, label=label, edgecolors="white", lw=0.4)

    ax1.axhline(0.0, color="#666", ls="--", lw=0.8)
    ax1.axvline(0.0, color="#666", ls="--", lw=0.8)
    ax1.annotate(
        "CD274→PDCD1 sparse artifact\n(PDCD1: 5/7,163 cells; ΔM ≈ 1e−6)",
        xy=(0.0005, 0.215), xytext=(0.025, 0.175),
        fontsize=7.2, color="#7a1c1c",
        arrowprops=dict(arrowstyle="->", color="#7a1c1c", lw=0.8),
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff4f4", ec="#d4a0a0", lw=0.7),
    )
    ax1.annotate(
        "Panobinostat PTN→SDC4\n(epi→epi, 2/3 seeds)\nΔM=+0.140, ΔQ=−0.002",
        xy=(0.1396, -0.0016), xytext=(0.088, 0.055),
        fontsize=7.0, color="#1f4e79",
        arrowprops=dict(arrowstyle="->", color="#1f4e79", lw=0.8),
        bbox=dict(boxstyle="round,pad=0.25", fc="#f2f7fc", ec="#8bb0d4", lw=0.7),
    )
    ax1.set_xlabel("Δ M_exact (matched non-spatial dyadic shift)", fontsize=9)
    ax1.set_ylabel("Δ Q (spatial specificity ratio E / M_exact)", fontsize=9)
    ax1.set_title("A. Expression Shift (ΔM_exact) vs Spatial Ratio Shift (ΔQ)", fontsize=10, fontweight="bold")
    ax1.legend(fontsize=8, frameon=True)
    ax1.grid(alpha=0.25)

    # Panel B: max |delta_z_wtt_Q| and lambda ceiling summary per perturbation
    perts = [p for p in PERT_SHORT if p in set(led["pert_id"])]
    x = np.arange(len(perts))
    w = 0.36
    dz_u, dz_p = [], []
    lam_u, lam_p = [], []
    for pid in perts:
        su = prim[(prim["pert_id"] == pid) & (prim["counterfactual_mode"] == "uniform_cell_type")]
        sp = prim[(prim["pert_id"] == pid) & (prim["counterfactual_mode"] == "paracrine_gated_30um")]
        dz_u.append(float(np.nanmax(np.abs(su["delta_z_wtt_Q"]))) if np.any(np.isfinite(su["delta_z_wtt_Q"])) else 0.0)
        dz_p.append(float(np.nanmax(np.abs(sp["delta_z_wtt_Q"]))) if np.any(np.isfinite(sp["delta_z_wtt_Q"])) else 0.0)
        lu = led[(led["pert_id"] == pid) & (led["counterfactual_mode"] == "uniform_cell_type")]
        lp = led[(led["pert_id"] == pid) & (led["counterfactual_mode"] == "paracrine_gated_30um")]
        lam_u.append(int(lu["lambda_cf"].max()) if len(lu) else 0)
        lam_p.append(int(lp["lambda_cf"].max()) if len(lp) else 0)

    b1 = ax2.bar(x - w / 2, dz_u, w, label="Uniform cell-type", color="#1f77b4", alpha=0.85)
    b2 = ax2.bar(x + w / 2, dz_p, w, label="Paracrine-gated (30 μm)", color="#d62728", alpha=0.85)
    for rect, lv in zip(b1, lam_u):
        ax2.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.03, f"λ≤{lv}", ha="center", va="bottom", fontsize=6.5, color="#1f77b4")
    for rect, lv in zip(b2, lam_p):
        ax2.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.03, f"λ≤{lv}", ha="center", va="bottom", fontsize=6.5, color="#d62728")

    ax2.set_xticks(x)
    ax2.set_xticklabels([PERT_SHORT[p].replace("\n", " ") for p in perts], rotation=35, ha="right", fontsize=7.0)
    ax2.set_ylabel("Max |Δ z_wtt100(Q)| across 64 LR axes", fontsize=9)
    ax2.set_title("B. Max Ratio z-Shift (incl. Sparse CD274→PDCD1) & λ Ceiling", fontsize=9.5, fontweight="bold")
    ax2.legend(fontsize=8, frameon=True)
    ax2.grid(axis="y", alpha=0.25)

    fig.suptitle(
        "MODEL-BASED COUNTERFACTUAL HYPOTHESES — CellGemma Shifts Propagated onto Fixed Breast Xenium Geometry\n"
        "(Predicted expression perturbations only; NOT experimentally measured intercellular signaling)",
        fontsize=9.5,
        fontweight="bold",
        y=1.03,
        color="#7a1c1c",
    )
    fig.tight_layout()
    save_fig(fig, "cellgemma_counterfactual_ccc")


def main() -> None:
    plot_lr_heatmap()
    plot_counterfactual_ccc()
    print(f"Saved CellGemma figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
