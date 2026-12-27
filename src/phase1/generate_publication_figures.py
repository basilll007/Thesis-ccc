"""Generate publication-ready Phase 1 figures (300 DPI PNG + vector PDF).

Produces four multi-panel figures strictly from verified Phase 1 outputs:
  Fig 1: Hypothesis 1 — Measurement & Detectability Floors and NOT_TESTABLE Stratification
  Fig 2: Biological Spatial Tissue Architecture & Cell-Communication Graphs
         (Real PDAC U5-a Excluded vs. Infiltrated ROIs + Real Breast Xenium Cell Polygons)
  Fig 3: Hypothesis 2 — Continuous (E, S) Phenotypes, Density Confounding & PDAC
         One-Section-Per-Tumour Sensitivity
  Fig 4: Hypothesis 2 — Mechanism-Matched Scale Ladder, Zonation vs. Spillover Bracket,
         and 5-Way L-R Verdicts

All datasets (Breast Xenium n=1 vs. PDAC CosMx 16 sections / 13 tumours) are kept
strictly separate and never pooled. Deterministic, CPU-only.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection, PolyCollection
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
G0_DIR = ROOT / "results" / "phase1_g0"
E1_DIR = ROOT / "results" / "phase1_e1"
E2_DIR = ROOT / "results" / "phase1_e2"
RAW_XENIUM = ROOT / "data" / "raw" / "10x_xenium_breast"
OUT_DIR = ROOT / "figures" / "phase1"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def set_pub_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "axes.labelweight": "bold",
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "legend.frameon": True,
            "legend.facecolor": "white",
            "legend.edgecolor": "#D0D7DE",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.9,
            "axes.edgecolor": "#333333",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def panel_label(ax: plt.Axes, letter: str, x: float = -0.11, y: float = 1.06) -> None:
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=13,
        fontweight="bold",
        va="bottom",
        ha="left",
        color="#111111",
    )


def save_fig(fig: plt.Figure, stem: str) -> None:
    png_path = OUT_DIR / f"{stem}.png"
    pdf_path = OUT_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved: {png_path.relative_to(ROOT)} & {pdf_path.relative_to(ROOT)}")


# ============================================================================
# FIGURE 1: HYPOTHESIS 1 — MEASUREMENT & DETECTABILITY (HEADLINE RESULT 1)
# ============================================================================
def make_fig1() -> None:
    g0_genes = pd.read_csv(G0_DIR / "h1_gene_detection_table.csv")
    g0_cells = pd.read_csv(G0_DIR / "h1_celltype_and_tcell_counts.csv")
    g0_strat = pd.read_csv(G0_DIR / "h1_not_testable_stratification.csv")
    e1_mde = pd.read_csv(E1_DIR / "h1_power_mde_curves.csv")

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.6))
    fig.subplots_adjust(wspace=0.34, hspace=0.40)

    # --- Panel A: Focal gene detection rates (Breast Xenium 280-gene vs PDAC CosMx background) ---
    ax = axes[0, 0]
    panel_label(ax, "A")
    bx = g0_genes[g0_genes["cohort"] == "breast_xenium_2fov_n1"].copy()
    focal_order = [
        "EPCAM", "SDC4", "CXCR4", "PTN", "CXCL12", "CD68", "CD163", "C1QA",
        "CD8A", "CD3E", "CD86", "FOXP3", "HAVCR2", "LAG3", "TIGIT", "CTLA4",
        "CD274", "PDCD1", "TGFB1", "TGFBR1", "TGFBR2",
    ]
    bx_sub = bx[bx["gene"].isin(focal_order)].set_index("gene").reindex(focal_order).reset_index()
    y_pos = np.arange(len(bx_sub))
    rates = bx_sub["detection_rate"].fillna(0.0).to_numpy() * 100.0
    absent = ~bx_sub["panel_present"].astype("boolean").fillna(False).to_numpy(dtype=bool)

    colors = []
    for r, is_abs in zip(rates, absent):
        if is_abs:
            colors.append("#9AA0A6")
        elif r < 1.0:
            colors.append("#D62728")
        elif r < 5.0:
            colors.append("#E69F00")
        else:
            colors.append("#0072B2")

    ax.barh(y_pos, rates, color=colors, edgecolor="#222222", linewidth=0.5, height=0.72)
    ax.axvline(1.0, color="#D62728", linestyle="--", linewidth=1.1, label="1% sparsity floor")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(bx_sub["gene"], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlabel("Cells with ≥1 transcript (%) — Breast Xenium V1 (280 genes, n=1)")
    ax.set_title("Per-Gene Transcript Detection & Panel Absences")
    ax.set_xlim(0, max(rates) * 1.18)

    for i, (r, is_abs, g) in enumerate(zip(rates, absent, bx_sub["gene"])):
        if is_abs:
            ax.text(0.8, i, "ABSENT FROM PANEL", va="center", ha="left", fontsize=7.5,
                    fontweight="bold", color="#666666", style="italic")
        elif g == "PDCD1":
            ax.text(r + 0.8, i, "0.07% (5/7,275 cells)", va="center", ha="left",
                    fontsize=7.5, fontweight="bold", color="#B22222")
        elif g == "CD274":
            ax.text(r + 0.8, i, "0.73% (53/7,275)", va="center", ha="left",
                    fontsize=7.5, fontweight="bold", color="#B22222")
        elif r < 5.0:
            ax.text(r + 0.8, i, f"{r:.1f}%", va="center", ha="left", fontsize=7.3, color="#8C5A00")

    legend_handles_a = [
        mpatches.Patch(color="#0072B2", label="≥5% detected"),
        mpatches.Patch(color="#E69F00", label="1–5% (marginal)"),
        mpatches.Patch(color="#D62728", label="<1% (NOT_TESTABLE)"),
        mpatches.Patch(color="#9AA0A6", label="Absent from panel"),
    ]
    ax.legend(handles=legend_handles_a, loc="lower right", fontsize=7.5)

    # --- Panel B: PDAC 16-section T-cell counts vs detection floors ---
    ax = axes[0, 1]
    panel_label(ax, "B")
    pdac_sec = g0_cells[
        (g0_cells["cohort"] == "pdac_cosmx_16sec_13tum")
        & (g0_cells["section_or_scope"] != "U5-a_crop")
    ].copy()
    pdac_sec = pdac_sec.sort_values("t_cell_count", ascending=True).reset_index(drop=True)
    y_s = np.arange(len(pdac_sec))
    h = 0.38
    ax.barh(y_s - h / 2, pdac_sec["t_cell_count"], height=h, color="#0072B2", alpha=0.88,
            label="Marker T-cell count")
    ax.barh(y_s + h / 2, pdac_sec["consensus_t_cell_count"].fillna(0), height=h, color="#009E73",
            alpha=0.88, label="Consensus T-cell count")
    ax.axvline(25, color="#D62728", linestyle="--", linewidth=1.2, label="n_T = 25 (zero-power floor)")
    ax.axvline(100, color="#E69F00", linestyle=":", linewidth=1.3, label="n_T = 100 (low-power band)")
    ax.set_yticks(y_s)
    labels_b = [f"{r.section_or_scope} ({r.treatment_status})" for r in pdac_sec.itertuples()]
    ax.set_yticklabels(labels_b, fontsize=7.8)
    ax.set_xlabel("T-cell count per section (PDAC-SMI CosMx, 16 sections / 13 tumours)")
    ax.set_title("Per-Section T-Cell Support & Detection Floors (PDAC)")
    ax.set_xscale("symlog", linthresh=10)
    ax.set_xlim(0, 3500)
    ax.legend(loc="lower right", fontsize=7.5)

    # --- Panel C: Analytical MDE Curves + Empirical Power vs Zonation Trap inset ---
    ax = axes[1, 0]
    panel_label(ax, "C", x=-0.16, y=1.06)
    ana = e1_mde[e1_mde["source"] == "analytical"].copy()
    det_palette = {
        0.001: ("#999999", "0.1% (~PDCD1)"),
        0.01: ("#D62728", "1% (~CTLA4/CD274)"),
        0.05: ("#E69F00", "5% (~CD3E/CD8A)"),
        0.10: ("#CC79A7", "10%"),
        0.25: ("#0072B2", "25% (~CXCL12)"),
        0.50: ("#009E73", "50% (~high expr)"),
    }
    for rate, (col, lbl) in det_palette.items():
        sub = ana[np.isclose(ana["detection_rate"], rate)].sort_values("n_T")
        ax.plot(sub["n_T"], sub["mde_fold_change"], marker="o", markersize=4, linewidth=1.8,
                color=col, label=lbl)
    ax.axhline(1.5, color="#111111", linestyle="--", linewidth=1.2, label="Target MDE ≤ 1.5×")
    ax.axvspan(5, 25, color="#FDE8E8", alpha=0.55, zorder=0)
    ax.text(11.5, 650, "r=65 µm\nlocal regime\n(median n_T=7)", fontsize=7.4, color="#A61C1C",
            ha="center", va="top", fontweight="bold")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Local T-cell count per group (n_T)")
    ax.set_ylabel("MDE Fold-Change (80% power, α=0.05)")
    ax.set_title("Analytical MDE Curves & Power-vs-Zonation Floor")
    ax.set_xlim(4.5, 1150)
    ax.set_ylim(1.05, 2200)
    ax.legend(loc="upper right", fontsize=7.2, ncol=2, title="Gene detection rate", title_fontsize=7.5)

    # Inset: Empirical v3 Power vs Zonation FPR (0/80 adequate!)
    ax_in = ax.inset_axes([0.16, 0.21, 0.39, 0.34])
    emp = e1_mde[(e1_mde["source"] == "empirical_v3_pooled") & (e1_mde["score"] == "Q")].copy()
    ax_in.axvspan(0, 0.10, ymin=0.80, ymax=1.0, color="#D4EFDF", alpha=0.8)
    ax_in.text(0.05, 0.90, "Adequate\n(0/80)", fontsize=6.5, ha="center", va="center",
               color="#145A32", fontweight="bold")
    null_cols = {"global": "#D62728", "block200": "#0072B2", "block100": "#E69F00",
                 "block50": "#CC79A7", "dist": "#009E73"}
    for nname, grp in emp.groupby("null"):
        ax_in.scatter(grp["zonation_fpr"], grp["power"], s=18, color=null_cols.get(nname, "#555"),
                      alpha=0.85, label=nname)
    ax_in.axvline(0.10, color="#333", linestyle="--", lw=0.7)
    ax_in.axhline(0.80, color="#333", linestyle="--", lw=0.7)
    ax_in.set_xlim(-0.03, 0.50)
    ax_in.set_ylim(-0.03, 1.05)
    ax_in.set_xlabel("Zonation FPR", fontsize=6.8)
    ax_in.set_ylabel("Power (Q)", fontsize=6.8)
    ax_in.tick_params(labelsize=6.5)
    ax_in.set_title("PDAC v3 Calibration", fontsize=7.2, fontweight="bold")

    # --- Panel D: Explicit NOT_TESTABLE vs Testable Stratification (Result 1 Headline) ---
    ax = axes[1, 1]
    panel_label(ax, "D")

    # Summarize 3 clean strata: Breast Xenium (33 axes), PDAC Marker (528), PDAC Consensus (528)
    bx_s = g0_strat[g0_strat["cohort"] == "breast_xenium_2fov_n1"]
    pd_s = g0_strat[g0_strat["cohort"] == "pdac_cosmx_16sec_13tum"]

    cats = [
        "panel_absent",
        "extreme_sparsity_lt_1pct",
        "near_background_negprobe",
        "insufficient_t_cells_lt_25",
        "insufficient_t_cells_lt_100_low_power",
        "testable_meets_g0_floor",
    ]
    cat_meta = {
        "panel_absent": ("#7F8C8D", "NOT_TESTABLE: Absent from panel"),
        "extreme_sparsity_lt_1pct": ("#C0392B", "NOT_TESTABLE: Sparsity <1%"),
        "near_background_negprobe": ("#E67E22", "NOT_TESTABLE: <2× neg-probe bg"),
        "insufficient_t_cells_lt_25": ("#8E44AD", "NOT_TESTABLE: n_T < 25"),
        "insufficient_t_cells_lt_100_low_power": ("#F1C40F", "NOT_TESTABLE: Low T (<100)"),
        "testable_meets_g0_floor": ("#1E8449", "Meets G0 screen floor"),
    }

    bar_labels = [
        "Breast Xenium (n=1)\n33 L–R axes",
        "PDAC CosMx (16 sec)\n528 screens (Marker T)",
        "PDAC CosMx (16 sec)\n528 screens (Consensus T)",
    ]
    counts_rows = [
        bx_s["primary_reason"].value_counts().to_dict(),
        pd_s["primary_reason"].value_counts().to_dict(),
        pd_s["consensus_reason"].value_counts().to_dict(),
    ]
    totals = [len(bx_s), len(pd_s), len(pd_s)]

    y_d = np.arange(len(bar_labels))
    lefts = np.zeros(len(bar_labels))
    for cat in cats:
        vals = np.array([row.get(cat, 0) / tot * 100.0 for row, tot in zip(counts_rows, totals)])
        col, lbl = cat_meta[cat]
        ax.barh(y_d, vals, left=lefts, color=col, edgecolor="white", linewidth=0.8, height=0.55, label=lbl)
        for j, (v, l, row) in enumerate(zip(vals, lefts, counts_rows)):
            raw_n = row.get(cat, 0)
            if v >= 7.5:
                txt_col = "white" if cat not in ("insufficient_t_cells_lt_100_low_power",) else "#222222"
                ax.text(l + v / 2.0, j, f"{raw_n}\n({v:.1f}%)", ha="center", va="center",
                        fontsize=7.6, fontweight="bold", color=txt_col)
        lefts += vals

    ax.set_yticks(y_d)
    ax.set_yticklabels(bar_labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Percentage of L–R section-axis screens (%)")
    ax.set_title("Primary Result 1: Explicit NOT_TESTABLE Stratification")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.42), ncol=2, fontsize=7.6)

    fig.suptitle(
        "Hypothesis 1 — Measurement Limits & Detection Floors Govern Spatial CCC Testability",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    save_fig(fig, "Fig1_H1_Detectability_and_NotTestable")


# ============================================================================
# FIGURE 2: BIOLOGICAL SPATIAL TISSUE ARCHITECTURE & CELL-COMMUNICATION GRAPHS
# ============================================================================
def _load_xenium_polygons_for_ids(target_ids: set[str], filename: str = "cell_boundaries.csv.gz") -> dict[str, np.ndarray]:
    """Read real micrometre cell or nucleus segmentation polygons for the requested ROI cell IDs."""
    poly_path = RAW_XENIUM / filename
    polys: dict[str, list[tuple[float, float]]] = {}
    with gzip.open(poly_path, "rt", encoding="utf-8") as fh:
        header = fh.readline()
        _ = header
        for line in fh:
            parts = line.strip().split(",")
            cid = parts[0].strip('"')
            if cid in target_ids:
                polys.setdefault(cid, []).append((float(parts[1]), float(parts[2])))
    return {cid: np.asarray(pts, dtype=float) for cid, pts in polys.items() if len(pts) >= 3}


def make_fig2() -> None:
    roi_data = json.load((E2_DIR / "e2_roi_biological_graphs.json").open())
    rois = {r["roi_name"]: r for r in roi_data["rois"]}

    fig, axes = plt.subplots(1, 3, figsize=(18.2, 6.7))
    fig.subplots_adjust(wspace=0.22, bottom=0.21, top=0.81)

    pdac_colors = {
        "epithelial_ductal_tumor": "#E05A47",
        "CAF_fibroblast": "#4A7FB5",
        "T_cell": "#00A878",
        "myeloid": "#F0A202",
        "B_plasma": "#9B5DE5",
        "endothelial": "#8D6E63",
        "pericyte_smc": "#A0B2C6",
        "acinar": "#D9D9D9",
        "endocrine": "#BDBDBD",
    }

    def _plot_pdac_roi(ax: plt.Axes, roi: dict, letter: str, title: str, subtitle: str) -> None:
        panel_label(ax, letter, x=-0.04, y=1.13)
        cx, cy = roi["center_x_um"], roi["center_y_um"]
        nodes = roi["nodes"]
        xs = np.array([n["x_um"] - cx for n in nodes])
        ys = np.array([n["y_um"] - cy for n in nodes])
        cts = [n["cell_type"] for n in nodes]

        # Draw mesoscale (20, 65] um edges involving immune/T cells (clean focal subset)
        sec_segs = []
        con_segs = []
        for e in roi["edges"]:
            u, v = e["source_node_index"], e["target_node_index"]
            cu, cv = cts[u], cts[v]
            involves_imm = (cu in ("T_cell", "myeloid")) or (cv in ("T_cell", "myeloid"))
            if not involves_imm:
                continue
            seg = [(xs[u], ys[u]), (xs[v], ys[v])]
            if e["edge_class"] == "physical_proximity_proxy_le_20um":
                con_segs.append(seg)
            else:
                sec_segs.append(seg)

        # Subsample mesoscale edges gently if very dense so biological cells stay crisp
        if len(sec_segs) > 280:
            rng = np.random.default_rng(42)
            idx = rng.choice(len(sec_segs), size=280, replace=False)
            sec_segs = [sec_segs[i] for i in idx]

        if sec_segs:
            lc_sec = LineCollection(sec_segs, colors="#009E73", linewidths=0.55, alpha=0.22,
                                    linestyles="--", zorder=1)
            ax.add_collection(lc_sec)
        if con_segs:
            lc_con = LineCollection(con_segs, colors="#111111", linewidths=1.35, alpha=0.80,
                                    linestyles="-", zorder=3)
            ax.add_collection(lc_con)

        # Plot cells ordered by visual hierarchy (stroma/other -> tumor -> myeloid -> T cell)
        order_groups = [
            (["acinar", "endocrine", "pericyte_smc", "endothelial", "B_plasma"], 32, 0.70, "#444444", 0.4, 2),
            (["CAF_fibroblast"], 42, 0.80, "#23476B", 0.5, 2.2),
            (["epithelial_ductal_tumor"], 52, 0.85, "#7A1F12", 0.55, 2.5),
            (["myeloid"], 56, 0.95, "#7A4D00", 0.7, 4),
            (["T_cell"], 95, 1.0, "#003D2B", 1.1, 5),
        ]
        for group_types, sz, alp, ec, lw, zo in order_groups:
            mask = [c in group_types for c in cts]
            if any(mask):
                pts_x = xs[mask]
                pts_y = ys[mask]
                cols = [pdac_colors.get(cts[i], "#CCCCCC") for i, m in enumerate(mask) if m]
                marker = "D" if group_types == ["T_cell"] else "o"
                ax.scatter(pts_x, pts_y, s=sz, c=cols, alpha=alp, edgecolors=ec,
                           linewidths=lw, marker=marker, zorder=zo)

        # Draw 65 um mesoscale niche ring & 20 um contact ring around ROI center
        ring65 = mpatches.Circle((0, 0), 65.0, fill=False, edgecolor="#1F2937",
                                 linestyle="--", linewidth=1.6, zorder=6)
        ring20 = mpatches.Circle((0, 0), 20.0, fill=False, edgecolor="#B91C1C",
                                 linestyle=":", linewidth=1.3, zorder=6)
        ax.add_patch(ring65)
        ax.add_patch(ring20)
        ax.text(46, 52, "65 µm\nniche", fontsize=7.6, fontweight="bold", color="#1F2937",
                ha="left", va="bottom",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#CBD5E1", alpha=0.88), zorder=7)

        # 50 um scale bar
        lim = 132
        ax.plot([-lim + 12, -lim + 62], [-lim + 12, -lim + 12], color="#111111", lw=2.8, zorder=8)
        ax.text(-lim + 37, -lim + 17, "50 µm", ha="center", va="bottom", fontsize=8.0,
                fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8), zorder=8)

        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_xlabel("Relative x (µm)")
        ax.set_ylabel("Relative y (µm)")
        ax.set_title(f"{title}\n{subtitle}", fontsize=8.8, fontweight="bold", pad=8)
        ax.set_facecolor("#FAFBFD")

    # Panel A: PDAC Immune-Excluded Geometry Candidate
    r_ex = rois["pdac_immune_excluded_geometry_candidate"]
    m_ex = r_ex["metrics"]
    _plot_pdac_roi(
        axes[0],
        r_ex,
        "A",
        "PDAC U5-a: Immune-Excluded Candidate",
        f"Core: {m_ex['n_epithelial_or_tumor_core']} tumour, 0 imm | Shell: {m_ex['n_caf_shell']} CAF, {m_ex['n_immune_shell']} imm (0 core edges)",
    )

    # Panel B: PDAC Tumor-Infiltrated Geometry Candidate
    r_in = rois["pdac_tumor_infiltrated_geometry_candidate"]
    m_in = r_in["metrics"]
    _plot_pdac_roi(
        axes[1],
        r_in,
        "B",
        "PDAC U5-a: Immune-Infiltrated Candidate",
        f"Core: {m_in['n_epithelial_or_tumor_core']} tumour, {m_in['n_immune_core']} imm ({m_in['n_T_cells_core']} T, {m_in['n_myeloid_core']} myel) | {m_in['n_focal_contact_proximity_edges_core']} core edges",
    )

    # Panel C: Breast Xenium TRUE Cell-Segmentation Polygons + CXCL12/CXCR4 Cell Graph
    ax = axes[2]
    panel_label(ax, "C", x=-0.04, y=1.13)
    r_bx = rois["breast_tumor_fibroblast_immune_interface"]
    m_bx = r_bx["metrics"]
    cx, cy = r_bx["center_x_um"], r_bx["center_y_um"]
    nodes = r_bx["nodes"]
    target_ids = {n["cell_id"] for n in nodes}
    poly_map = _load_xenium_polygons_for_ids(target_ids)

    bx_fill = {
        "epithelial": "#F29C8E",
        "fibroblast": "#9EC0DF",
        "immune": "#7AD4B4",
        "other": "#D8DCE2",
    }
    bx_edge = {
        "epithelial": "#B63A27",
        "fibroblast": "#34628D",
        "immune": "#0B6E4F",
        "other": "#888888",
    }

    poly_verts = []
    poly_fcs = []
    poly_ecs = []
    poly_lws = []
    cxcl12_pts = []
    cxcr4_pts = []
    xs = np.array([n["x_um"] - cx for n in nodes])
    ys = np.array([n["y_um"] - cy for n in nodes])
    cts = [n["cell_type"] for n in nodes]

    for i, n in enumerate(nodes):
        cid = n["cell_id"]
        ct = n["cell_type"]
        expr = n.get("highlight_expr") or n.get("highlight_expr_raw_counts") or {}
        is_cxcl12_fib = (ct == "fibroblast") and (expr.get("CXCL12", 0) > 0)
        is_cxcr4_imm = (ct == "immune") and (expr.get("CXCR4", 0) > 0)

        if cid in poly_map:
            pts = poly_map[cid] - np.array([[cx, cy]])
            poly_verts.append(pts)
            if is_cxcl12_fib:
                poly_fcs.append("#2B6CB0")
                poly_ecs.append("#0B2545")
                poly_lws.append(1.15)
                cxcl12_pts.append((xs[i], ys[i]))
            elif is_cxcr4_imm:
                poly_fcs.append("#00A878")
                poly_ecs.append("#003D2B")
                poly_lws.append(1.35)
                cxcr4_pts.append((xs[i], ys[i]))
            else:
                poly_fcs.append(bx_fill.get(ct, "#D8DCE2"))
                poly_ecs.append(bx_edge.get(ct, "#777777"))
                poly_lws.append(0.45)

    pc = PolyCollection(poly_verts, facecolors=poly_fcs, edgecolors=poly_ecs,
                        linewidths=poly_lws, alpha=0.86, zorder=2)
    ax.add_collection(pc)

    # Overlay focal fibroblast(CXCL12+) <-> immune(CXCR4+) edges: contact <=20um vs secreted (20,65]um
    con_segs = []
    sec_segs = []
    for e in r_bx["edges"]:
        u, v = e["source_node_index"], e["target_node_index"]
        nu, nv = nodes[u], nodes[v]
        eu = nu.get("highlight_expr") or nu.get("highlight_expr_raw_counts") or {}
        ev = nv.get("highlight_expr") or nv.get("highlight_expr_raw_counts") or {}
        pair_lr = (
            (nu["cell_type"] == "fibroblast" and eu.get("CXCL12", 0) > 0 and nv["cell_type"] == "immune" and ev.get("CXCR4", 0) > 0)
            or (nv["cell_type"] == "fibroblast" and ev.get("CXCL12", 0) > 0 and nu["cell_type"] == "immune" and eu.get("CXCR4", 0) > 0)
        )
        if not pair_lr:
            continue
        seg = [(xs[u], ys[u]), (xs[v], ys[v])]
        if e["edge_class"] == "physical_proximity_proxy_le_20um":
            con_segs.append(seg)
        else:
            sec_segs.append(seg)

    if sec_segs:
        ax.add_collection(LineCollection(sec_segs, colors="#D97706", linewidths=0.75,
                                         alpha=0.38, linestyles="--", zorder=4))
    if con_segs:
        ax.add_collection(LineCollection(con_segs, colors="#111111", linewidths=1.7,
                                         alpha=0.92, linestyles="-", zorder=5))

    if cxcr4_pts:
        arr = np.asarray(cxcr4_pts)
        ax.scatter(arr[:, 0], arr[:, 1], s=42, marker="*", color="#FFD166", edgecolors="#111111",
                   linewidths=0.6, zorder=6)

    ring65 = mpatches.Circle((0, 0), 65.0, fill=False, edgecolor="#1F2937",
                             linestyle="--", linewidth=1.6, zorder=7)
    ring20 = mpatches.Circle((0, 0), 20.0, fill=False, edgecolor="#B91C1C",
                             linestyle=":", linewidth=1.3, zorder=7)
    ax.add_patch(ring65)
    ax.add_patch(ring20)
    ax.text(46, 52, "65 µm\n(~6.3 cells)", fontsize=7.6, fontweight="bold", color="#1F2937",
            ha="left", va="bottom",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#CBD5E1", alpha=0.88), zorder=8)

    lim = 132
    ax.plot([-lim + 12, -lim + 62], [-lim + 12, -lim + 12], color="#111111", lw=2.8, zorder=8)
    ax.text(-lim + 37, -lim + 17, "50 µm", ha="center", va="bottom", fontsize=8.0,
            fontweight="bold", color="#111111",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8), zorder=8)

    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("Relative x (µm)")
    ax.set_ylabel("Relative y (µm)")
    ax.set_title(
        "Breast Xenium V1: True Cell Polygons & L–R Graph\n"
        f"406 cells ({m_bx['n_cxcl12_positive_fibroblasts']} CXCL12+ fib, {m_bx['n_cxcr4_positive_immune']} CXCR4+ imm; n=1 demo)",
        fontsize=8.8, fontweight="bold", pad=8,
    )
    ax.set_facecolor("#FAFBFD")

    # Shared bottom legend
    handles = [
        mpatches.Patch(facecolor="#E05A47", edgecolor="#7A1F12", label="Tumour / Epithelial"),
        mpatches.Patch(facecolor="#4A7FB5", edgecolor="#23476B", label="CAF / Fibroblast (dark = CXCL12+)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#00A878", markeredgecolor="#003D2B",
                   markersize=7.5, label="T cell / Immune (★ = CXCR4+)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#F0A202", markeredgecolor="#7A4D00",
                   markersize=7.5, label="Myeloid"),
        plt.Line2D([0], [0], color="#111111", lw=1.6, ls="-", label="Contact proximity edge (≤20 µm)"),
        plt.Line2D([0], [0], color="#009E73", lw=1.2, ls="--", label="Mesoscale proximity edge (20–65 µm)"),
        plt.Line2D([0], [0], color="#D97706", lw=1.2, ls="--", label="CXCL12+→CXCR4+ edge (20–65 µm)"),
        plt.Line2D([0], [0], color="#1F2937", lw=1.6, ls="--", label="65 µm niche disk (dotted = 20 µm)"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.015),
               ncol=4, fontsize=8.3, frameon=True)

    fig.suptitle(
        "Biological Spatial Tissue Architecture & Multi-Scale Cell-Proximity Graphs (Exploratory Geometry ROIs)",
        fontsize=12.8, fontweight="bold", y=0.97,
    )
    save_fig(fig, "Fig2_Biological_Cell_Graph_Architecture")


# ============================================================================
# FIGURE 3: HYPOTHESIS 2 — CONTINUOUS (E, S) PHENOTYPES & PDAC SENSITIVITY
# ============================================================================
def make_fig3() -> None:
    bx_es = pd.read_csv(E1_DIR / "e1_breast_xenium_es_anchors.csv")
    pd_e = pd.read_csv(E1_DIR / "e1_pdac_u5a_crop_geometric_e.csv")
    pd_sens = pd.read_csv(E1_DIR / "e1_pdac_one_section_per_tumour_sensitivity.csv")
    e1_sum = json.load((E1_DIR / "e1_independence_and_summary.json").open())
    cells_df = pd.read_csv(RAW_XENIUM / "cells.csv.gz", usecols=["x_centroid", "y_centroid"])

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 10.6))
    fig.subplots_adjust(wspace=0.38, hspace=0.38)

    # --- Panel A: Breast Xenium r=65 um Spatial Map of TESTABLE vs NOT_TESTABLE (+ Desert) ---
    ax = axes[0, 0]
    panel_label(ax, "A")
    b65 = bx_es[bx_es["radius_um"] == 65.0].copy()
    b65["x_um"] = cells_df["x_centroid"].to_numpy()[b65["anchor_cell_index"].to_numpy()]
    b65["y_um"] = cells_df["y_centroid"].to_numpy()[b65["anchor_cell_index"].to_numpy()]

    desert = (b65["testable_status"] == "NOT_TESTABLE") & (b65["n_T"] < 5)
    low_t = (b65["testable_status"] == "NOT_TESTABLE") & (b65["n_T"] >= 5)
    testable = b65["testable_status"] == "TESTABLE"

    ax.scatter(b65.loc[low_t, "x_um"], b65.loc[low_t, "y_um"], s=5, c="#CBD5E1", alpha=0.65,
               label=f"NOT_TESTABLE: Low T 5–24 / no-comp (n={int(low_t.sum())})")
    ax.scatter(b65.loc[desert, "x_um"], b65.loc[desert, "y_um"], s=6, c="#F5B7B1", alpha=0.75,
               label=f"NOT_TESTABLE: Immune Desert n_T<5 (n={int(desert.sum())})")
    ax.scatter(b65.loc[testable, "x_um"], b65.loc[testable, "y_um"], s=34, c="#0072B2",
               edgecolors="#111111", linewidths=0.6, zorder=5,
               label=f"TESTABLE: n_T≥25 & valid comp (n={int(testable.sum())}, 0.66%)")
    ax.set_xlabel("Xenium x (µm)")
    ax.set_ylabel("Xenium y (µm)")
    ax.set_aspect("equal")
    ax.set_title("Breast Xenium r=65 µm Anchors: 99.34% NOT_TESTABLE (n=1)")
    ax.legend(loc="lower right", fontsize=7.3, markerscale=1.2)

    # --- Panel B: Continuous (E, S) Joint Distribution & Block-Bootstrap Independence ---
    ax = axes[0, 1]
    panel_label(ax, "B", x=-0.16, y=1.06)
    b100_t = bx_es[(bx_es["radius_um"] == 100.0) & (bx_es["testable_status"] == "TESTABLE")].dropna(
        subset=["E_exclusion", "S_suppression"]
    )
    b65_t = b65[b65["testable_status"] == "TESTABLE"].dropna(subset=["E_exclusion", "S_suppression"])

    ax.scatter(b100_t["E_exclusion"], b100_t["S_suppression"], s=14, c="#94A3B8", alpha=0.45,
               label=f"r=100 µm testable (n={len(b100_t)}; S-density r=-0.83)")
    sc = ax.scatter(b65_t["E_exclusion"], b65_t["S_suppression"], s=58, c=b65_t["n_T"],
                    cmap="viridis", edgecolors="#111111", linewidths=0.7, zorder=5,
                    label=f"r=65 µm primary (n={len(b65_t)})")
    cb = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.046)
    cb.set_label("Local n_T (r=65 µm)", fontsize=8.0)

    ax.axvline(0, color="#555555", linestyle=":", lw=1.0)
    ax.axhline(0, color="#555555", linestyle=":", lw=1.0)
    h2 = e1_sum["H2_0_independence_breast_r65"]
    ax.text(
        0.33,
        0.27,
        f"Primary r=65 µm (n=24, 4 blocks, n=1):\n"
        f"Spearman ρ(E, S) = {h2['spearman_rho']:+.3f}\n"
        f"95% block-boot CI: [{h2['ci95_low']:+.3f}, {h2['ci95_high']:+.3f}]\n"
        f"Inconclusive (not pop. inference)",
        transform=ax.transAxes,
        va="bottom",
        ha="left",
        fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.32", fc="#FFFDF5", ec="#D97706", alpha=0.95),
    )
    ax.set_xlabel("Continuous Geometric Exclusion E = log₂((ρ_out+ε)/(ρ_in+ε))")
    ax.set_ylabel("Disjoint Suppression S (7-gene z-score)")
    ax.set_title("Continuous (E, S) Joint Space (Exploratory Breast n=1)")
    ax.legend(loc="lower left", fontsize=7.3)

    # --- Panel C: PDAC U5-a Crop Geometric Exclusion & T-Cell Floor Across Radii ---
    ax = axes[1, 0]
    panel_label(ax, "C")
    radii = [30.0, 65.0, 100.0]
    bx_t_data = [bx_es[bx_es["radius_um"] == r]["n_T"].to_numpy() for r in radii]
    pd_t_data = [pd_e[pd_e["radius_um"] == r]["n_T"].to_numpy() for r in radii]

    pos_bx = np.array([1.0, 2.5, 4.0]) - 0.22
    pos_pd = np.array([1.0, 2.5, 4.0]) + 0.22

    bp1 = ax.boxplot(bx_t_data, positions=pos_bx, widths=0.36, patch_artist=True,
                     showfliers=False, medianprops=dict(color="#111111", lw=1.6))
    bp2 = ax.boxplot(pd_t_data, positions=pos_pd, widths=0.36, patch_artist=True,
                     showfliers=False, medianprops=dict(color="#111111", lw=1.6))
    for p in bp1["boxes"]:
        p.set(facecolor="#5DADE2", alpha=0.85)
    for p in bp2["boxes"]:
        p.set(facecolor="#E67E22", alpha=0.85)

    ax.axhline(25, color="#D62728", linestyle="--", lw=1.3, label="n_T = 25 detection floor")
    ax.axhline(5, color="#7F8C8D", linestyle=":", lw=1.1, label="n_T = 5 immune-desert cutoff")
    ax.set_xticks([1.0, 2.5, 4.0])
    ax.set_xticklabels(["r = 30 µm", "r = 65 µm\n(primary)", "r = 100 µm"])
    ax.set_ylabel("T-cell proxy count per interface disk (n_T)")
    ax.set_title("Local T-Cell Counts per Disk vs. Detection Floor")
    ax.text(
        0.03,
        0.95,
        "PDAC U5-a crop (3,020 anchors): 0% testable at all radii\n(max n_T = 9; S = NOT_AVAILABLE_PENDING_H5AD)",
        transform=ax.transAxes,
        va="top",
        fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", fc="#FEF5E7", ec="#E67E22", alpha=0.95),
    )
    h_c = [
        mpatches.Patch(color="#5DADE2", label="Breast Xenium 2-FOV (3,658 anchors)"),
        mpatches.Patch(color="#E67E22", label="PDAC U5-a crop (3,020 anchors)"),
        plt.Line2D([0], [0], color="#D62728", ls="--", lw=1.3, label="n_T = 25 detection floor"),
    ]
    ax.legend(handles=h_c, loc="upper left", bbox_to_anchor=(0.01, 0.80), fontsize=7.4)

    # --- Panel D: PDAC 13-Tumour One-Section-Per-Tumour Sensitivity (Resolves Freebuff M2) ---
    ax = axes[1, 1]
    panel_label(ax, "D", x=-0.16, y=1.06)
    null_order = ["global", "dist", "block200", "block100", "block50"]
    ann_styles = {
        "consensus_T": ("#0072B2", "o", -0.22, "Consensus T"),
        "marker": ("#009E73", "s", 0.0, "Marker T"),
        "author_mapped": ("#D55E00", "^", 0.22, "Author mapped"),
    }
    x_base = np.arange(len(null_order))
    for ann, (col, mk, dx, lbl) in ann_styles.items():
        sub = pd_sens[pd_sens["annotation"] == ann]
        mins, maxs, meds = [], [], []
        for nl in null_order:
            vals = sub[sub["null"] == nl]["n_sig_q05"].to_numpy()
            mins.append(vals.min())
            maxs.append(vals.max())
            meds.append(np.median(vals))
        xs = x_base + dx
        ax.vlines(xs, mins, maxs, color=col, lw=2.2, alpha=0.75)
        ax.scatter(xs, meds, color=col, marker=mk, s=55, edgecolor="#111111", lw=0.6, zorder=4, label=lbl)
        # Show spread caps
        ax.scatter(xs, mins, color=col, marker="_", s=50, lw=1.6)
        ax.scatter(xs, maxs, color=col, marker="_", s=50, lw=1.6)

    ax.set_xticks(x_base)
    ax.set_xticklabels(["Global", "Distance\nstratified", "Block 200 µm\n(primary)", "Block 100 µm", "Block 50 µm"])
    ax.set_ylabel("BH-sig tumours / 13 (8 selections)")
    ax.set_ylim(-0.25, 4.15)
    ax.set_yticks([0, 1, 2, 3])
    ax.set_title("PDAC 13-Tumour Sensitivity to 2-Section Donors (Resolves M2)")
    ax.text(
        0.03,
        0.96,
        "Direction stable (frac z>0 = 0.69–1.00), but BH count\nvaries 0–3/13 by section & null (block200 cons.: 1/13)",
        transform=ax.transAxes,
        va="top",
        fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.28", fc="#F4F6F7", ec="#7F8C8D", alpha=0.95),
    )
    ax.legend(loc="upper left", bbox_to_anchor=(0.02, 0.78), fontsize=7.5)

    fig.suptitle(
        "Hypothesis 2 (Part I) — Continuous (E, S) Phenotypes, Detection Attrition & PDAC Tumour-Level Sensitivity",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    save_fig(fig, "Fig3_H2_Continuous_ES_and_Sensitivity")


# ============================================================================
# FIGURE 4: HYPOTHESIS 2 — SCALE LADDER, ZONATION VS SPILLOVER & L-R VERDICTS
# ============================================================================
def make_fig4() -> None:
    topo = pd.read_csv(E2_DIR / "e2_graph_topology_sensitivity.csv")
    bx_lr = pd.read_csv(E2_DIR / "e2_breast_lr_scale_ladder_verdicts.csv")
    pd_e2 = pd.read_csv(E2_DIR / "e2_pdac_v3_consolidated_verdicts.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 10.4))
    fig.subplots_adjust(wspace=0.40, hspace=0.40)

    scale_order = [
        "delaunay_capped_20um", "radius_20um", "radius_30um", "radius_40um",
        "radius_65um", "radius_100um", "radius_150um", "knn6_capped_50um",
    ]
    scale_short = ["Del\n≤20", "20\nµm", "30\nµm", "40\nµm", "65\nµm*", "100\nµm", "150\nµm", "6-NN\n≤50"]

    # --- Panel A: Graph Topology & Edge Growth Across Scale Ladder (H1 Item 3) ---
    ax = axes[0, 0]
    panel_label(ax, "A")
    x = np.arange(len(scale_order))
    for cohort, col, mk, lbl in [
        ("breast_xenium", "#0072B2", "o", "Breast Xenium (7,163 cells, n=1)"),
        ("pdac_u5a_crop", "#D55E00", "s", "PDAC U5-a crop (8,000 cells)"),
    ]:
        sub = topo[topo["cohort"] == cohort].set_index("graph").reindex(scale_order)
        mean_deg = 2.0 * sub["n_undirected_edges"].to_numpy() / sub["n_cells"].to_numpy()
        ax.plot(x, mean_deg, marker=mk, lw=2.0, markersize=5.5, color=col, label=lbl)

    ax.axvspan(-0.4, 1.4, color="#FADBD8", alpha=0.35, label="Contact regime (spillover risk)")
    ax.axvspan(3.6, 6.4, color="#FCF3CF", alpha=0.45, label="Mesoscale/niche (zonation risk)")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(scale_short, fontsize=8.0)
    ax.set_ylabel("Mean undirected cell degree (log scale)")
    ax.set_title("Spatial Graph Degree Growth Across Mechanism-Matched Scales")
    ax.legend(loc="upper left", fontsize=7.4)

    # --- Panel B: Breast Xenium Scale Ladder Q vs Nulls (CXCL12-CXCR4 fib->imm & PTN-SDC4 epi->fib) ---
    ax = axes[0, 1]
    panel_label(ax, "B")
    # Average across the 2 FOVs for crispness, plotting within_type_tile_expr (zonation-preserving)
    focal_pairs = [
        ("fibroblast", "immune", "CXCL12", "CXCR4", "#0072B2", "o", "CXCL12→CXCR4 (fib→imm)"),
        ("epithelial", "fibroblast", "PTN", "SDC4", "#009E73", "s", "PTN→SDC4 (epi→fib)"),
        ("immune", "immune", "CD86", "CTLA4", "#E69F00", "^", "CD86→CTLA4 (imm→imm)"),
    ]
    wtt = bx_lr[bx_lr["null_mode"] == "within_type_tile_expr"].copy()
    for s, r, lig, rec, col, mk, lbl in focal_pairs:
        sub = wtt[(wtt["sender"] == s) & (wtt["receiver"] == r) & (wtt["ligand"] == lig) & (wtt["receptor"] == rec)]
        agg = sub.groupby("graph")["ratio_z"].mean().reindex(scale_order)
        ax.plot(x, agg.to_numpy(), marker=mk, lw=1.9, markersize=5.5, color=col, label=lbl)

    ax.axhline(0, color="#333333", lw=0.9, ls="-")
    ax.axhline(1.96, color="#D62728", lw=1.0, ls="--", label="Nominal z = +1.96 (uncorrected)")
    ax.set_xticks(x)
    ax.set_xticklabels(scale_short, fontsize=8.0)
    ax.set_ylabel("Mean within-type-tile ratio z-score (z_Q)")
    ax.set_title("Breast Xenium Scale-Ladder Zonation-Null z_Q (0 BH-Supported)")
    ax.legend(loc="upper right", fontsize=7.4)

    # --- Panel C: PDAC 16-Section Block-Bootstrap Forest Plot of Q (CXCL12->CXCR4 CAF->T) ---
    ax = axes[1, 0]
    panel_label(ax, "C")
    bs = pd_e2[pd_e2["record_type"] == "Q_block_bootstrap_section"].copy()
    bs = bs.sort_values("ratio_obs", ascending=True).reset_index(drop=True)
    y_bs = np.arange(len(bs))
    q_obs = bs["ratio_obs"].to_numpy()
    q_lo = bs["Q_ci_low"].to_numpy()
    q_hi = bs["Q_ci_high"].to_numpy()
    verdicts_bs = bs["verdict"].to_numpy()

    for i in range(len(bs)):
        col = "#7F8C8D" if verdicts_bs[i] == "NOT_TESTABLE" else "#0072B2"
        if np.isfinite(q_lo[i]) and np.isfinite(q_hi[i]):
            ax.plot([q_lo[i], q_hi[i]], [i, i], color=col, lw=1.8, alpha=0.85)
        ax.scatter(q_obs[i], i, color=col, s=36, edgecolor="#111111", lw=0.5, zorder=4)

    ax.axvline(1.0, color="#D62728", ls="--", lw=1.2, label="Q = 1 (no proximity enrichment)")
    ax.set_yticks(y_bs)
    ax.set_yticklabels([f"{r.section} (tum {r.tumour})" for r in bs.itertuples()], fontsize=7.6)
    ax.set_xlabel("CXCL12→CXCR4 (CAF→T) proximity ratio Q = E / M_exact (95% block-bootstrap CI)")
    ax.set_title("PDAC 16 Sections (13 Tumours): Block-Bootstrap Q & Uncertainty")
    ax.set_xlim(0.2, min(4.2, np.nanmax(q_hi) * 1.05))
    h_p = [
        plt.Line2D([0], [0], marker="o", color="#0072B2", lw=1.8, markersize=5.5, label="NO_SIGNAL (9/16)"),
        plt.Line2D([0], [0], marker="o", color="#7F8C8D", lw=1.8, markersize=5.5, label="NOT_TESTABLE (7/16)"),
        plt.Line2D([0], [0], color="#D62728", ls="--", lw=1.2, label="Null Q = 1.0"),
    ]
    ax.legend(handles=h_p, loc="lower right", fontsize=7.5)

    # --- Panel D: Final 5-Way L-R Verdict Breakdown (Breast Scale Ladder vs PDAC 13 Tumours) ---
    ax = axes[1, 1]
    panel_label(ax, "D")
    # Unique axis x pair x graph x fov tests in Breast (576 under primary within_type_tile_expr)
    bx_v = wtt["verdict"].value_counts().to_dict()
    pd_mt = pd_e2[pd_e2["record_type"] == "multi_tumour_v3"]["verdict"].value_counts().to_dict()
    pd_bs = bs["verdict"].value_counts().to_dict()

    v_order = ["SUPPORTED", "EXPLAINED_BY_SPILLOVER", "EXPLAINED_BY_ZONATION",
               "EXPLAINED_BY_ABUNDANCE", "NOT_TESTABLE", "NO_SIGNAL"]
    v_meta = {
        "SUPPORTED": ("#1E8449", "SUPPORTED (0 across all tracks)"),
        "EXPLAINED_BY_SPILLOVER": ("#8E44AD", "EXPLAINED_BY_SPILLOVER"),
        "EXPLAINED_BY_ZONATION": ("#E67E22", "EXPLAINED_BY_ZONATION"),
        "EXPLAINED_BY_ABUNDANCE": ("#2E86C1", "EXPLAINED_BY_ABUNDANCE"),
        "NOT_TESTABLE": ("#7F8C8D", "NOT_TESTABLE"),
        "NO_SIGNAL": ("#D5DBDB", "NO_SIGNAL"),
    }
    tracks = [
        f"Breast Xenium Ladder\n({len(wtt)} tests, n=1)",
        f"PDAC Multi-Tumour v3\n({int(sum(pd_mt.values()))} records, 13 tumours)",
        f"PDAC Block-Bootstrap\n({len(bs)} sections, 13 tumours)",
    ]
    rows_v = [bx_v, pd_mt, pd_bs]
    tots_v = [len(wtt), sum(pd_mt.values()), len(bs)]

    y_v = np.arange(len(tracks))
    lefts = np.zeros(len(tracks))
    for vkey in v_order:
        vals = np.array([r.get(vkey, 0) / t * 100.0 for r, t in zip(rows_v, tots_v)])
        col, lbl = v_meta[vkey]
        ax.barh(y_v, vals, left=lefts, color=col, edgecolor="white", lw=0.8, height=0.55, label=lbl)
        for j, (val, l, r) in enumerate(zip(vals, lefts, rows_v)):
            raw_n = r.get(vkey, 0)
            if val >= 9.0:
                tcol = "#222222" if vkey == "NO_SIGNAL" else "white"
                ax.text(l + val / 2.0, j, f"{raw_n}\n({val:.1f}%)", ha="center", va="center",
                        fontsize=7.6, fontweight="bold", color=tcol)
        lefts += vals

    ax.set_yticks(y_v)
    ax.set_yticklabels(tracks, fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Percentage of evaluated L–R tests (%)")
    ax.set_title("Calibrated L–R Verdicts: 0 SUPPORTED After Controls")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.44), ncol=2, fontsize=7.5)

    fig.suptitle(
        "Hypothesis 2 (Part II) — Scale-Ladder Sensitivity, Zonation/Spillover Controls & L–R Verdicts",
        fontsize=12.5, fontweight="bold", y=0.985,
    )
    save_fig(fig, "Fig4_H2_Scale_Ladder_Nulls_and_LR_Verdicts")


# ============================================================================
# FIGURE 5: HIGH-MAGNIFICATION CELL+NUCLEUS GRAPH & DIRECTED L-R NETWORK
# ============================================================================
def make_fig5() -> None:
    """High-mag real cell+nucleus microscopy-style cell graph + Naive vs Audited L-R network."""
    roi_data = json.load((E2_DIR / "e2_roi_biological_graphs.json").open())
    rois = {r["roi_name"]: r for r in roi_data["rois"]}
    r_bx = rois["breast_tumor_fibroblast_immune_interface"]
    cx, cy = r_bx["center_x_um"], r_bx["center_y_um"]
    nodes = r_bx["nodes"]

    # Pick a crisp 130x130 um sub-window centered around (-35, +20) where epithelial, CXCL12+ fib, and CXCR4+ immune meet
    zx, zy, half = -35.0, 20.0, 68.0
    xs = np.array([n["x_um"] - cx for n in nodes])
    ys = np.array([n["y_um"] - cy for n in nodes])
    in_zoom = (np.abs(xs - zx) <= half + 15) & (np.abs(ys - zy) <= half + 15)
    zoom_ids = {nodes[i]["cell_id"] for i in np.where(in_zoom)[0]}

    cell_polys = _load_xenium_polygons_for_ids(zoom_ids, "cell_boundaries.csv.gz")
    nuc_polys = _load_xenium_polygons_for_ids(zoom_ids, "nucleus_boundaries.csv.gz")

    fig = plt.figure(figsize=(17.6, 6.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.0, 1.0], wspace=0.22, bottom=0.18, top=0.82)
    ax_zoom = fig.add_subplot(gs[0, 0])
    ax_naive = fig.add_subplot(gs[0, 1])
    ax_audit = fig.add_subplot(gs[0, 2])

    # --- Panel A: High-Mag Real Cell + Nucleus Polygon Cell-Communication Graph ---
    panel_label(ax_zoom, "A", x=-0.05, y=1.10)
    bx_fill = {"epithelial": "#F5B7B1", "fibroblast": "#AED6F1", "immune": "#A3E4D7", "other": "#E5E7EB"}
    bx_edge = {"epithelial": "#B03A2E", "fibroblast": "#2E86C1", "immune": "#117864", "other": "#7F8C8D"}

    c_verts, c_fcs, c_ecs, c_lws = [], [], [], []
    n_verts, n_fcs = [], []
    cxcr4_stars = []
    for i in np.where(in_zoom)[0]:
        n = nodes[i]
        cid = n["cell_id"]
        ct = n["cell_type"]
        expr = n.get("highlight_expr") or n.get("highlight_expr_raw_counts") or {}
        is_cxcl12 = (ct == "fibroblast") and (expr.get("CXCL12", 0) > 0)
        is_cxcr4 = (ct == "immune") and (expr.get("CXCR4", 0) > 0)

        if cid in cell_polys:
            pts = cell_polys[cid] - np.array([[cx + zx, cy + zy]])
            c_verts.append(pts)
            if is_cxcl12:
                c_fcs.append("#2874A6")
                c_ecs.append("#0B2545")
                c_lws.append(1.4)
            elif is_cxcr4:
                c_fcs.append("#148F77")
                c_ecs.append("#063B2F")
                c_lws.append(1.6)
                cxcr4_stars.append((xs[i] - zx, ys[i] - zy))
            else:
                c_fcs.append(bx_fill.get(ct, "#E5E7EB"))
                c_ecs.append(bx_edge.get(ct, "#7F8C8D"))
                c_lws.append(0.7)

        if cid in nuc_polys:
            npts = nuc_polys[cid] - np.array([[cx + zx, cy + zy]])
            n_verts.append(npts)
            n_fcs.append("#FFFFFF" if (is_cxcl12 or is_cxcr4) else "#4B5563")

    ax_zoom.add_collection(PolyCollection(c_verts, facecolors=c_fcs, edgecolors=c_ecs,
                                          linewidths=c_lws, alpha=0.88, zorder=2))
    ax_zoom.add_collection(PolyCollection(n_verts, facecolors=n_fcs, edgecolors="#1F2937",
                                          linewidths=0.45, alpha=0.45, zorder=3))

    # Draw focal CXCL12+ fib <-> CXCR4+ imm contact (<=20um) and secreted (20-65um) edges
    con_segs, sec_segs = [], []
    for e in r_bx["edges"]:
        u, v = e["source_node_index"], e["target_node_index"]
        if not (in_zoom[u] and in_zoom[v]):
            continue
        nu, nv = nodes[u], nodes[v]
        eu = nu.get("highlight_expr") or nu.get("highlight_expr_raw_counts") or {}
        ev = nv.get("highlight_expr") or nv.get("highlight_expr_raw_counts") or {}
        is_pair = (
            (nu["cell_type"] == "fibroblast" and eu.get("CXCL12", 0) > 0 and nv["cell_type"] == "immune" and ev.get("CXCR4", 0) > 0)
            or (nv["cell_type"] == "fibroblast" and ev.get("CXCL12", 0) > 0 and nu["cell_type"] == "immune" and eu.get("CXCR4", 0) > 0)
        )
        if not is_pair:
            continue
        seg = [(xs[u] - zx, ys[u] - zy), (xs[v] - zx, ys[v] - zy)]
        if e["edge_class"] == "physical_proximity_proxy_le_20um":
            con_segs.append(seg)
        else:
            sec_segs.append(seg)

    if sec_segs:
        ax_zoom.add_collection(LineCollection(sec_segs, colors="#D97706", linewidths=0.85,
                                              alpha=0.42, linestyles="--", zorder=4))
    if con_segs:
        ax_zoom.add_collection(LineCollection(con_segs, colors="#111111", linewidths=2.0,
                                              alpha=0.95, linestyles="-", zorder=5))
    if cxcr4_stars:
        arr = np.asarray(cxcr4_stars)
        ax_zoom.scatter(arr[:, 0], arr[:, 1], s=55, marker="*", color="#FFD166",
                        edgecolors="#111111", linewidths=0.7, zorder=6)

    # 20 um & 65 um reference circles centered at (0,0)
    ax_zoom.add_patch(mpatches.Circle((0, 0), 65.0, fill=False, edgecolor="#1F2937", ls="--", lw=1.4, zorder=7))
    ax_zoom.add_patch(mpatches.Circle((0, 0), 20.0, fill=False, edgecolor="#B91C1C", ls=":", lw=1.4, zorder=7))
    ax_zoom.plot([-half + 6, -half + 26], [-half + 6, -half + 6], color="#111111", lw=3.0, zorder=8)
    ax_zoom.text(-half + 16, -half + 9, "20 µm", ha="center", va="bottom", fontsize=8.0,
                 fontweight="bold", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85), zorder=8)
    ax_zoom.set_xlim(-half, half)
    ax_zoom.set_ylim(-half, half)
    ax_zoom.set_aspect("equal")
    ax_zoom.set_xlabel("Zoomed x (µm)")
    ax_zoom.set_ylabel("Zoomed y (µm)")
    ax_zoom.set_title("High-Mag Cell + Nucleus Polygons & Proximity Graph\nBreast Xenium V1 (cell_boundaries + nucleus_boundaries)", fontsize=9.3, fontweight="bold", pad=8)
    ax_zoom.set_facecolor("#FAFBFD")

    # --- Helper for Directed Biological Cell-Type Communication Network Graphs (Panels B & C) ---
    node_pos = {
        "Tumour /\nEpithelial": (-0.78, 0.58),
        "CAF /\nFibroblast": (0.78, 0.58),
        "T Cell /\nImmune": (0.0, -0.72),
        "Myeloid": (-0.82, -0.45),
        "Endothelial": (0.82, -0.45),
    }
    node_col = {
        "Tumour /\nEpithelial": "#E05A47",
        "CAF /\nFibroblast": "#4A7FB5",
        "T Cell /\nImmune": "#00A878",
        "Myeloid": "#F0A202",
        "Endothelial": "#8D6E63",
    }

    def _draw_network(ax: plt.Axes, letter: str, title: str, subtitle: str, edges_spec: list[tuple]) -> None:
        panel_label(ax, letter, x=-0.04, y=1.10)
        ax.set_xlim(-1.28, 1.28)
        ax.set_ylim(-1.18, 1.10)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{title}\n{subtitle}", fontsize=9.3, fontweight="bold", pad=8)

        # Draw curved directed arrows first
        for u, v, lbl, col, ls, lw, rad, lx_off, ly_off in edges_spec:
            x1, y1 = node_pos[u]
            x2, y2 = node_pos[v]
            if u == v:
                # Self-loop at bottom of T Cell / Immune
                arc = mpatches.FancyArrowPatch(
                    (x1 - 0.16, y1 - 0.18), (x1 + 0.16, y1 - 0.18),
                    connectionstyle="arc3,rad=1.55",
                    arrowstyle="-|>,head_length=6,head_width=3.5",
                    color=col, linestyle=ls, linewidth=lw, zorder=2,
                )
                ax.add_patch(arc)
                ax.text(x1 + lx_off, y1 - 0.40 + ly_off, lbl, ha="center", va="center",
                        fontsize=7.0, fontweight="bold", color=col,
                        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=col, alpha=0.92, lw=0.7), zorder=5)
            else:
                arr = mpatches.FancyArrowPatch(
                    (x1, y1), (x2, y2),
                    connectionstyle=f"arc3,rad={rad}",
                    shrinkA=30, shrinkB=30,
                    arrowstyle="-|>,head_length=7,head_width=4",
                    color=col, linestyle=ls, linewidth=lw, zorder=2,
                )
                ax.add_patch(arr)
                mx, my = (x1 + x2) / 2.0 + lx_off, (y1 + y2) / 2.0 + ly_off
                ax.text(mx, my, lbl, ha="center", va="center",
                        fontsize=7.0, fontweight="bold", color=col,
                        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=col, alpha=0.94, lw=0.7), zorder=5)

        # Draw cell-type nodes
        for name, (nx, ny) in node_pos.items():
            circ = mpatches.Circle((nx, ny), 0.255, facecolor=node_col[name], edgecolor="#1F2937",
                                   linewidth=1.5, zorder=4)
            ax.add_patch(circ)
            ax.text(nx, ny, name, ha="center", va="center", fontsize=7.6,
                    fontweight="bold", color="white", zorder=6)

    # Panel B: Naive Uncalibrated CCC Network (what standard tools report before H1/H2 controls)
    naive_edges = [
        ("CAF /\nFibroblast", "T Cell /\nImmune", "CXCL12→CXCR4\n(Naive E z=+29.5)", "#1E8449", "-", 2.6, -0.18, 0.26, -0.04),
        ("Tumour /\nEpithelial", "CAF /\nFibroblast", "PTN→SDC4\n(Naive Q=1.86)", "#1E8449", "-", 2.2, 0.22, 0.0, 0.28),
        ("CAF /\nFibroblast", "Myeloid", "CAF→TAM\n(Naive R² +0.019)", "#1E8449", "-", 2.2, 0.14, -0.02, 0.05),
        ("T Cell /\nImmune", "T Cell /\nImmune", "CD86→CTLA4\n(Naive p=0.035)", "#1E8449", "-", 1.9, 0.0, 0.0, 0.0),
        ("Tumour /\nEpithelial", "T Cell /\nImmune", "CD274→PDCD1\n(Reported 'absent')", "#666666", ":", 1.5, 0.20, -0.34, 0.02),
    ]
    _draw_network(
        ax_naive,
        "B",
        "Naive Spatial CCC Network (Uncalibrated)",
        "Conflates abundance, zonation, spillover & sparsity",
        naive_edges,
    )

    # Panel C: Audited H1/H2 Network (0 SUPPORTED after detectability + null + spillover controls)
    audited_edges = [
        ("CAF /\nFibroblast", "T Cell /\nImmune", "CXCL12→CXCR4\nZONATION / ABUNDANCE", "#E67E22", "--", 2.0, -0.18, 0.29, -0.04),
        ("Tumour /\nEpithelial", "CAF /\nFibroblast", "PTN→SDC4\nSPILLOVER / ZONATION", "#8E44AD", "--", 1.9, 0.22, 0.0, 0.28),
        ("CAF /\nFibroblast", "Myeloid", "CAF→TAM\nSPILLOVER (+23%)", "#8E44AD", "--", 1.9, 0.14, -0.02, 0.05),
        ("T Cell /\nImmune", "T Cell /\nImmune", "CD86→CTLA4\nNO SIGNAL / <2× BG", "#7F8C8D", ":", 1.6, 0.0, 0.0, 0.0),
        ("Tumour /\nEpithelial", "T Cell /\nImmune", "CD274→PDCD1 & TGFβ\nNOT_TESTABLE (H1)", "#C0392B", ":", 1.8, 0.20, -0.34, 0.02),
    ]
    _draw_network(
        ax_audit,
        "C",
        "Audited Network After H1 + H2 Controls",
        "0 SUPPORTED causal pathways; H1 floors govern",
        audited_edges,
    )

    handles = [
        mpatches.Patch(facecolor="#F5B7B1", edgecolor="#B03A2E", label="Epithelial cell (inner gray = nucleus)"),
        mpatches.Patch(facecolor="#2874A6", edgecolor="#0B2545", label="CXCL12+ Fibroblast (light = CXCL12−)"),
        mpatches.Patch(facecolor="#148F77", edgecolor="#063B2F", label="CXCR4+ Immune (★)"),
        plt.Line2D([0], [0], color="#111111", lw=2.0, ls="-", label="Contact edge (≤20 µm)"),
        plt.Line2D([0], [0], color="#D97706", lw=1.3, ls="--", label="Secreted-range edge (20–65 µm)"),
        plt.Line2D([0], [0], color="#1E8449", lw=2.2, ls="-", label="Naive uncalibrated call"),
        plt.Line2D([0], [0], color="#E67E22", lw=2.0, ls="--", label="Explained by zonation/abundance"),
        plt.Line2D([0], [0], color="#8E44AD", lw=2.0, ls="--", label="Explained by spillover"),
        plt.Line2D([0], [0], color="#C0392B", lw=1.8, ls=":", label="NOT_TESTABLE (H1 floor)"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.012),
               ncol=5, fontsize=7.8, frameon=True)

    fig.suptitle(
        "Biological Cell-Boundary Graph & Naive vs. Audited Cell–Cell Communication Network",
        fontsize=12.8, fontweight="bold", y=0.965,
    )
    save_fig(fig, "Fig5_Biological_Cell_Network_and_Pathway_Graph")


def main() -> None:
    set_pub_style()
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("All 5 Phase 1 publication figures generated successfully.")


if __name__ == "__main__":
    main()
