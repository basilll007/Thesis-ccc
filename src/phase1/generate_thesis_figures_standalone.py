#!/usr/bin/env python3
"""Generate standalone, reader-friendly publication figures for the Master's thesis.

Design principles (per Human Research Director):
- One clear visual story per standalone image file (300 DPI PNG + vector PDF).
- Plain-English, self-explanatory titles, subtitles, legends, and direct data labels.
- Zero internal task codes (no "H1/H2/E1/E2" jargon in titles).
- High-resolution biological tissue & cell-graph images with true cell/nucleus polygons.
- Breast Xenium (GSE311609 17 patients & 2-FOV) and PDAC CosMx (13 tumors) kept strictly separate.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.patches import Circle, FancyArrowPatch, Polygon
import numpy as np
import pandas as pd

ROOT = Path("/Users/basil/Documents/Thesis-ccc")
OUT_DIR = ROOT / "figures" / "thesis_standalone"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Clean publication rcParams
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 10.5,
    "axes.titlesize": 13,
    "axes.titleweight": "bold",
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "xtick.color": "#222222",
    "ytick.color": "#222222",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe biological & categorical palette
PAL = {
    "tumor": "#D55E00",       # vermilion / coral
    "tcell": "#0072B2",       # deep blue
    "fibroblast": "#009E73",  # bluish green
    "macrophage": "#CC79A7",  # reddish purple
    "other": "#CBD5E1",       # soft neutral gray
    "neutrophil": "#E69F00",  # amber/orange
    "accent": "#B91C1C",      # crimson highlight
    "dark": "#1E293B",        # slate dark
    "muted": "#64748B",       # slate muted
    "light_bg": "#F8FAFC",
}


def save_fig(fig: plt.Figure, stem: str) -> None:
    png = OUT_DIR / f"{stem}.png"
    pdf = OUT_DIR / f"{stem}.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.22)
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    print(f"Saved: {png.name} & {pdf.name}")


def add_header(fig: plt.Figure, title: str, subtitle: str, y_title: float = 0.975, y_sub: float = 0.928) -> None:
    fig.text(0.03, y_title, title, fontsize=14, fontweight="bold", color="#0F172A", ha="left", va="top")
    fig.text(0.03, y_sub, subtitle, fontsize=10.2, color="#475569", ha="left", va="top")


# ---------------------------------------------------------------------------
# 01. Breast Cancer Gene Detection Rates Across 17 Patients (GSE311609)
# ---------------------------------------------------------------------------
def make_01_breast_gene_detection() -> None:
    summary = json.loads((ROOT / "results/phase1_gse311609/e1_gse311609_17patient_summary.json").read_text())
    det = summary["H1_patient_detection"]

    rows = []
    gene_roles = {
        "TGFB1": "TGFB1 (Not on 280-gene panel)",
        "PDCD1": "PDCD1 / PD-1 (T-cell checkpoint)",
        "TIGIT": "TIGIT (T-cell checkpoint)",
        "LAG3": "LAG3 (T-cell checkpoint)",
        "CD274": "CD274 / PD-L1 (Tumor/myeloid ligand)",
        "CTLA4": "CTLA4 (T-cell checkpoint)",
        "FOXP3": "FOXP3 (Regulatory T-cell marker)",
        "MRC1": "MRC1 (Suppressive macrophage)",
        "CD86": "CD86 (Myeloid co-stimulatory ligand)",
        "HAVCR2": "HAVCR2 / TIM-3 (Checkpoint)",
        "CXCR4": "CXCR4 (Immune chemokine receptor)",
        "CXCL12": "CXCL12 (Stromal chemokine ligand)",
    }
    order = ["TGFB1", "PDCD1", "TIGIT", "LAG3", "CD274", "CTLA4", "FOXP3", "MRC1", "CD86", "HAVCR2", "CXCR4", "CXCL12"]
    for g in order:
        d = det[g]
        mm = d["min_median_max_rate"]
        if mm is None:
            rows.append((gene_roles[g], 0.0, 0.0, 0.0, 0, False))
        else:
            rows.append((gene_roles[g], mm[0] * 100, mm[1] * 100, mm[2] * 100, d["n_ge_1pct"], True))

    fig, ax = plt.subplots(figsize=(10.5, 6.6))
    fig.subplots_adjust(left=0.35, right=0.83, top=0.84, bottom=0.12)

    y = np.arange(len(rows))
    ax.axvline(1.0, color="#DC2626", linestyle="--", linewidth=1.3, zorder=1)
    ax.axvline(10.0, color="#0F766E", linestyle=":", linewidth=1.3, zorder=1)
    ax.text(1.08, len(rows) + 0.42, "1% minimum\ndetection floor", color="#DC2626", fontsize=9, fontweight="bold", va="top")
    ax.text(10.6, len(rows) + 0.42, "10% robust\ndetection", color="#0F766E", fontsize=9, fontweight="bold", va="top")

    for i, (label, lo, med, hi, n1, present) in enumerate(rows):
        if not present:
            ax.scatter([0.04], [i], marker="x", s=70, color="#991B1B", linewidths=2.2, zorder=4)
            ax.text(72, i, "Absent (0 / 17 patients)", va="center", ha="left", fontsize=9.2, color="#991B1B", fontweight="bold")
        else:
            col = "#DC2626" if n1 == 0 else ("#D97706" if n1 < 17 else "#0072B2")
            ax.plot([max(lo, 0.02), hi], [i, i], color=col, linewidth=2.6, alpha=0.55, zorder=2)
            ax.scatter([lo, hi], [i, i], color=col, s=26, alpha=0.65, zorder=3)
            ax.scatter([med], [i], color=col, s=78, edgecolor="white", linewidth=1.0, zorder=4)
            ax.text(72, i, f"{med:.2f}% median  ({n1}/17 ≥ 1%)", va="center", ha="left", fontsize=9.2,
                    color=col if n1 < 17 else "#0F172A", fontweight="bold" if n1 == 0 else "normal")

    ax.set_xscale("log")
    ax.set_xlim(0.025, 65)
    ax.set_xticks([0.05, 0.1, 0.5, 1, 5, 10, 50])
    ax.set_xticklabels(["0.05%", "0.1%", "0.5%", "1%", "5%", "10%", "50%"])
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in rows], fontsize=9.8)
    ax.set_xlabel("Percentage of Cells with ≥ 1 Detected Transcript (Log Scale, Min–Median–Max Across 17 Patients)")
    ax.grid(axis="x", alpha=0.22, linestyle="-")
    ax.set_ylim(-0.7, len(rows) + 0.65)

    add_header(
        fig,
        "Most Immune Checkpoint Genes Are Sparsely Detected Across 17 Breast Cancer Patients",
        "Measured across 1,749,131 cells (19 FFPE sections, 10x Xenium 280-gene breast panel, GSE311609). Dots = patient median; bars = patient range.",
    )
    save_fig(fig, "01_Breast_Cancer_Gene_Detection_Across_17_Patients")


# ---------------------------------------------------------------------------
# 02. Testable Tumor-Boundary Neighborhoods: Breast vs. Pancreatic Cancer
# ---------------------------------------------------------------------------
def make_02_testable_neighborhoods() -> None:
    gse = json.loads((ROOT / "results/phase1_gse311609/e1_gse311609_17patient_summary.json").read_text())
    pdac = json.loads((ROOT / "results/phase1_e1/e1_pdac_full_13tumour_summary.json").read_text())

    g65 = gse["by_radius"]["65"]
    g_tot = g65["anchors"]
    g_test = g65["testable"]
    g_des = g65["desert"]
    g_low = g_tot - g_test - g_des

    p65 = pdac["anchor_counts_by_radius"]["65.0"]
    p_tot = p65["anchors"]
    p_test = p65["TESTABLE"]
    p_des = p65["is_immune_desert"]
    p_low = p_tot - p_test - p_des

    cohorts = [
        f"Breast Cancer (10x Xenium)\n17 Patients · {g_tot:,} tumor-edge regions",
        f"Pancreatic Cancer (CosMx SMI)\n13 Tumors · {p_tot:,} tumor-edge regions",
    ]
    desert_pct = np.array([g_des / g_tot * 100, p_des / p_tot * 100])
    low_pct = np.array([g_low / g_tot * 100, p_low / p_tot * 100])
    test_pct = np.array([g_test / g_tot * 100, p_test / p_tot * 100])

    fig, ax = plt.subplots(figsize=(10.5, 4.9))
    fig.subplots_adjust(left=0.30, right=0.95, top=0.77, bottom=0.22)

    y = np.arange(2)
    h = 0.48
    ax.barh(y, desert_pct, height=h, color="#94A3B8", label="Immune Desert (< 5 T cells in 65 µm)")
    ax.barh(y, low_pct, left=desert_pct, height=h, color="#F59E0B", label="Underpowered (5–24 T cells in 65 µm)")
    ax.barh(y, test_pct, left=desert_pct + low_pct, height=h, color="#0072B2", label="Testable (≥ 25 T cells in 65 µm)")

    # Direct clean percentage annotations
    ax.text(desert_pct[0] / 2, 0, f"{desert_pct[0]:.1f}%\nImmune Desert", ha="center", va="center", color="white", fontweight="bold", fontsize=9.8)
    ax.text(desert_pct[0] + low_pct[0] / 2, 0, f"{low_pct[0]:.1f}%\nUnderpowered", ha="center", va="center", color="#1E293B", fontweight="bold", fontsize=9.5)
    ax.annotate(
        f"Testable: {test_pct[0]:.2f}%\n({g_test:,} regions across 16/17 patients)",
        xy=(100 - test_pct[0] / 2, 0.24), xytext=(69, 0.48),
        arrowprops=dict(arrowstyle="->", color="#0072B2", lw=1.4),
        fontsize=9.3, fontweight="bold", color="#0072B2",
    )

    ax.text(desert_pct[1] / 2, 1, f"{desert_pct[1]:.1f}% Immune Desert ({p_des:,} regions)", ha="center", va="center", color="white", fontweight="bold", fontsize=10)
    ax.annotate(
        f"Testable: {test_pct[1]:.4f}% ({p_test} regions,\nall in 1 tumor → Not testable across cohort)",
        xy=(99.95, 1.24), xytext=(52, 1.46),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.4),
        fontsize=9.2, fontweight="bold", color="#B91C1C",
    )

    ax.set_yticks(y)
    ax.set_yticklabels(cohorts, fontsize=10, fontweight="bold")
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.45, 1.75)
    ax.set_xlabel("Percentage of 65 µm Tumor-Boundary Neighborhoods (%)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.18), ncol=3, frameon=False, fontsize=9.5)

    add_header(
        fig,
        "Over 90% of Tumor-Edge Neighborhoods Lack Enough T Cells to Test Immune Suppression",
        "Breakdown of 65 µm neighborhoods around tumor-boundary cells in Breast Cancer vs. Pancreatic Cancer (analyzed separately, never pooled).",
        y_title=0.96, y_sub=0.895,
    )
    save_fig(fig, "02_Testable_Neighborhoods_Breast_vs_Pancreatic_Cancer")


# ---------------------------------------------------------------------------
# 03. Standalone Biological Cell Graph: Breast Cancer Patient B5 (548 cells)
# ---------------------------------------------------------------------------
def make_03_breast_patient_b5_cell_graph() -> None:
    roi = json.loads((ROOT / "results/phase1_gse311609/gse311609_roi_biological_graph.json").read_text())
    nodes = roi["nodes"]
    edges = roi["edges"]
    cx, cy = roi["center_um"]

    # Shift coordinates relative to ROI origin so axes read cleanly 0..260 um
    xs = np.array([n["x_um"] for n in nodes])
    ys = np.array([n["y_um"] for n in nodes])
    x0, y0 = xs.min() - 6, ys.min() - 6

    cmap = {
        "tumour": PAL["tumor"],
        "tcell": PAL["tcell"],
        "stromal": PAL["fibroblast"],
        "myeloid": PAL["macrophage"],
        "other": PAL["other"],
    }
    label_map = {
        "tumour": "Tumor epithelial cells",
        "tcell": "T cells",
        "stromal": "Fibroblasts / Stroma",
        "myeloid": "Macrophages / Myeloid",
        "other": "Other tissue cells",
    }

    fig, ax = plt.subplots(figsize=(9.6, 8.6))
    fig.subplots_adjust(left=0.09, right=0.74, top=0.86, bottom=0.09)
    ax.set_facecolor("#FAFBFD")

    # Draw cell polygons and nucleus polygons
    cell_patches, cell_colors = [], []
    nuc_patches = []
    counts = {}
    for n in nodes:
        ct = n["cell_type"]
        counts[ct] = counts.get(ct, 0) + 1
        cb = n.get("cell_boundary")
        if cb and len(cb) >= 3:
            pts = np.asarray(cb, dtype=float) - np.array([x0, y0])
            cell_patches.append(Polygon(pts, closed=True))
            cell_colors.append(cmap.get(ct, PAL["other"]))
        nb = n.get("nucleus_boundary")
        if nb and len(nb) >= 3:
            pts = np.asarray(nb, dtype=float) - np.array([x0, y0])
            nuc_patches.append(Polygon(pts, closed=True))

    ax.add_collection(PatchCollection(cell_patches, facecolors=cell_colors, edgecolors="#334155", linewidths=0.45, alpha=0.58, zorder=2))
    ax.add_collection(PatchCollection(nuc_patches, facecolors="#0F172A", edgecolors="none", alpha=0.22, zorder=3))

    # Draw short-range cell-contact proximity edges (<= 20 um)
    contact_segs = []
    for e in edges:
        if e["distance_um"] <= 20.0:
            i, j = e["source_node_index"], e["target_node_index"]
            contact_segs.append([(xs[i] - x0, ys[i] - y0), (xs[j] - x0, ys[j] - y0)])
    if contact_segs:
        ax.add_collection(LineCollection(contact_segs, colors="#1E293B", linewidths=0.55, alpha=0.35, zorder=4))

    # Highlight focal tumor-edge anchor cell & 65 um neighborhood ring
    ax.add_patch(Circle((cx - x0, cy - y0), radius=65.0, facecolor="none", edgecolor="#111827", linestyle="--", linewidth=2.0, zorder=6))
    ax.scatter([cx - x0], [cy - y0], s=140, marker="*", color="#FACC15", edgecolor="#111827", linewidth=1.2, zorder=7)
    ax.annotate(
        f"Focal tumor-edge cell\n65 µm neighborhood\n({roi['anchor_n_T']} T cells inside ring)",
        xy=(cx - x0 + 46, cy - y0 + 46), xytext=(cx - x0 + 62, cy - y0 + 78),
        arrowprops=dict(arrowstyle="->", color="#111827", lw=1.3),
        fontsize=9.2, fontweight="bold", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#94A3B8", alpha=0.95),
        zorder=8,
    )

    # Crisp 50 um scale bar
    xmax = float((xs - x0).max()) + 6
    ymax = float((ys - y0).max()) + 6
    sb_x = xmax - 62
    sb_y = 14
    ax.plot([sb_x, sb_x + 50], [sb_y, sb_y], color="#0F172A", linewidth=3.5, zorder=9)
    ax.text(sb_x + 25, sb_y + 4.5, "50 µm", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85), zorder=9)

    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.set_aspect("equal")
    ax.set_xlabel("Tissue X Position (µm)")
    ax.set_ylabel("Tissue Y Position (µm)")

    # Legend outside right
    handles = [
        mpatches.Patch(facecolor=cmap[k], edgecolor="#334155", alpha=0.75, label=f"{label_map[k]} (n={counts.get(k,0)})")
        for k in ("tumour", "tcell", "stromal", "myeloid", "other")
    ]
    handles.append(plt.Line2D([0], [0], color="#1E293B", lw=1.2, alpha=0.6, label=f"Cell contact link ≤ 20 µm (n={len(contact_segs):,})"))
    handles.append(plt.Line2D([0], [0], color="#111827", lw=2.0, ls="--", label="65 µm analysis neighborhood"))
    handles.append(plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#FACC15", markeredgecolor="#111827", markersize=12, label="Focal tumor-edge anchor"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=9.2)

    add_header(
        fig,
        "Real Breast Tumor Tissue Architecture and Cell Proximity Graph (Patient B5)",
        "True segmented cell membranes and dark nuclei for 548 cells (260 × 260 µm region, 10x Xenium GSE311609). Lines show physical proximity only.",
        y_title=0.97, y_sub=0.925,
    )
    save_fig(fig, "03_Breast_Tumor_Cell_Graph_Patient_B5")


# ---------------------------------------------------------------------------
# 04. Single-Cell High-Mag CXCL12/CXCR4 Signaling Map (True Cell Polygons)
# ---------------------------------------------------------------------------
def make_04_breast_cxcl12_cxcr4_polygons() -> None:
    roi = json.loads((ROOT / "results/phase1_gse311609/gse311609_roi_biological_graph.json").read_text())
    nodes_all = roi["nodes"]
    edges_all = roi["edges"]
    cx, cy = roi["center_um"]

    # High-magnification 170 x 170 um crop centered on CXCL12+ stromal fibroblasts near CXCR4+ immune cells
    stromal_c12 = [n for n in nodes_all if n["cell_type"] == "stromal" and n.get("highlight_expr", {}).get("CXCL12", 0) > 0]
    if stromal_c12:
        cx = float(np.median([n["x_um"] for n in stromal_c12]))
        cy = float(np.median([n["y_um"] for n in stromal_c12]))
    half = 85.0
    keep_idx = [i for i, n in enumerate(nodes_all)
                if abs(n["x_um"] - cx) <= half and abs(n["y_um"] - cy) <= half]
    old_to_new = {old: new for new, old in enumerate(keep_idx)}
    nodes = [nodes_all[i] for i in keep_idx]

    xs = np.array([n["x_um"] for n in nodes])
    ys = np.array([n["y_um"] for n in nodes])
    x0, y0 = xs.min() - 4, ys.min() - 4

    fig, ax = plt.subplots(figsize=(9.8, 8.4))
    fig.subplots_adjust(left=0.09, right=0.72, top=0.86, bottom=0.09)
    ax.set_facecolor("#FAFBFD")

    bg_cells, bg_nucs = [], []
    cxcl12_cells, cxcr4_cells = [], []
    n_cxcl12 = n_cxcr4 = 0

    for n in nodes:
        expr = n.get("highlight_expr", {})
        ct = n["cell_type"]
        c12 = float(expr.get("CXCL12", 0))
        c4 = float(expr.get("CXCR4", 0))
        cb = n.get("cell_boundary")
        nb = n.get("nucleus_boundary")
        if nb and len(nb) >= 3:
            bg_nucs.append(Polygon(np.asarray(nb, float) - np.array([x0, y0]), closed=True))
        if cb and len(cb) >= 3:
            poly = Polygon(np.asarray(cb, float) - np.array([x0, y0]), closed=True)
            if ct == "stromal" and c12 > 0:
                cxcl12_cells.append(poly)
                n_cxcl12 += 1
            elif ct in ("tcell", "myeloid") and c4 > 0:
                cxcr4_cells.append(poly)
                n_cxcr4 += 1
            else:
                bg_cells.append(poly)

    ax.add_collection(PatchCollection(bg_cells, facecolors="#E2E8F0", edgecolors="#94A3B8", linewidths=0.55, alpha=0.65, zorder=1))
    ax.add_collection(PatchCollection(cxcl12_cells, facecolors="#F59E0B", edgecolors="#92400E", linewidths=1.05, alpha=0.88, zorder=3))
    ax.add_collection(PatchCollection(cxcr4_cells, facecolors="#7C3AED", edgecolors="#4C1D95", linewidths=1.05, alpha=0.88, zorder=4))
    ax.add_collection(PatchCollection(bg_nucs, facecolors="#0F172A", edgecolors="none", alpha=0.22, zorder=6))

    # Draw stromal CXCL12+ -> immune CXCR4+ proximity links (<=20 um contact vs 20-40 um close paracrine)
    contact_lr, paracrine_lr = [], []
    for e in edges_all:
        s_old, t_old = e["source_node_index"], e["target_node_index"]
        if s_old not in old_to_new or t_old not in old_to_new:
            continue
        i, j = old_to_new[s_old], old_to_new[t_old]
        ni, nj = nodes[i], nodes[j]
        def is_sender(n):
            return n["cell_type"] == "stromal" and n.get("highlight_expr", {}).get("CXCL12", 0) > 0
        def is_recv(n):
            return n["cell_type"] in ("tcell", "myeloid") and n.get("highlight_expr", {}).get("CXCR4", 0) > 0
        if not ((is_sender(ni) and is_recv(nj)) or (is_sender(nj) and is_recv(ni))):
            continue
        seg = [(xs[i] - x0, ys[i] - y0), (xs[j] - x0, ys[j] - y0)]
        d = float(e["distance_um"])
        if d <= 20.0:
            contact_lr.append(seg)
        elif d <= 40.0:
            paracrine_lr.append(seg)

    if paracrine_lr:
        ax.add_collection(LineCollection(paracrine_lr, colors="#7C3AED", linewidths=0.85, alpha=0.32, linestyles="--", zorder=7))
    if contact_lr:
        ax.add_collection(LineCollection(contact_lr, colors="#DC2626", linewidths=1.8, alpha=0.92, zorder=8))

    xmax = float((xs - x0).max()) + 6
    ymax = float((ys - y0).max()) + 6
    sb_x = xmax - 34
    sb_y = 8
    ax.plot([sb_x, sb_x + 25], [sb_y, sb_y], color="#0F172A", linewidth=3.5, zorder=9)
    ax.text(sb_x + 12.5, sb_y + 2.5, "25 µm", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85), zorder=9)

    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.set_aspect("equal")
    ax.set_xlabel("Tissue X Position (µm)")
    ax.set_ylabel("Tissue Y Position (µm)")

    handles = [
        mpatches.Patch(facecolor="#F59E0B", edgecolor="#92400E", label=f"CXCL12+ fibroblasts (n={n_cxcl12})"),
        mpatches.Patch(facecolor="#7C3AED", edgecolor="#4C1D95", label=f"CXCR4+ T / myeloid cells (n={n_cxcr4})"),
        mpatches.Patch(facecolor="#E2E8F0", edgecolor="#94A3B8", label="Other cells (tumor / non-expressing)"),
        plt.Line2D([0], [0], color="#DC2626", lw=2.0, label=f"Direct contact ≤ 20 µm (n={len(contact_lr)})"),
        plt.Line2D([0], [0], color="#7C3AED", lw=1.2, ls="--", label=f"Close range 20–40 µm (n={len(paracrine_lr)})"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=9.2)
    fig.text(0.74, 0.30, "Important Caveat:\nColored polygons show\ndetected mRNA transcripts.\nSpatial proximity alone does\nnot confirm protein binding\nor active pathway signaling.\n(Across 17 patients, this\naxis is explained by cell\nabundance alone.)",
             fontsize=8.6, color="#334155", bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8FAFC", edgecolor="#CBD5E1"))

    add_header(
        fig,
        "High-Magnification Single-Cell View of CXCL12+ Fibroblasts and CXCR4+ Immune Cells",
        "Zoomed 170 × 170 µm region from Breast Cancer Patient B5 (10x Xenium) showing true segmented cell outlines, dark nuclei, and proximity links.",
        y_title=0.97, y_sub=0.925,
    )
    save_fig(fig, "04_Breast_SingleCell_CXCL12_CXCR4_Proximity_Map")


# ---------------------------------------------------------------------------
# 05 & 06. Standalone PDAC Biological Cell Graphs (Excluded vs. Infiltrated)
# ---------------------------------------------------------------------------
def _make_pdac_roi_graph(roi_name: str, stem: str, title: str, subtitle: str) -> None:
    roi_all = json.loads((ROOT / "results/phase1_e2/e2_roi_biological_graphs.json").read_text())["rois"]
    roi = next(r for r in roi_all if r["roi_name"] == roi_name)
    nodes = roi["nodes"]
    edges = roi["edges"]

    xs = np.array([n["x_um"] for n in nodes])
    ys = np.array([n["y_um"] for n in nodes])
    x0, y0 = xs.min() - 10, ys.min() - 10

    cmap = {
        "epithelial_ductal_tumor": PAL["tumor"],
        "T_cell": PAL["tcell"],
        "CAF_fibroblast": PAL["fibroblast"],
        "myeloid": PAL["macrophage"],
    }
    lmap = {
        "epithelial_ductal_tumor": "Pancreatic tumor cells",
        "T_cell": "T cells",
        "CAF_fibroblast": "Cancer-associated fibroblasts",
        "myeloid": "Macrophages / Myeloid",
        "other": "Other stromal/tissue cells",
    }

    fig, ax = plt.subplots(figsize=(9.5, 8.2))
    fig.subplots_adjust(left=0.09, right=0.72, top=0.86, bottom=0.09)
    ax.set_facecolor("#FAFBFD")

    bg_edges, immune_edges = [], []
    for e in edges:
        src = e["source_node_index"]
        tgt = e["target_node_index"]
        if float(e.get("distance_um", 999)) > 25.0:
            continue
        seg = [(xs[src] - x0, ys[src] - y0), (xs[tgt] - x0, ys[tgt] - y0)]
        ts, tt = nodes[src]["cell_type"], nodes[tgt]["cell_type"]
        if "T_cell" in (ts, tt):
            immune_edges.append(seg)
        else:
            bg_edges.append(seg)

    if bg_edges:
        ax.add_collection(LineCollection(bg_edges, colors="#CBD5E1", linewidths=0.55, alpha=0.55, zorder=1))
    if immune_edges:
        ax.add_collection(LineCollection(immune_edges, colors="#0072B2", linewidths=1.35, alpha=0.85, zorder=4))

    # Plot cells by type (T cells largest and on top for clear visibility)
    counts = {}
    for key, size, z in [
        ("other", 38, 2),
        ("CAF_fibroblast", 46, 3),
        ("myeloid", 52, 3),
        ("epithelial_ductal_tumor", 58, 3),
        ("T_cell", 95, 5),
    ]:
        idxs = [i for i, n in enumerate(nodes) if (n["cell_type"] == key if key != "other" else n["cell_type"] not in cmap)]
        counts[key] = len(idxs)
        if idxs:
            ax.scatter(
                xs[idxs] - x0, ys[idxs] - y0,
                s=size, c=cmap.get(key, PAL["other"]),
                edgecolors="#0F172A" if key == "T_cell" else "white",
                linewidths=0.9 if key == "T_cell" else 0.4,
                alpha=0.92, zorder=z,
            )

    # Center 65 um circle
    cx = float(np.median(xs - x0))
    cy = float(np.median(ys - y0))
    ax.add_patch(Circle((cx, cy), radius=65.0, facecolor="none", edgecolor="#111827", linestyle="--", linewidth=1.8, zorder=6))
    ax.text(cx, cy + 68, "65 µm reference circle", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", alpha=0.9), zorder=7)

    xmax = float((xs - x0).max()) + 10
    ymax = float((ys - y0).max()) + 10
    sb_x = xmax - 62
    sb_y = 12
    ax.plot([sb_x, sb_x + 50], [sb_y, sb_y], color="#0F172A", linewidth=3.5, zorder=9)
    ax.text(sb_x + 25, sb_y + 4, "50 µm", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color="#0F172A",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85), zorder=9)

    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.set_aspect("equal")
    ax.set_xlabel("Tissue X Position (µm)")
    ax.set_ylabel("Tissue Y Position (µm)")

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=cmap.get(k, PAL["other"]),
                   markeredgecolor="#0F172A" if k == "T_cell" else "white", markersize=9 if k == "T_cell" else 8,
                   label=f"{lmap[k]} (n={counts.get(k,0)})")
        for k in ("epithelial_ductal_tumor", "T_cell", "CAF_fibroblast", "myeloid", "other")
    ]
    handles.append(plt.Line2D([0], [0], color="#0072B2", lw=1.6, label="T-cell neighbor link (≤ 25 µm)"))
    handles.append(plt.Line2D([0], [0], color="#CBD5E1", lw=1.2, label="Tissue cell neighbor link (≤ 25 µm)"))
    handles.append(plt.Line2D([0], [0], color="#111827", lw=1.8, ls="--", label="65 µm analysis neighborhood"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=9.1)

    add_header(fig, title, subtitle, y_title=0.97, y_sub=0.925)
    save_fig(fig, stem)


def make_05_and_06_pdac_graphs() -> None:
    _make_pdac_roi_graph(
        "pdac_immune_excluded_geometry_candidate",
        "05_Pancreatic_Cancer_Excluded_Cell_Graph_U5a",
        "Immune-Excluded Pancreatic Tumor Region (CosMx Sample U5-a)",
        "Spatial cell graph showing dense pancreatic tumor cells surrounded by fibroblasts, with T cells restricted outside the tumor nest.",
    )
    _make_pdac_roi_graph(
        "pdac_tumor_infiltrated_geometry_candidate",
        "06_Pancreatic_Cancer_Infiltrated_Cell_Graph_U5a",
        "Locally Infiltrated Pancreatic Tumor Region (CosMx Sample U5-a)",
        "Matching-scale spatial cell graph from the same pancreatic tumor showing T cells directly contacting malignant cells inside the tumor nest.",
    )


# ---------------------------------------------------------------------------
# 07. Breast 17 Patients: Exclusion vs. Suppression Correlation (Weighting Effect)
# ---------------------------------------------------------------------------
def make_07_breast_exclusion_vs_suppression() -> None:
    s = json.loads((ROOT / "results/phase1_gse311609/e1_gse311609_17patient_summary.json").read_text())
    by_p = s["by_patient"]
    r65 = s["by_radius"]["65"]

    pts = []
    for pid, pdata in by_p.items():
        d = pdata["radii"]["65"]
        if d["primary"] >= 10 and d["E_vs_S_resid"] is not None:
            pts.append((pid, d["primary"], d["E_vs_S"], d["E_vs_S_resid"]))
    pts.sort(key=lambda t: t[3])  # sort by density-adjusted rho

    fig, ax = plt.subplots(figsize=(10.5, 7.8))
    fig.subplots_adjust(left=0.18, right=0.95, top=0.84, bottom=0.20)

    y = np.arange(len(pts))
    ax.axvline(0.0, color="#64748B", linestyle="--", linewidth=1.2, zorder=1)

    # Shaded 95% CI band for equal-patient mean (density-adjusted)
    eq = r65["E_vs_S_resid"]["equal_patient"]
    pl = r65["E_vs_S_resid"]["pooled"]
    ax.axvspan(eq["ci95_low"], eq["ci95_high"], color="#0072B2", alpha=0.12, zorder=0)
    ax.axvline(eq["rho"], color="#0072B2", linewidth=2.0, linestyle="-", zorder=2,
               label=f"Equal-patient mean: ρ = {eq['rho']:+.3f}  (95% CI [{eq['ci95_low']:+.3f}, {eq['ci95_high']:+.3f}])")
    ax.axvline(pl["rho"], color="#D55E00", linewidth=2.0, linestyle=":", zorder=2,
               label=f"Anchor-pooled (dominated by B1 & B9): ρ = {pl['rho']:+.3f}  (95% CI [{pl['ci95_low']:+.3f}, {pl['ci95_high']:+.3f}])")

    for i, (pid, n_anc, rho_raw, rho_res) in enumerate(pts):
        col = "#D55E00" if pid in ("B1", "B9") else "#0072B2"
        ax.plot([0, rho_res], [i, i], color=col, linewidth=2.0, alpha=0.45, zorder=2)
        ax.scatter([rho_res], [i], s=max(45, min(260, n_anc / 85)), color=col, edgecolor="white", linewidth=0.9, zorder=4)
        offset = 0.014 if rho_res >= 0 else -0.014
        ha = "left" if rho_res >= 0 else "right"
        tag = f"  ({n_anc:,} regions)" if pid in ("B1", "B9") else f"  (n={n_anc:,})"
        ax.text(rho_res + offset, i, f"{rho_res:+.2f}{tag}", va="center", ha=ha, fontsize=8.8,
                color="#9A3412" if pid in ("B1", "B9") else "#1E293B",
                fontweight="bold" if pid in ("B1", "B9") else "normal")

    ax.set_yticks(y)
    ax.set_yticklabels([f"Patient {t[0]}" for t in pts], fontsize=9.6)
    ax.set_xlim(-0.56, 0.42)
    ax.set_ylim(-0.85, len(pts) + 1.15)
    ax.set_xlabel("Within-Patient Correlation (Spearman ρ): Immune Exclusion vs. Density-Adjusted Suppression Score")
    ax.text(-0.54, len(pts) + 0.85, "← More infiltrated neighborhoods\n    have higher suppression score", fontsize=9.0, color="#0072B2", va="top", fontweight="bold")
    ax.text(0.40, len(pts) + 0.85, "More excluded neighborhoods →\nhave higher suppression score", fontsize=9.0, color="#9A3412", ha="right", va="top", fontweight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.13), ncol=1, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=9.3)
    ax.grid(axis="x", alpha=0.2)

    add_header(
        fig,
        "Immune Exclusion vs. Immune Suppression Across 16 Breast Cancer Patients (65 µm)",
        "Bubble size reflects each patient's testable neighborhoods (67,891 total). Highlighted orange patients B1 & B9 supply 65% of pooled data.",
        y_title=0.968, y_sub=0.922,
    )
    save_fig(fig, "07_Breast_17Patients_Exclusion_vs_Suppression")


# ---------------------------------------------------------------------------
# 08. Breast 17 Patients: Ligand-Receptor Spatial Control Outcomes (816 tests)
# ---------------------------------------------------------------------------
def make_08_breast_pathway_outcomes() -> None:
    lr = pd.read_csv(ROOT / "results/phase1_gse311609/e2_gse311609_lr_patient_verdicts.csv")
    ct = lr.groupby(["axis", "verdict"]).size().unstack(fill_value=0)

    axes_order = [
        ("PTN-SDC4", "PTN → SDC4\n(Stromal to Tumor)"),
        ("CXCL12-CXCR4", "CXCL12 → CXCR4\n(Stromal to T cell)"),
        ("CD86-CTLA4", "CD86 → CTLA4\n(Myeloid to T cell)"),
        ("CD80-CTLA4", "CD80 → CTLA4\n(Myeloid to T cell)"),
        ("CD274-PDCD1", "CD274 → PDCD1\n(Tumor to T cell)"),
        ("PDCD1LG2-PDCD1", "PDCD1LG2 → PDCD1\n(Myeloid to T cell)"),
    ]
    verdicts = [
        ("SUPPORTED", "Supported after all spatial controls (1 patient only: B12)", "#059669"),
        ("EXPLAINED_BY_ABUNDANCE", "Explained by cell abundance alone", "#F59E0B"),
        ("EXPLAINED_BY_ZONATION", "Explained by broad tissue zonation (200 µm blocks)", "#7C3AED"),
        ("NO_SIGNAL", "No spatial enrichment detected", "#64748B"),
        ("NOT_TESTABLE", "Not testable (too few positive cells / <1% gene floor)", "#CBD5E1"),
    ]

    fig, ax = plt.subplots(figsize=(10.8, 6.2))
    fig.subplots_adjust(left=0.25, right=0.96, top=0.81, bottom=0.24)

    y = np.arange(len(axes_order))[::-1]
    left = np.zeros(len(axes_order))
    for vkey, vlabel, vcol in verdicts:
        vals = np.array([ct.loc[a, vkey] if (a in ct.index and vkey in ct.columns) else 0 for a, _ in axes_order], dtype=float)
        ax.barh(y, vals, left=left, height=0.58, color=vcol, edgecolor="white", linewidth=0.8, label=f"{vlabel}  [total = {int(vals.sum())}]")
        for idx, v in enumerate(vals):
            if v >= 12:
                txt_col = "#1E293B" if vkey in ("NOT_TESTABLE", "EXPLAINED_BY_ABUNDANCE") else "white"
                ax.text(left[idx] + v / 2, y[idx], f"{int(v)}", ha="center", va="center", color=txt_col, fontweight="bold", fontsize=9.5)
        left += vals

    # Highlight the 5 PTN-SDC4 hits explicitly
    ax.annotate(
        "5 supported tests\n(all in Patient B12 only;\n0/16 other patients)",
        xy=(2.5, y[0] + 0.29), xytext=(28, y[0] + 0.42),
        arrowprops=dict(arrowstyle="->", color="#059669", lw=1.4),
        fontsize=9.0, fontweight="bold", color="#047857",
    )

    ax.set_yticks(y)
    ax.set_yticklabels([lbl for _, lbl in axes_order], fontsize=9.8)
    ax.set_xlim(0, 145)
    ax.set_ylim(-0.6, len(axes_order) + 0.15)
    ax.set_xlabel("Number of Tests (17 Breast Cancer Patients × 8 Spatial Distance Scales = 136 Tests per Pathway)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.43, -0.17), ncol=2, frameon=False, fontsize=9.0)

    add_header(
        fig,
        "Why Almost All Candidate Ligand–Receptor Pathways Fail Spatial Controls in Breast Cancer",
        "Outcomes of 816 spatial pathway tests across 17 breast cancer patients (GSE311609). Zero immune-checkpoint or chemokine pathways replicated.",
        y_title=0.965, y_sub=0.912,
    )
    save_fig(fig, "08_Breast_17Patients_Pathway_Control_Outcomes")


# ---------------------------------------------------------------------------
# 09. Standalone Directed Biological Cell Communication Network Comparison
# ---------------------------------------------------------------------------
def make_09_naive_vs_controlled_network() -> None:
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(13.2, 6.1))
    fig.subplots_adjust(left=0.03, right=0.97, top=0.80, bottom=0.08, wspace=0.18)

    coords = {
        "Tumor\nCells": (0.22, 0.74),
        "Fibroblasts\n(CAF / Stroma)": (0.22, 0.23),
        "Macrophages\n(Myeloid)": (0.78, 0.23),
        "T Cells\n(CD8/CD4/Treg)": (0.78, 0.74),
    }
    colors = {
        "Tumor\nCells": PAL["tumor"],
        "Fibroblasts\n(CAF / Stroma)": PAL["fibroblast"],
        "Macrophages\n(Myeloid)": PAL["macrophage"],
        "T Cells\n(CD8/CD4/Treg)": PAL["tcell"],
    }

    def draw_nodes(ax):
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis("off")
        for name, (x, y) in coords.items():
            ax.add_patch(Circle((x, y), 0.132, facecolor=colors[name], edgecolor="#0F172A", linewidth=1.6, alpha=0.92, zorder=4))
            ax.text(x, y, name, ha="center", va="center", color="white", fontweight="bold", fontsize=8.6, zorder=5)

    def draw_edge(ax, src, dst, label, color, ls="-", lw=2.4, rad=0.14, lx_off=0.0, ly_off=0.0):
        x1, y1 = coords[src]
        x2, y2 = coords[dst]
        arr = FancyArrowPatch(
            (x1, y1), (x2, y2),
            connectionstyle=f"arc3,rad={rad}",
            arrowstyle="-|>,head_length=7,head_width=4.5",
            shrinkA=48, shrinkB=48,
            color=color, linestyle=ls, linewidth=lw, zorder=3,
        )
        ax.add_patch(arr)
        mx, my = (x1 + x2) / 2 + lx_off, (y1 + y2) / 2 + ly_off
        ax.text(mx, my, label, ha="center", va="center", fontsize=8.1, fontweight="bold", color=color,
                bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=color, alpha=0.96, lw=0.85), zorder=6)

    # Left: Naive Co-Expression (uncontrolled)
    draw_nodes(axL)
    axL.set_title("Before Spatial Controls (Naive Co-Expression)", fontsize=11.6, fontweight="bold", color="#9A3412", pad=6)
    draw_edge(axL, "Fibroblasts\n(CAF / Stroma)", "T Cells\n(CD8/CD4/Treg)", "CXCL12 → CXCR4\n(appears enriched)", "#D97706", rad=-0.10, ly_off=0.04)
    draw_edge(axL, "Fibroblasts\n(CAF / Stroma)", "Tumor\nCells", "PTN → SDC4\n(appears enriched)", "#D97706", rad=0.0, lx_off=-0.04)
    draw_edge(axL, "Macrophages\n(Myeloid)", "T Cells\n(CD8/CD4/Treg)", "CD86 / CD80 → CTLA4\n(appears enriched)", "#D97706", rad=0.0, lx_off=0.04)
    draw_edge(axL, "Tumor\nCells", "T Cells\n(CD8/CD4/Treg)", "CD274 → PDCD1\n(assumed active)", "#94A3B8", ls="--", lw=1.6, rad=0.08, ly_off=0.08)

    # Right: After Abundance + Tissue-Zonation Controls
    draw_nodes(axR)
    axR.set_title("After Cell-Abundance & Tissue-Zonation Controls", fontsize=11.6, fontweight="bold", color="#0F766E", pad=6)
    draw_edge(axR, "Fibroblasts\n(CAF / Stroma)", "T Cells\n(CD8/CD4/Treg)", "CXCL12 → CXCR4\nExplained by abundance (0/17)", "#64748B", ls=":", lw=1.6, rad=-0.10, lx_off=-0.03, ly_off=0.07)
    draw_edge(axR, "Fibroblasts\n(CAF / Stroma)", "Tumor\nCells", "PTN → SDC4\n1/17 patients only (B12)", "#059669", ls="--", lw=2.0, rad=0.0, lx_off=-0.06, ly_off=-0.03)
    draw_edge(axR, "Macrophages\n(Myeloid)", "T Cells\n(CD8/CD4/Treg)", "CD86 / CD80 → CTLA4\nExplained by abundance (0/17)", "#64748B", ls=":", lw=1.6, rad=0.0, lx_off=0.05, ly_off=-0.04)
    draw_edge(axR, "Tumor\nCells", "T Cells\n(CD8/CD4/Treg)", "CD274 → PDCD1\nNot testable (PDCD1 <1%)", "#DC2626", ls=":", lw=1.6, rad=0.08, ly_off=0.09)

    add_header(
        fig,
        "Naive Cell-Communication Calls Collapse Once Tissue Architecture Is Controlled",
        "Summary of directed cell-type ligand–receptor findings across 17 breast cancer patients (GSE311609) and 13 pancreatic tumors (PDAC CosMx).",
        y_title=0.965, y_sub=0.905,
    )
    save_fig(fig, "09_Naive_vs_Controlled_Cell_Communication_Network")


# ---------------------------------------------------------------------------
# 10. Pancreatic Cancer Protein Audit: Neutrophil Autofluorescence in CD3
# ---------------------------------------------------------------------------
def make_10_pdac_protein_autofluorescence() -> None:
    df = pd.read_csv(ROOT / "results/phase1_e1/e1d_pdac_protein_if_by_section_subtype.csv")
    keep_types = [
        ("Neutrophil", "Neutrophils (autofluorescent)"),
        ("CD8+ T", "CD8+ T cells"),
        ("Treg", "Regulatory T cells (Treg)"),
        ("CD4+ T", "CD4+ T cells"),
        ("Natural killer", "Natural Killer cells"),
        ("Malignant", "Pancreatic tumor cells"),
        ("Macrophage", "Macrophages"),
        ("CAF", "Fibroblasts (CAF)"),
    ]
    # Normalize each section's subtype median CD3 to that section's CD8+ T median (=1.0) so slides on different exposure scales compare cleanly
    cd8_ref = df[df["subtype"] == "CD8+ T"].set_index("section")["median_Mean.CD3"]
    sub = df[df["subtype"].isin([k for k, _ in keep_types])].copy()
    sub["rel_cd3"] = sub.apply(lambda r: r["median_Mean.CD3"] / cd8_ref.get(r["section"], np.nan), axis=1)

    stats_rows = []
    for k, lbl in keep_types:
        vals = sub.loc[sub["subtype"] == k, "rel_cd3"].dropna().to_numpy()
        stats_rows.append((lbl, k, float(np.median(vals)), float(np.percentile(vals, 25)), float(np.percentile(vals, 75)), vals))
    stats_rows.sort(key=lambda t: t[2])

    fig, ax = plt.subplots(figsize=(10.4, 6.0))
    fig.subplots_adjust(left=0.29, right=0.94, top=0.83, bottom=0.14)

    ax.axvline(1.0, color="#0072B2", linestyle="--", linewidth=1.4, zorder=1)
    ax.text(1.06, -0.58, "CD8+ T-cell baseline (1.0×)", color="#0072B2", fontsize=9.1, fontweight="bold", va="bottom")

    y = np.arange(len(stats_rows))
    for i, (lbl, k, med, q25, q75, vals) in enumerate(stats_rows):
        col = "#DC2626" if k == "Neutrophil" else ("#0072B2" if k in ("CD8+ T", "Treg", "CD4+ T") else "#64748B")
        ax.plot([q25, q75], [i, i], color=col, linewidth=4.0, alpha=0.45, zorder=2)
        ax.scatter(vals, np.full_like(vals, i) + np.linspace(-0.14, 0.14, len(vals)), s=24, color=col, alpha=0.55, zorder=3)
        ax.scatter([med], [i], s=95, color=col, edgecolor="white", linewidth=1.1, zorder=4)
        x_txt = max(float(np.max(vals)), q75) * 1.12 if k == "Neutrophil" else max(q75, med) * 1.15
        ax.text(x_txt, i, f"{med:.2f}× median", va="center", ha="left", fontsize=9.3,
                color=col if k == "Neutrophil" else "#1E293B", fontweight="bold" if k == "Neutrophil" else "normal")

    ax.set_xscale("log")
    ax.set_xlim(0.35, 48)
    ax.set_ylim(-0.75, len(stats_rows) - 0.35)
    ax.set_xticks([0.5, 1, 2, 5, 10, 20])
    ax.set_xticklabels(["0.5×", "1×", "2×", "5×", "10×", "20×"])
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in stats_rows], fontsize=9.8)
    ax.set_xlabel("CD3 Protein Fluorescence Intensity Relative to CD8+ T Cells in the Same Slide (Log Scale)")
    ax.grid(axis="x", alpha=0.22)

    fig.text(0.58, 0.41, "Control Check (Same Slides):\n• PanCK protein in Tumor vs Non-Tumor:\n  13.97× median (3.6×–40.4×, 16/16 slides)\n• Annotated T cells with CD3 RNA > 0:\n  73.9% vs 26.9% in non-T cells (2.7×)\n→ T-cell RNA labels are sound; CD3\n  protein channel is autofluorescent.",
             fontsize=8.8, color="#1E293B", bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8FAFC", edgecolor="#94A3B8"))

    add_header(
        fig,
        "Why CD3 Protein Staining Fails in Pancreatic Cancer Slides: Neutrophil Autofluorescence",
        "Per-slide median CD3 immunofluorescence across 16 pancreatic cancer sections (717,493 CosMx cells). Neutrophils outshine T cells in 14/16 slides.",
        y_title=0.965, y_sub=0.912,
    )
    save_fig(fig, "10_Pancreatic_Cancer_CD3_Autofluorescence_Audit")


# ---------------------------------------------------------------------------
# 11. Pancreatic Cancer Paired-Tumor Slide-Arm Batch Effect (-a vs -b)
# ---------------------------------------------------------------------------
def make_11_pdac_slide_batch_effect() -> None:
    s = json.loads((ROOT / "results/phase1_e1/e1d_pdac_protein_if_summary.json").read_text())
    per_sec = pd.DataFrame(s["per_section"])

    # Paired tumors: 011 (U4-a vs U4-b), 2762 (T4-a vs T4-b), and negative control 2626 (U6-a_1 vs U6-a_2)
    pairs = [
        ("Tumor 011\n(Cross-Arm Pair)", "U4-a", "U4-b", "a-arm", "b-arm"),
        ("Tumor 2762\n(Cross-Arm Pair)", "T4-a", "T4-b", "a-arm", "b-arm"),
        ("Tumor 2626\n(Same-Arm Control)", "U6-a_1", "U6-a_2", "a-arm (Rep 1)", "a-arm (Rep 2)"),
    ]
    sec_idx = per_sec.set_index("section")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 5.2))
    fig.subplots_adjust(left=0.08, right=0.96, top=0.78, bottom=0.20, wspace=0.28)

    x = np.arange(len(pairs))
    w = 0.34

    a1 = [float(sec_idx.loc[p[1], "median_area_um2"]) for p in pairs]
    b1 = [float(sec_idx.loc[p[2], "median_area_um2"]) for p in pairs]
    ax1.bar(x - w / 2, a1, width=w, color="#0072B2", label="First slide (-a arm)")
    ax1.bar(x + w / 2, b1, width=w, color="#E69F00", label="Second slide (-b arm, or -a replicate)")
    for i, (v1, v2) in enumerate(zip(a1, b1)):
        ax1.text(i - w / 2, v1 + 3, f"{v1:.0f}", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#0072B2")
        ax1.text(i + w / 2, v2 + 3, f"{v2:.0f}", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#B45309")
        ratio = v1 / v2
        ax1.text(i, max(v1, v2) + 16, f"{ratio:.2f}×", ha="center", va="bottom", fontsize=9.8, fontweight="bold",
                 color="#DC2626" if i < 2 else "#059669")
    ax1.set_xticks(x)
    ax1.set_xticklabels([p[0] for p in pairs], fontsize=9.5)
    ax1.set_ylabel("Median Segmented Cell Area (µm²)")
    ax1.set_title("Segmented Cell Size Shifts ~1.7× Across Slide Arms", fontsize=11.2, fontweight="bold")
    ax1.set_ylim(0, 185)
    ax1.grid(axis="y", alpha=0.2)

    t1 = [float(sec_idx.loc[p[1], "n_T_annotated"] / sec_idx.loc[p[1], "n_cells"] * 100) for p in pairs]
    t2 = [float(sec_idx.loc[p[2], "n_T_annotated"] / sec_idx.loc[p[2], "n_cells"] * 100) for p in pairs]
    ax2.bar(x - w / 2, t1, width=w, color="#0072B2", label="First slide (-a arm)")
    ax2.bar(x + w / 2, t2, width=w, color="#E69F00", label="Second slide (-b arm, or -a replicate)")
    for i, (v1, v2) in enumerate(zip(t1, t2)):
        ax2.text(i - w / 2, v1 + 0.15, f"{v1:.2f}%", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#0072B2")
        ax2.text(i + w / 2, v2 + 0.15, f"{v2:.2f}%", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#B45309")
        ratio = v1 / v2
        ax2.text(i, max(v1, v2) + 0.65, f"{ratio:.2f}×", ha="center", va="bottom", fontsize=9.8, fontweight="bold",
                 color="#DC2626" if ratio > 1.5 else "#059669")
    ax2.set_xticks(x)
    ax2.set_xticklabels([p[0] for p in pairs], fontsize=9.5)
    ax2.set_ylabel("Annotated T-Cell Fraction (%)")
    ax2.set_title("Annotated T-Cell Abundance Can Shift 2.1× Within One Tumor", fontsize=11.2, fontweight="bold")
    ax2.set_ylim(0, 7.5)
    ax2.grid(axis="y", alpha=0.2)

    ax1.legend(loc="upper center", bbox_to_anchor=(1.12, -0.17), ncol=2, frameon=False, fontsize=9.5)

    add_header(
        fig,
        "Slide-Arm Technical Batch Effects Within Identical Pancreatic Tumors (-a vs. -b Slides)",
        "Same-patient paired comparisons isolate technical slide differences (1.65×–1.72× cell area) while same-arm replicates match (0.98×).",
        y_title=0.965, y_sub=0.905,
    )
    save_fig(fig, "11_Pancreatic_Cancer_Slide_Arm_Batch_Effect")


def main() -> None:
    make_01_breast_gene_detection()
    make_02_testable_neighborhoods()
    make_03_breast_patient_b5_cell_graph()
    make_04_breast_cxcl12_cxcr4_polygons()
    make_05_and_06_pdac_graphs()
    make_07_breast_exclusion_vs_suppression()
    make_08_breast_pathway_outcomes()
    make_09_naive_vs_controlled_network()
    make_10_pdac_protein_autofluorescence()
    make_11_pdac_slide_batch_effect()
    print(f"\nAll 11 standalone figures written to {OUT_DIR}")


if __name__ == "__main__":
    main()
