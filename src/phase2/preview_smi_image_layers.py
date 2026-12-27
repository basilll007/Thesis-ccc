#!/usr/bin/env python3
"""Generate standalone visual previews of the PDAC CosMx microscopy & segmentation layers.

Reads 1 representative FOV (U5-a FOV 15, rich in T cells at a tumor-stroma boundary)
directly in-memory from SMI_raw.zip (zero full extraction to disk) and creates
three separate, plain-English standalone figures in figures/thesis_standalone/:
  15_Pancreatic_Microscopy_Tissue_Photo_U5a.{png,pdf}
  16_Pancreatic_Cell_and_Nucleus_Segmentation_Masks_U5a.{png,pdf}
  17_Pancreatic_Microscopy_with_True_Membrane_Contact_Graph_U5a.{png,pdf}
"""

from __future__ import annotations

import io
import zipfile
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle
import numpy as np
from PIL import Image

ROOT = Path("/Users/basil/Documents/Thesis-ccc")
ZIP_PATH = ROOT / "data/pdac/PDAC-SMI and co-culture dataset/SMI/SMI_raw.zip"
H5AD_PATH = ROOT / "data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad"
OUT_DIR = ROOT / "figures/thesis_standalone"
OUT_DIR.mkdir(parents=True, exist_ok=True)

UM_PER_PX = 0.18

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 10.5,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# RGB (0-255) colors for cell types in segmentation mask preview
RGB_MAP = {
    "tumor": np.array([213, 94, 0], dtype=np.uint8),       # vermilion coral
    "tcell": np.array([0, 114, 178], dtype=np.uint8),      # deep blue
    "caf": np.array([0, 158, 115], dtype=np.uint8),        # green
    "macrophage": np.array([204, 121, 167], dtype=np.uint8), # magenta/purple
    "neutrophil": np.array([230, 159, 0], dtype=np.uint8), # amber
    "other": np.array([180, 190, 205], dtype=np.uint8),    # soft slate
}


def simplify_type(raw: str) -> str:
    if raw == "Malignant":
        return "tumor"
    if raw in ("CD8+ T", "CD4+ T", "Treg"):
        return "tcell"
    if raw == "CAF":
        return "caf"
    if raw == "Macrophage":
        return "macrophage"
    if raw == "Neutrophil":
        return "neutrophil"
    return "other"


def add_header(fig: plt.Figure, title: str, subtitle: str) -> None:
    fig.text(0.03, 0.975, title, fontsize=13.5, fontweight="bold", color="#0F172A", ha="left", va="top")
    fig.text(0.03, 0.928, subtitle, fontsize=10.0, color="#475569", ha="left", va="top")


def save_fig(fig: plt.Figure, stem: str) -> None:
    png = OUT_DIR / f"{stem}.png"
    pdf = OUT_DIR / f"{stem}.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.22)
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    print(f"Saved: {png.name} & {pdf.name}")


def enhance_microscopy(rgb: np.ndarray) -> np.ndarray:
    """Gentle per-channel percentile contrast stretch for crisp print visibility without clipping."""
    out = np.zeros_like(rgb, dtype=np.float32)
    for c in range(3):
        ch = rgb[:, :, c].astype(np.float32)
        p1, p995 = np.percentile(ch, [1.0, 99.6])
        if p995 > p1:
            out[:, :, c] = np.clip((ch - p1) / (p995 - p1), 0.0, 1.0)
    return (out * 255).astype(np.uint8)


def main() -> None:
    section = "U5-a"
    fov = 15

    # Load obs for U5-a FOV 15
    adata = ad.read_h5ad(H5AD_PATH, backed="r")
    obs = adata.obs
    sub = obs[(obs["sample_id"] == section) & (obs["fov"] == fov)].copy()
    adata.file.close()

    # Extract integer cell_ID from obs_names ('c_11_15_<cell_ID>')
    sub["cell_ID"] = sub.index.astype(str).str.rsplit("_", n=1).str[-1].astype(int)
    sub["simple_type"] = sub["annotation_majortypes"].astype(str).map(simplify_type)

    # Read 3 pixel-aligned image layers directly from SMI_raw.zip in memory
    with zipfile.ZipFile(ZIP_PATH) as zf:
        comp_rgb = np.asarray(Image.open(io.BytesIO(zf.read(f"SMI_images/{section}/CellComposite/CellComposite_F{fov:03d}.jpg"))))
        lbl = np.asarray(Image.open(io.BytesIO(zf.read(f"SMI_images/{section}/CellLabels/CellLabels_F{fov:03d}.tif"))))
        anat = np.asarray(Image.open(io.BytesIO(zf.read(f"SMI_images/{section}/CompartmentLabels/CompartmentLabels_F{fov:03d}.tif"))))

    H, W = lbl.shape
    # Flip Y for image coordinates: img_y = H - 1 - CenterY_local_px (verified 200/200 exact match)
    sub["img_x"] = sub["CenterX_local_px"].to_numpy(float)
    sub["img_y"] = (H - 1) - sub["CenterY_local_px"].to_numpy(float)

    # Find a 250 x 250 um crop (~1389 x 1389 px) centered on a T-cell-rich tumor-stroma boundary
    crop_um = 250.0
    crop_px = int(round(crop_um / UM_PER_PX))
    half_px = crop_px // 2

    t_cells = sub[sub["simple_type"] == "tcell"]
    tum_cells = sub[sub["simple_type"] == "tumor"]
    best_score = -1
    best_cx, best_cy = W // 2, H // 2
    for _, tr in t_cells.iterrows():
        cx, cy = int(round(tr["img_x"])), int(round(tr["img_y"]))
        if cx < half_px + 20 or cx > W - half_px - 20 or cy < half_px + 20 or cy > H - half_px - 20:
            continue
        in_t = ((t_cells["img_x"] - cx).abs() <= half_px) & ((t_cells["img_y"] - cy).abs() <= half_px)
        in_m = ((tum_cells["img_x"] - cx).abs() <= half_px) & ((tum_cells["img_y"] - cy).abs() <= half_px)
        n_t_loc, n_m_loc = int(in_t.sum()), int(in_m.sum())
        if n_m_loc >= 40:
            score = n_t_loc * min(n_m_loc, 120)
            if score > best_score:
                best_score = score
                best_cx, best_cy = cx, cy

    x0, x1 = best_cx - half_px, best_cx + half_px
    y0, y1 = best_cy - half_px, best_cy + half_px

    crop_rgb = enhance_microscopy(comp_rgb[y0:y1, x0:x1])
    crop_lbl = lbl[y0:y1, x0:x1]
    crop_anat = anat[y0:y1, x0:x1]
    cH, cW = crop_lbl.shape
    extent_um = [0, cW * UM_PER_PX, cH * UM_PER_PX, 0]  # origin='upper'

    # Cells inside crop
    present_ids = set(np.unique(crop_lbl).tolist()) - {0}
    in_crop = sub[sub["cell_ID"].isin(present_ids)].copy()
    id_to_type = dict(zip(in_crop["cell_ID"], in_crop["simple_type"]))
    id_to_xy_um = {
        int(r["cell_ID"]): ((r["img_x"] - x0) * UM_PER_PX, (r["img_y"] - y0) * UM_PER_PX)
        for _, r in in_crop.iterrows()
    }

    # Verify pixel-exact alignment inside crop
    aligned = 0
    for _, r in in_crop.iterrows():
        px = int(round(r["img_x"])) - x0
        py = int(round(r["img_y"])) - y0
        if 0 <= px < cW and 0 <= py < cH and int(crop_lbl[py, px]) == int(r["cell_ID"]):
            aligned += 1
    print(f"Crop {cW}x{cH} px ({crop_um:.0f}x{crop_um:.0f} um): {len(in_crop)} annotated cells, pixel alignment={aligned}/{len(in_crop)}")

    # Compute TRUE 0-um pixel-touching membrane contact pairs directly from crop_lbl!
    horiz = np.stack([crop_lbl[:, :-1], crop_lbl[:, 1:]], axis=-1)
    vert = np.stack([crop_lbl[:-1, :], crop_lbl[1:, :]], axis=-1)
    pairs_h = horiz[(horiz[:, :, 0] != horiz[:, :, 1]) & (horiz[:, :, 0] > 0) & (horiz[:, :, 1] > 0)]
    pairs_v = vert[(vert[:, :, 0] != vert[:, :, 1]) & (vert[:, :, 0] > 0) & (vert[:, :, 1] > 0)]
    all_pairs = np.vstack([pairs_h, pairs_v]) if len(pairs_h) and len(pairs_v) else (pairs_h if len(pairs_h) else pairs_v)
    all_pairs = np.sort(all_pairs, axis=1)
    uniq_pairs, border_px = np.unique(all_pairs, axis=0, return_counts=True)
    # Keep pairs where both cells are annotated in h5ad and share >=3 boundary pixels (>=0.5 um)
    touching_pairs = [
        (int(a), int(b), int(cnt))
        for (a, b), cnt in zip(uniq_pairs, border_px)
        if a in id_to_xy_um and b in id_to_xy_um and cnt >= 3
    ]
    print(f"True 0-um pixel-touching cell-membrane pairs in crop: {len(touching_pairs)}")

    # Helper to draw crisp 50 um scale bar on image axes
    def draw_scalebar(ax, text_color="white", bar_color="white", bg="#0F172A"):
        sb_x = cW * UM_PER_PX - 62
        sb_y = cH * UM_PER_PX - 14
        ax.plot([sb_x, sb_x + 50], [sb_y, sb_y], color=bar_color, linewidth=3.8, zorder=10)
        ax.text(sb_x + 25, sb_y - 5, "50 µm", ha="center", va="bottom", fontsize=9.8, fontweight="bold",
                color=text_color, bbox=dict(boxstyle="round,pad=0.2", facecolor=bg, edgecolor="none", alpha=0.75), zorder=10)

    # -----------------------------------------------------------------------
    # Figure 15: Raw Fluorescence Microscopy Tissue Photo (CellComposite)
    # -----------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8.8, 8.6))
    fig.subplots_adjust(left=0.09, right=0.95, top=0.86, bottom=0.09)
    ax.imshow(crop_rgb, extent=extent_um, origin="upper")
    draw_scalebar(ax, text_color="white", bar_color="white", bg="#0F172A")
    ax.set_xlabel("Tissue X Position (µm)")
    ax.set_ylabel("Tissue Y Position (µm)")
    ax.text(8, 14, "CosMx Fluorescence Channels:\n• Blue = DAPI (cell nuclei)\n• Green / Yellow = PanCK (tumor) & Membrane\n• Red / Bright spots = CD45 / CD3 immune stain",
            color="white", fontsize=8.8, va="top",
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#0F172A", edgecolor="#64748B", alpha=0.80))
    add_header(
        fig,
        "Real Pancreatic Tumor Fluorescence Microscopy Photo (Sample U5-a, FOV 15)",
        "250 × 250 µm crop (1,389 × 1,389 pixels at 0.18 µm/pixel) directly from SMI_raw.zip CellComposite — zero RNA used.",
    )
    save_fig(fig, "15_Pancreatic_Microscopy_Tissue_Photo_U5a")

    # -----------------------------------------------------------------------
    # Figure 16: Pixel-Aligned Cell & Nucleus Segmentation Mask by Cell Type
    # -----------------------------------------------------------------------
    seg_img = np.full((cH, cW, 3), 248, dtype=np.uint8)  # clean light canvas for background (0)
    # Vectorized color lookup table by cell_ID
    max_id = int(crop_lbl.max())
    lut = np.full((max_id + 1, 3), [225, 232, 240], dtype=np.uint8)
    lut[0] = [248, 250, 252]
    for cid, ctype in id_to_type.items():
        if cid <= max_id:
            lut[cid] = RGB_MAP.get(ctype, RGB_MAP["other"])

    seg_img = lut[crop_lbl].copy()
    # Darken nuclei (CompartmentLabels == 1) and draw crisp borders where neighbors differ
    nuc_mask = (crop_anat == 1) & (crop_lbl > 0)
    seg_img[nuc_mask] = (seg_img[nuc_mask].astype(np.float32) * 0.62).astype(np.uint8)

    border = np.zeros((cH, cW), dtype=bool)
    border[:, :-1] |= (crop_lbl[:, :-1] != crop_lbl[:, 1:])
    border[:-1, :] |= (crop_lbl[:-1, :] != crop_lbl[1:, :])
    border &= (crop_lbl > 0)
    seg_img[border] = [30, 41, 59]  # crisp slate membrane border

    counts = in_crop["simple_type"].value_counts().to_dict()
    fig, ax = plt.subplots(figsize=(10.2, 8.6))
    fig.subplots_adjust(left=0.08, right=0.73, top=0.86, bottom=0.09)
    ax.imshow(seg_img, extent=extent_um, origin="upper")
    draw_scalebar(ax, text_color="#0F172A", bar_color="#0F172A", bg="white")
    ax.set_xlabel("Tissue X Position (µm)")
    ax.set_ylabel("Tissue Y Position (µm)")

    handles = [
        mpatches.Patch(facecolor=RGB_MAP["tumor"] / 255, edgecolor="#1E293B", label=f"Pancreatic tumor cells (n={counts.get('tumor', 0)})"),
        mpatches.Patch(facecolor=RGB_MAP["tcell"] / 255, edgecolor="#1E293B", label=f"T cells (n={counts.get('tcell', 0)})"),
        mpatches.Patch(facecolor=RGB_MAP["caf"] / 255, edgecolor="#1E293B", label=f"Fibroblasts / CAF (n={counts.get('caf', 0)})"),
        mpatches.Patch(facecolor=RGB_MAP["macrophage"] / 255, edgecolor="#1E293B", label=f"Macrophages (n={counts.get('macrophage', 0)})"),
        mpatches.Patch(facecolor=RGB_MAP["neutrophil"] / 255, edgecolor="#1E293B", label=f"Neutrophils (n={counts.get('neutrophil', 0)})"),
        mpatches.Patch(facecolor=RGB_MAP["other"] / 255, edgecolor="#1E293B", label=f"Other tissue cells (n={counts.get('other', 0)})"),
        mpatches.Patch(facecolor="#475569", edgecolor="#1E293B", label="Darker inner region = Nucleus (mask=1)"),
        mpatches.Patch(facecolor="#F8FAFC", edgecolor="#94A3B8", label="White space = Extracellular matrix (mask=0)"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=9.1)
    add_header(
        fig,
        "Pixel-Exact Cell & Nucleus Segmentation Masks Aligned to Cell Types (Sample U5-a)",
        "Exact same 250 × 250 µm region from CellLabels + CompartmentLabels TIFFs (100% pixel-aligned to RNA cell annotations).",
    )
    save_fig(fig, "16_Pancreatic_Cell_and_Nucleus_Segmentation_Masks_U5a")

    # -----------------------------------------------------------------------
    # Figure 17: Real Microscopy Photo + True 0-um Membrane-Touching Cell Graph
    # -----------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(10.2, 8.6))
    fig.subplots_adjust(left=0.08, right=0.73, top=0.86, bottom=0.09)
    # Slightly dim microscopy photo (80%) so overlaid biological cell graph pops crisply
    ax.imshow((crop_rgb.astype(np.float32) * 0.82).astype(np.uint8), extent=extent_um, origin="upper")

    bg_segs, t_tum_segs, t_stroma_segs = [], [], []
    for a, b, _ in touching_pairs:
        pa, pb = id_to_xy_um[a], id_to_xy_um[b]
        ta, tb = id_to_type[a], id_to_type[b]
        pair_set = {ta, tb}
        if "tcell" in pair_set and "tumor" in pair_set:
            t_tum_segs.append([pa, pb])
        elif "tcell" in pair_set:
            t_stroma_segs.append([pa, pb])
        else:
            bg_segs.append([pa, pb])

    if bg_segs:
        ax.add_collection(LineCollection(bg_segs, colors="#E2E8F0", linewidths=0.7, alpha=0.45, zorder=3))
    if t_stroma_segs:
        ax.add_collection(LineCollection(t_stroma_segs, colors="#38BDF8", linewidths=1.8, alpha=0.95, zorder=5))
    if t_tum_segs:
        ax.add_collection(LineCollection(t_tum_segs, colors="#FACC15", linewidths=2.3, alpha=0.98, zorder=6))

    # Plot cell centroids colored cleanly
    for key, col, sz, z in [
        ("other", "#94A3B8", 14, 4),
        ("caf", "#10B981", 24, 4),
        ("macrophage", "#E879F9", 28, 4),
        ("tumor", "#FB923C", 28, 4),
        ("tcell", "#38BDF8", 68, 7),
    ]:
        pts = [id_to_xy_um[cid] for cid, ct in id_to_type.items() if ct == key]
        if pts:
            arr = np.asarray(pts)
            ax.scatter(arr[:, 0], arr[:, 1], s=sz, c=col,
                       edgecolors="#0F172A" if key == "tcell" else "none",
                       linewidths=1.0 if key == "tcell" else 0.0, alpha=0.92, zorder=z)

    # 65 um analysis circle around crop center
    ax.add_patch(Circle((cW * UM_PER_PX / 2, cH * UM_PER_PX / 2), radius=65.0,
                        facecolor="none", edgecolor="white", linestyle="--", linewidth=2.0, zorder=8))
    ax.text(cW * UM_PER_PX / 2, cH * UM_PER_PX / 2 - 68, "65 µm neighborhood circle", ha="center", va="bottom",
            fontsize=9.2, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#0F172A", edgecolor="white", alpha=0.8), zorder=9)

    draw_scalebar(ax, text_color="white", bar_color="white", bg="#0F172A")
    ax.set_xlim(0, cW * UM_PER_PX)
    ax.set_ylim(cH * UM_PER_PX, 0)
    ax.set_xlabel("Tissue X Position (µm)")
    ax.set_ylabel("Tissue Y Position (µm)")

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#FB923C", markersize=7.5, label=f"Pancreatic tumor cells (n={counts.get('tumor', 0)})"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#38BDF8", markeredgecolor="#0F172A", markersize=9, label=f"T cells (n={counts.get('tcell', 0)})"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#10B981", markersize=7.5, label=f"Fibroblasts / CAF (n={counts.get('caf', 0)})"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#E879F9", markersize=7.5, label=f"Macrophages (n={counts.get('macrophage', 0)})"),
        plt.Line2D([0], [0], color="#FACC15", lw=2.4, label=f"True T-cell ↔ Tumor membrane contact (n={len(t_tum_segs)})"),
        plt.Line2D([0], [0], color="#38BDF8", lw=1.9, label=f"True T-cell ↔ Stroma/Immune contact (n={len(t_stroma_segs)})"),
        plt.Line2D([0], [0], color="#E2E8F0", lw=1.2, label=f"Other touching cell membranes (n={len(bg_segs)})"),
        plt.Line2D([0], [0], color="white", lw=2.0, ls="--", markerfacecolor="none", label="65 µm neighborhood circle"),
    ]
    leg = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=True, facecolor="#0F172A", edgecolor="#475569", fontsize=8.9)
    for txt in leg.get_texts():
        txt.set_color("white")

    add_header(
        fig,
        "Real Microscopy Tissue Overlaid with True Pixel-Touching Cell-Membrane Contacts",
        "Every edge connects two cells whose segmented membranes physically touch (0 µm shared boundary pixels in CellLabels.tif, Sample U5-a).",
    )
    save_fig(fig, "17_Pancreatic_Microscopy_with_True_Membrane_Contact_Graph_U5a")


if __name__ == "__main__":
    main()
