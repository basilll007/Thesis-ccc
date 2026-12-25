"""CPU-only panel compatibility audit for CellGemma, Arc State, Arc Stack, and scGPT.

Strictly avoids zero-imputing unmeasured genes. Quantifies exact panel sizes,
detected-genes-per-cell distributions, LR axis coverage, and scGPT vocab overlap
for the Breast Xenium (280-gene) and Mendeley PDAC-SMI U5-a datasets.
"""
from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_JSON = Path(__file__).resolve().parent / "panel_compatibility_audit.json"

CELLGEMMA_GENE_VOCAB_SIZE = 19881  # Authoritative CellGemma-E4B model card
CELLGEMMA_TOP_K_SLOTS = 1000       # Strict top-1000 ranked expressed gene prompt format
STATE_DEFAULT_HVGS = 2000          # Default ST preprocessing HVG count

LR_GENES = ["CXCL12", "CXCR4", "CD274", "PDCD1", "CD86", "CTLA4", "PTN", "SDC4"]
BREAST_MARKERS = [
    "EPCAM", "KRT8", "KRT18", "KRT19", "PTPRC", "CD74", "HLA-DRA", "LYZ",
    "PECAM1", "VWF", "EMCN", "KDR", "COL1A1", "COL1A2", "DCN", "LUM",
]


def summarize_adata(path: Path, scgpt_vocab: set[str]) -> dict:
    adata = ad.read_h5ad(path)
    src = adata.raw if adata.raw is not None else adata
    X = src.X
    if sp.issparse(X):
        nnz_per_cell = np.asarray((X > 0).sum(axis=1)).ravel()
        genes_with_any = np.asarray((X > 0).sum(axis=0)).ravel()
    else:
        arr = np.asarray(X)
        nnz_per_cell = (arr > 0).sum(axis=1)
        genes_with_any = (arr > 0).sum(axis=0)

    panel = list(src.var_names)
    n_panel = len(panel)
    scgpt_direct = [g for g in panel if g in scgpt_vocab]
    scgpt_missing = [g for g in panel if g not in scgpt_vocab]

    lr_status = {}
    for g in LR_GENES:
        if g in panel:
            idx = panel.index(g)
            n_det = int(genes_with_any[idx])
            lr_status[g] = {
                "in_panel": True,
                "in_scgpt_vocab": g in scgpt_vocab,
                "n_cells_detected": n_det,
                "detection_rate": round(n_det / adata.n_obs, 6),
            }
        else:
            lr_status[g] = {"in_panel": False, "in_scgpt_vocab": g in scgpt_vocab, "n_cells_detected": 0, "detection_rate": 0.0}

    return {
        "file": str(path.relative_to(REPO_ROOT)),
        "n_cells": int(adata.n_obs),
        "n_panel_genes": int(n_panel),
        "has_raw": adata.raw is not None,
        "detected_genes_per_cell": {
            "min": int(nnz_per_cell.min()),
            "p25": float(np.percentile(nnz_per_cell, 25)),
            "median": float(np.median(nnz_per_cell)),
            "mean": float(np.mean(nnz_per_cell)),
            "p75": float(np.percentile(nnz_per_cell, 75)),
            "max": int(nnz_per_cell.max()),
        },
        "scgpt_vocab_overlap": {
            "n_scgpt_vocab": len(scgpt_vocab),
            "direct_overlap_count": len(scgpt_direct),
            "direct_overlap_frac": round(len(scgpt_direct) / n_panel, 4),
            "missing_genes": scgpt_missing,
        },
        "cellgemma_contract_gap": {
            "vocab_size": CELLGEMMA_GENE_VOCAB_SIZE,
            "panel_max_theoretical_coverage_frac": round(n_panel / CELLGEMMA_GENE_VOCAB_SIZE, 4),
            "prompt_top_k_slots": CELLGEMMA_TOP_K_SLOTS,
            "max_fillable_slots_frac": round(min(n_panel, CELLGEMMA_TOP_K_SLOTS) / CELLGEMMA_TOP_K_SLOTS, 4),
            "median_detected_slots_frac": round(float(np.median(nnz_per_cell)) / CELLGEMMA_TOP_K_SLOTS, 4),
            "direct_xenium_compatible": n_panel >= CELLGEMMA_TOP_K_SLOTS,
        },
        "arc_state_contract_gap": {
            "default_st_hvgs": STATE_DEFAULT_HVGS,
            "panel_vs_default_hvg_ratio": round(n_panel / STATE_DEFAULT_HVGS, 4),
            "note": "SE-600M accepts AnnData (.h5ad) with partial gene overlap via embedding pooling, but domain shift on targeted 280-gene panels is unvalidated.",
        },
        "lr_genes": lr_status,
        "marker_genes_in_panel": int(sum(g in panel for g in BREAST_MARKERS)),
        "marker_genes_total": len(BREAST_MARKERS),
    }


def main() -> None:
    vocab_path = REPO_ROOT / "models" / "scgpt_whole_human" / "vocab.json"
    with open(vocab_path, encoding="utf-8") as f:
        scgpt_vocab = set(json.load(f).keys())

    datasets = {}
    for key, rel in [
        ("xenium_breast_2fov", "data/processed/xenium_breast_baseline.h5ad"),
        ("mendeley_pdac_u5a_contract", "data/processed/mendeley_u5a_contract.h5ad"),
    ]:
        p = REPO_ROOT / rel
        if p.exists():
            datasets[key] = summarize_adata(p, scgpt_vocab)

    out = {
        "audit_note": "No missing/unmeasured genes were imputed or zero-padded.",
        "datasets": datasets,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
