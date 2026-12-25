"""Download lightweight metadata from google/cellgemma-e4b and audit overlap with Breast Xenium.

Does NOT download the 15.5 GB transformer weight shards.
Strictly enforces zero silent imputation of missing/unmeasured genes.
"""
from __future__ import annotations

import json
import os
from collections import Counter
from pathlib import Path

os.environ.setdefault("HF_HOME", r"F:\Thesis\model_cache\hf_cache")
os.environ.setdefault("HF_HUB_DISABLE_SYMLINKS_WARNING", "1")

import anndata as ad
from huggingface_hub import hf_hub_download

REPO_ROOT = Path(__file__).resolve().parents[2]
MODEL_ID = "google/cellgemma-e4b"
H5AD_PATH = REPO_ROOT / "data" / "processed" / "xenium_breast_baseline.h5ad"
OUT_PATH = Path(__file__).resolve().parent / "outputs" / "repo_metadata_audit.json"

DECODERS_TO_FETCH = ["tahoe", "parse", "tisch", "dong", "sciplex", "k562", "rpe1", "hepg2", "jurkat"]
TARGET_LR_GENES = ["CXCL12", "CXCR4", "CD274", "PDCD1", "CD86", "CTLA4", "PTN", "SDC4"]
KEY_KG_GENES = [
    "MYC", "IFNG", "TGFB1", "TNF", "IL6", "IL1B", "IL10", "IL2", "IFNA1",
    "CXCL12", "CXCR4", "CD274", "PDCD1", "CD86", "CTLA4", "PTN", "SDC4",
]
PATHWAY_GENES = {
    "ifng_pdl1_axis": ["CD274", "PDCD1", "CXCL9", "CXCL10", "CXCL11", "STAT1", "IRF1", "GBP1", "GBP2", "IDO1", "HLA-DRA", "HLA-DRB1", "B2M", "TAP1"],
    "tgfb_caf_emt_axis": ["CXCL12", "CXCR4", "FN1", "VIM", "COL1A1", "COL1A2", "ACTA2", "SNAI1", "SNAI2", "MMP2", "MMP9", "SDC4", "PTN", "TGFBI", "SERPINE1", "POSTN"],
    "cxcr4_downstream": ["DUSP2", "DUSP5", "MAP3K8", "PIM1", "S100A4", "MMP2", "SNAI1", "CCND1", "MKI67", "VEGFA", "JUN", "FOS", "BCL2"],
    "cell_cycle_prolif": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCND1", "PCNA", "MCM2", "MYC"],
}


def load_hf_json(filename: str):
    path = hf_hub_download(MODEL_ID, filename)
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def main() -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)

    print(f"Fetching lightweight metadata from {MODEL_ID} into HF_HOME={os.environ['HF_HOME']}...")
    for fname in ["config.json", "generation_config.json", "tokenizer.json", "tokenizer_config.json", "model.safetensors.index.json"]:
        hf_hub_download(MODEL_ID, fname)

    decoder_meta = {}
    for dec in DECODERS_TO_FETCH:
        cfg = load_hf_json(f"decoders/{dec}/config.json")
        md = load_hf_json(f"decoders/{dec}/mean_delta_global.json")
        hf_hub_download(MODEL_ID, f"decoders/{dec}/model.safetensors")
        decoder_meta[dec] = {
            "config": cfg,
            "n_mean_delta_genes": len(md),
        }
        print(f"  decoder {dec:10s}: input_dim={cfg['input_dim']}, hidden={cfg['hidden_dims']}, n_genes={len(md)}")

    controls_all = load_hf_json("controls_sample.json")
    kg = load_hf_json("kg_sentences.json")
    print(f"Loaded controls_sample.json ({len(controls_all)} datasets) and kg_sentences.json ({len(kg)} entries).")

    # Load Breast Xenium gene panel (read-only)
    adata = ad.read_h5ad(H5AD_PATH)
    panel_genes = [str(g).upper() for g in adata.var_names]
    panel_set = set(panel_genes)

    # Also check any curated LR CSV genes if present
    lr_gene_set = set(TARGET_LR_GENES)

    datasets_audit = {}
    for ds_name, ds in controls_all.items():
        genes = [str(g).upper() for g in ds.get("genes", [])]
        gset = set(genes)
        cells = ds.get("cells", [])
        sample_keys = sorted({k for c in cells[:50] for k in c.keys()})

        meta_summary = {}
        for k in sample_keys:
            if k == "expression":
                continue
            vals = [str(c.get(k, "")) for c in cells]
            cnt = Counter(vals)
            meta_summary[k] = {
                "n_unique": len(cnt),
                "top_values": cnt.most_common(15),
            }

        # Check breast/immune/fibroblast/epithelial hints in cell metadata
        interesting_cells = []
        breast_tokens = ("MCF7", "MDA-MB", "BT474", "BT-474", "SKBR3", "T47D", "HS578", "ZR-75", "BREAST", "BRCA", "SUM159", "CAL-51", "HCC")
        tme_tokens = ("T CELL", "T-CELL", "CD4", "CD8", "B CELL", "MACROPHAGE", "MONOCYTE", "NK", "FIBROBLAST", "CAF", "EPITHELIAL", "ENDOTHELIAL", "MYELOID", "DENDRITIC", "PBMC")
        for idx, c in enumerate(cells):
            blob = " | ".join(f"{k}={v}" for k, v in c.items() if k != "expression").upper()
            matched_breast = [t for t in breast_tokens if t in blob]
            matched_tme = [t for t in tme_tokens if t in blob]
            if matched_breast or (len(interesting_cells) < 20 and matched_tme):
                interesting_cells.append({
                    "cell_idx": idx,
                    "metadata": {k: v for k, v in c.items() if k != "expression"},
                    "matched_breast": matched_breast,
                    "matched_tme": matched_tme,
                })

        panel_overlap = sorted(panel_set & gset)
        lr_present = sorted(lr_gene_set & gset)
        lr_missing = sorted(lr_gene_set - gset)
        pathway_overlap = {
            pname: sorted(set(pgenes) & gset) for pname, pgenes in PATHWAY_GENES.items()
        }

        # Summarize expression detection of target LR genes across control cells
        lr_ctrl_stats = {}
        g_to_i = {g: i for i, g in enumerate(genes)}
        for lg in TARGET_LR_GENES:
            if lg in g_to_i and cells:
                gi = g_to_i[lg]
                vals = [float(c["expression"][gi]) for c in cells]
                n_pos = sum(1 for v in vals if v > 0)
                lr_ctrl_stats[lg] = {
                    "in_genes": True,
                    "n_pos": n_pos,
                    "frac_pos": round(n_pos / len(vals), 4),
                    "mean": round(sum(vals) / len(vals), 4),
                    "max": round(max(vals), 4),
                }
            else:
                lr_ctrl_stats[lg] = {"in_genes": False}

        datasets_audit[ds_name] = {
            "n_genes": len(genes),
            "n_cells": len(cells),
            "cell_keys": sample_keys,
            "metadata_summary": meta_summary,
            "panel_280_overlap_count": len(panel_overlap),
            "panel_280_overlap_frac": round(len(panel_overlap) / len(panel_set), 4),
            "panel_280_missing_genes": sorted(panel_set - gset)[:50],
            "target_lr_present": lr_present,
            "target_lr_missing": lr_missing,
            "target_lr_ctrl_stats": lr_ctrl_stats,
            "pathway_overlap": pathway_overlap,
            "breast_or_tme_example_cells": interesting_cells[:30],
            "example_cell_0_meta": {k: v for k, v in cells[0].items() if k != "expression"} if cells else {},
        }
        print(
            f"  {ds_name:12s}: n_cells={len(cells):4d}, n_genes={len(genes):5d}, "
            f"panel_overlap={len(panel_overlap):3d}/280 ({len(panel_overlap)/len(panel_set):.1%}), "
            f"LR={len(lr_present)}/8, breast_hits={sum(1 for x in interesting_cells if x['matched_breast'])}"
        )

    kg_audit = {}
    for g in KEY_KG_GENES:
        if g in kg:
            s = str(kg[g]).strip()
            kg_audit[g] = {"present": True, "len_chars": len(s), "preview": s[:180]}
        elif g.lower() in kg:
            s = str(kg[g.lower()]).strip()
            kg_audit[g] = {"present": True, "key": g.lower(), "len_chars": len(s), "preview": s[:180]}
        else:
            kg_audit[g] = {"present": False}

    report = {
        "model_id": MODEL_ID,
        "xenium_panel_size": len(panel_set),
        "decoders_fetched": decoder_meta,
        "controls_datasets": list(controls_all.keys()),
        "datasets_audit": datasets_audit,
        "kg_sentences_total": len(kg),
        "kg_sample_keys": list(kg.keys())[:10],
        "kg_key_genes": kg_audit,
    }
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(f"\nSaved metadata audit to {OUT_PATH}")


if __name__ == "__main__":
    main()
