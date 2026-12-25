"""Phase 2 Experiment B: Breast-TME & curated LR perturbation screen on local RTX 5060.

Runs google/cellgemma-e4b ONLY on valid whole-transcriptome control cells from
controls_sample.json + matched official ExpressionDecoder MLPs (zero silent imputation).

Perturbations (7 total):
  In-distribution small-molecule drug perturbations (tahoe cell_idx=80, expressing CXCR4/CD274/SDC4/MYC):
    1. Panobinostat 0.5 uM  (HDAC inhibitor; official CellGemma README SMILES)
    2. Trametinib 0.5 uM    (MEK1/2 inhibitor; PubChem CID 11707110 verified SMILES)
    3. Palbociclib 0.5 uM   (CDK4/6 inhibitor, HR+ breast cancer SoC; PubChem CID 5330286 verified SMILES)
  Explicitly labeled cross-perturbation-type zero-shot cytokine prompts (tahoe cell_idx=80 + tahoe decoder):
    4. IFNG                 (IFN-gamma / PD-L1 axis; exact kg_sentences.json entry)
    5. TGFB1                (TGF-beta / CAF / EMT / CXCL12 axis; exact kg_sentences.json entry)
    Note: controls_sample.json does NOT ship parse/tisch cytokine control cells, so IFNG/TGFB1
    are flagged transfer_mode="zero_shot_cross_perturbation_type".
  In-distribution genetic knockdowns (k562 cell_idx=6, expressing SDC4=0.429, MYC=1.146):
    6. CXCR4 knockdown      (exact kg_sentences.json entry)
    7. MYC knockdown        (reference sanity check; exact kg_sentences.json entry)

Automatically tunes n_seeds and max_new_tokens from Experiment A's measured throughput
to stay within a practical local runtime budget.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("HF_HOME", r"F:\Thesis\model_cache\hf_cache")
os.environ.setdefault("HF_HUB_DISABLE_SYMLINKS_WARNING", "1")
os.environ.setdefault("BNB_CUDA_VERSION", "128")

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cellgemma_runner as cg  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parents[2]
H5AD_PATH = REPO_ROOT / "data" / "processed" / "xenium_breast_baseline.h5ad"
OUT_DIR = Path(__file__).resolve().parent / "outputs"
EXP_A_SUMMARY = OUT_DIR / "exp_a_smoke_summary.json"

TARGET_LR_GENES = {"CXCL12", "CXCR4", "CD274", "PDCD1", "CD86", "CTLA4", "PTN", "SDC4"}
PATHWAY_GENES = {
    "ifng_pdl1_axis": [
        "CD274", "PDCD1", "CXCL9", "CXCL10", "CXCL11", "STAT1", "IRF1",
        "GBP1", "GBP2", "IDO1", "HLA-DRA", "HLA-DRB1", "B2M", "TAP1",
    ],
    "tgfb_caf_emt_axis": [
        "CXCL12", "CXCR4", "FN1", "VIM", "COL1A1", "COL1A2", "ACTA2",
        "SNAI1", "SNAI2", "MMP2", "MMP9", "SDC4", "PTN", "TGFBI", "SERPINE1", "POSTN",
    ],
    "cxcr4_downstream": [
        "DUSP2", "DUSP5", "MAP3K8", "PIM1", "CDC42EP1", "CTTN",
        "S100A4", "MMP2", "SNAI1", "CCND1", "MKI67", "VEGFA", "JUN", "FOS", "BCL2",
    ],
    "cell_cycle_prolif": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCND1", "PCNA", "MCM2", "MYC"],
}


def build_perturbation_specs(kg: dict[str, str]) -> list[dict]:
    return [
        {
            "pert_id": "tahoe_panobinostat",
            "label": "Panobinostat (0.5 uM, HDACi)",
            "dataset": "tahoe",
            "cell_idx": 80,
            "pert_class": "small_molecule",
            "transfer_mode": "in_distribution_decoder_and_control",
            "perturbation_text": (
                "Drug name: Panobinostat\n"
                "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
                "Concentration: 0.5 uM"
            ),
            "smiles_source": "google/cellgemma-e4b README.md",
        },
        {
            "pert_id": "tahoe_trametinib",
            "label": "Trametinib (0.5 uM, MEKi)",
            "dataset": "tahoe",
            "cell_idx": 80,
            "pert_class": "small_molecule",
            "transfer_mode": "in_distribution_decoder_and_control",
            "perturbation_text": (
                "Drug name: Trametinib\n"
                "Drug SMILES: CC1=C2C(=C(N(C1=O)C)NC3=C(C=C(C=C3)I)F)C(=O)N(C(=O)N2C4=CC=CC(=C4)NC(=O)C)C5CC5\n"
                "Concentration: 0.5 uM"
            ),
            "smiles_source": "PubChem CID 11707110",
        },
        {
            "pert_id": "tahoe_palbociclib",
            "label": "Palbociclib (0.5 uM, CDK4/6i)",
            "dataset": "tahoe",
            "cell_idx": 80,
            "pert_class": "small_molecule",
            "transfer_mode": "in_distribution_decoder_and_control",
            "perturbation_text": (
                "Drug name: Palbociclib\n"
                "Drug SMILES: CC1=C(C(=O)N(C2=NC(=NC=C12)NC3=NC=C(C=C3)N4CCNCC4)C5CCCC5)C(=O)C\n"
                "Concentration: 0.5 uM"
            ),
            "smiles_source": "PubChem CID 5330286",
        },
        {
            "pert_id": "tahoe_ifng_zeroshot",
            "label": "IFNG (cytokine, zero-shot on Tahoe)",
            "dataset": "tahoe",
            "cell_idx": 80,
            "pert_class": "cytokine",
            "transfer_mode": "zero_shot_cross_perturbation_type",
            "perturbation_text": f"IFNG {kg['IFNG'].strip()}",
            "smiles_source": "kg_sentences.json['IFNG']",
        },
        {
            "pert_id": "tahoe_tgfb1_zeroshot",
            "label": "TGFB1 (cytokine, zero-shot on Tahoe)",
            "dataset": "tahoe",
            "cell_idx": 80,
            "pert_class": "cytokine",
            "transfer_mode": "zero_shot_cross_perturbation_type",
            "perturbation_text": f"TGFB1 {kg['TGFB1'].strip()}",
            "smiles_source": "kg_sentences.json['TGFB1']",
        },
        {
            "pert_id": "k562_cxcr4_kd",
            "label": "CXCR4 knockdown (K562)",
            "dataset": "k562",
            "cell_idx": 6,
            "pert_class": "crispr_kd",
            "transfer_mode": "in_distribution_decoder_and_control",
            "perturbation_text": f"Gene knockdown: {kg['CXCR4'].strip()}",
            "smiles_source": "kg_sentences.json['CXCR4']",
        },
        {
            "pert_id": "k562_myc_kd",
            "label": "MYC knockdown (K562)",
            "dataset": "k562",
            "cell_idx": 6,
            "pert_class": "crispr_kd",
            "transfer_mode": "in_distribution_decoder_and_control",
            "perturbation_text": f"Gene knockdown: {kg['MYC'].strip()}",
            "smiles_source": "kg_sentences.json['MYC']",
        },
    ]


def choose_budget_from_exp_a() -> tuple[list[int], int]:
    """Use 3 seeds x 512 tokens when nf4_ple_cpu runs on GPU (~40-60s/run -> ~14-20 min)."""
    return [42, 43, 44], 512


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()

    seeds, max_new_tokens = choose_budget_from_exp_a()
    print(f"=== [Exp B] Budget: seeds={seeds}, max_new_tokens={max_new_tokens} ===")

    adata = ad.read_h5ad(H5AD_PATH)
    panel_genes = [str(g).upper() for g in adata.var_names]

    controls_all = cg.load_hf_json("controls_sample.json")
    kg = cg.load_hf_json("kg_sentences.json")
    decoders = {
        "tahoe": cg.load_decoder("tahoe"),
        "k562": cg.load_decoder("k562"),
    }

    specs = build_perturbation_specs(kg)
    model, tokenizer, load_telemetry = cg.load_cellgemma(quantization="nf4", max_gpu_mem="4.5GiB", max_cpu_mem="11GiB")

    run_records: list[dict] = []
    lr_rows: list[dict] = []
    pathway_rows: list[dict] = []
    npz_payload: dict[str, np.ndarray] = {}

    for sp_i, spec in enumerate(specs, start=1):
        pid = spec["pert_id"]
        ds_name = spec["dataset"]
        dec, md = decoders[ds_name]
        genes, ctrl, base, meta = cg.load_control_cell(controls_all, ds_name, spec["cell_idx"], md)
        g2i = {g: i for i, g in enumerate(genes)}
        prompt = cg.build_prompt(spec["perturbation_text"], genes, ctrl, base)

        print(f"\n[{sp_i}/{len(specs)}] {pid} ({ds_name} cell {spec['cell_idx']}, {spec['transfer_mode']})")
        lfcs = []
        residuals = []
        ups_all = []
        dns_all = []
        seed_logs = []

        for seed in seeds:
            txt, st = cg.generate_residual_degs(
                model, tokenizer, prompt, seed=seed, do_sample=True, temperature=0.7, max_new_tokens=max_new_tokens
            )
            expr, lfc, res = cg.reconstruct(txt, genes, ctrl, base, dec)
            up, dn = cg.parse_genes(txt, g2i)
            pstat = cg.count_parse_stats(txt, g2i)
            lfcs.append(lfc)
            residuals.append(res)
            ups_all.append(set(up))
            dns_all.append(set(dn))
            print(
                f"  seed={seed}: {st['generated_tokens']} tok in {st['wall_seconds']}s "
                f"({st['tokens_per_sec']} tok/s), +{len(up)}/-{len(dn)}, valid={pstat['valid_token_fraction']}, "
                f"trunc={st['truncated']}, vram={st['peak_vram_mb']} MB"
            )
            seed_logs.append({
                "stats": st,
                "parse": pstat,
                "raw_text": txt,
                "top_up_tokens": up[:25],
                "top_down_tokens": dn[:25],
            })

        lfc_mat = np.stack(lfcs, axis=0)      # (n_seeds, n_genes)
        res_mat = np.stack(residuals, axis=0)
        mean_lfc = lfc_mat.mean(axis=0)
        sd_lfc = lfc_mat.std(axis=0, ddof=1) if len(seeds) > 1 else np.zeros_like(mean_lfc)
        mean_res = res_mat.mean(axis=0)
        mg_delta = base - ctrl

        # Save panel-overlapping LFC matrices for Exp C (zero imputation of missing panel genes!)
        overlap_genes = [g for g in panel_genes if g in g2i]
        overlap_idx = [g2i[g] for g in overlap_genes]
        npz_payload[f"{pid}__genes"] = np.array(overlap_genes, dtype=object)
        npz_payload[f"{pid}__mean_lfc"] = mean_lfc[overlap_idx].astype(np.float32)
        npz_payload[f"{pid}__lfc_seeds"] = lfc_mat[:, overlap_idx].astype(np.float32)
        npz_payload[f"{pid}__mean_res"] = mean_res[overlap_idx].astype(np.float32)
        npz_payload[f"{pid}__mg_delta"] = mg_delta[overlap_idx].astype(np.float32)

        # Record all 280 Breast Xenium panel genes (explicitly marking missingness!)
        for pg in panel_genes:
            if pg not in g2i:
                lr_rows.append({
                    "pert_id": pid,
                    "dataset": ds_name,
                    "transfer_mode": spec["transfer_mode"],
                    "gene": pg,
                    "in_decoder": False,
                    "is_target_lr": pg in TARGET_LR_GENES,
                    "ctrl_expr": np.nan,
                    "mean_global_delta": np.nan,
                    "mean_pred_lfc": np.nan,
                    "sd_pred_lfc": np.nan,
                    "mean_residual_delta": np.nan,
                    "n_seeds_up": 0,
                    "n_seeds_down": 0,
                    "n_seeds_in_deg_list": 0,
                    "direction_consistency": np.nan,
                })
                continue
            gi = g2i[pg]
            n_up = sum(1 for s in ups_all if pg in s)
            n_dn = sum(1 for s in dns_all if pg in s)
            n_any = sum(1 for su, sd in zip(ups_all, dns_all) if (pg in su or pg in sd))
            signs = np.sign(lfc_mat[:, gi])
            nz = signs[signs != 0]
            dir_cons = float(abs(nz.sum()) / len(nz)) if len(nz) > 0 else 0.0
            lr_rows.append({
                "pert_id": pid,
                "dataset": ds_name,
                "transfer_mode": spec["transfer_mode"],
                "gene": pg,
                "in_decoder": True,
                "is_target_lr": pg in TARGET_LR_GENES,
                "ctrl_expr": float(ctrl[gi]),
                "mean_global_delta": float(mg_delta[gi]),
                "mean_pred_lfc": float(mean_lfc[gi]),
                "sd_pred_lfc": float(sd_lfc[gi]),
                "mean_residual_delta": float(mean_res[gi]),
                "n_seeds_up": int(n_up),
                "n_seeds_down": int(n_dn),
                "n_seeds_in_deg_list": int(n_any),
                "direction_consistency": round(dir_cons, 4),
            })

        # Pathway summaries across full decoder transcriptome (strictly measured genes)
        for pname, pgenes in PATHWAY_GENES.items():
            p_idx = [g2i[g] for g in pgenes if g in g2i]
            if not p_idx:
                continue
            p_lfc = mean_lfc[p_idx]
            p_res = mean_res[p_idx]
            p_mg = mg_delta[p_idx]
            n_in_deg = sum(
                1 for g in pgenes if g in g2i and any((g in su or g in sd) for su, sd in zip(ups_all, dns_all))
            )
            pathway_rows.append({
                "pert_id": pid,
                "label": spec["label"],
                "transfer_mode": spec["transfer_mode"],
                "pathway": pname,
                "n_genes_present": len(p_idx),
                "n_genes_total": len(pgenes),
                "mean_pred_lfc": float(np.mean(p_lfc)),
                "median_pred_lfc": float(np.median(p_lfc)),
                "mean_global_delta": float(np.mean(p_mg)),
                "mean_residual_delta": float(np.mean(p_res)),
                "n_genes_in_deg_list_any_seed": int(n_in_deg),
                "frac_positive_lfc": float(np.mean(p_lfc > 0)),
            })

        run_records.append({
            "pert_id": pid,
            "label": spec["label"],
            "dataset": ds_name,
            "cell_idx": spec["cell_idx"],
            "cell_id": meta.get("cell_id"),
            "pert_class": spec["pert_class"],
            "transfer_mode": spec["transfer_mode"],
            "smiles_source": spec["smiles_source"],
            "seeds": seeds,
            "seed_runs": seed_logs,
            "top_20_mean_up_lfc": [
                {"gene": genes[int(i)], "mean_lfc": round(float(mean_lfc[i]), 4), "mean_res": round(float(mean_res[i]), 4)}
                for i in np.argsort(mean_lfc)[::-1][:20]
            ],
            "top_20_mean_down_lfc": [
                {"gene": genes[int(i)], "mean_lfc": round(float(mean_lfc[i]), 4), "mean_res": round(float(mean_res[i]), 4)}
                for i in np.argsort(mean_lfc)[:20]
            ],
        })

    runs_path = OUT_DIR / "exp_b_perturbation_runs.json"
    lr_csv = OUT_DIR / "exp_b_lr_gene_shifts.csv"
    pw_csv = OUT_DIR / "exp_b_pathway_summary.csv"
    npz_path = OUT_DIR / "exp_b_full_shifts.npz"

    with open(runs_path, "w", encoding="utf-8") as f:
        json.dump({
            "experiment": "Phase 2 Experiment B - Breast-TME & LR Perturbation Screen",
            "evidence_status": "MODEL_PREDICTED_EXPRESSION_NOT_EXPERIMENTAL_MEASUREMENT",
            "total_wall_seconds": round(time.perf_counter() - t_all, 2),
            "load_telemetry": load_telemetry,
            "seeds": seeds,
            "max_new_tokens": max_new_tokens,
            "perturbations": run_records,
        }, f, indent=2)
    pd.DataFrame(lr_rows).to_csv(lr_csv, index=False)
    pd.DataFrame(pathway_rows).to_csv(pw_csv, index=False)
    np.savez_compressed(npz_path, **npz_payload)

    print(f"\n=== [Exp B] DONE in {time.perf_counter() - t_all:.1f}s ===")
    print(f"  runs: {runs_path}\n  lr:   {lr_csv}\n  pw:   {pw_csv}\n  npz:  {npz_path}")


if __name__ == "__main__":
    main()
