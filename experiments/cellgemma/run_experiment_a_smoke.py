"""Phase 2 Experiment A: Local RTX 5060 feasibility, determinism, and reproducibility smoke test.

Downloads google/cellgemma-e4b (Apache 2.0) into F:\\Thesis\\model_cache\\hf_cache,
loads it using 4-bit NF4 quantization (with automatic PLE CPU placement / bf16 fallback),
and executes the two official README reference examples:
  1. Tahoe drug perturbation: Panobinostat 0.5 uM (cell_idx=0)
  2. K562 genetic knockdown: MYC (cell_idx=0)

Checks:
  - Hardware telemetry (VRAM peak, device map, latency, tokens/sec)
  - Greedy determinism (do_sample=False x2 -> bit-exact text & LFC max diff = 0.0)
  - Stochastic seed variability (do_sample=True, temperature=0.7, seeds 42 & 43)
  - Parse validity & biological sanity (e.g., MYC direction in MYC knockdown)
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

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cellgemma_runner as cg  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent / "outputs"
MAX_NEW_TOKENS_PROBE = 512
MAX_NEW_TOKENS_REF = 1024

PANOBINOSTAT_TEXT = (
    "Drug name: Panobinostat\n"
    "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
    "Concentration: 0.5 uM"
)


def jaccard_topk(a: list[str], b: list[str], k: int = 50) -> float:
    sa, sb = set(a[:k]), set(b[:k])
    if not sa and not sb:
        return 1.0
    return len(sa & sb) / len(sa | sb)


def top_deg_summary(genes: list[str], lfc: np.ndarray, residual: np.ndarray, n: int = 20) -> dict:
    order_up = np.argsort(lfc)[::-1][:n]
    order_dn = np.argsort(lfc)[:n]
    return {
        "top_up_lfc": [{"gene": genes[int(i)], "lfc": round(float(lfc[i]), 4), "residual": round(float(residual[i]), 4)} for i in order_up],
        "top_down_lfc": [{"gene": genes[int(i)], "lfc": round(float(lfc[i]), 4), "residual": round(float(residual[i]), 4)} for i in order_dn],
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()

    print("=== [Exp A] Loading lightweight metadata & decoders ===")
    controls_all = cg.load_hf_json("controls_sample.json")
    kg = cg.load_hf_json("kg_sentences.json")
    dec_tahoe, md_tahoe = cg.load_decoder("tahoe")
    dec_k562, md_k562 = cg.load_decoder("k562")

    genes_t, ctrl_t, base_t, meta_t = cg.load_control_cell(controls_all, "tahoe", 0, md_tahoe)
    genes_k, ctrl_k, base_k, meta_k = cg.load_control_cell(controls_all, "k562", 0, md_k562)
    g2i_t = {g: i for i, g in enumerate(genes_t)}
    g2i_k = {g: i for i, g in enumerate(genes_k)}

    prompt_pano = cg.build_prompt(PANOBINOSTAT_TEXT, genes_t, ctrl_t, base_t)
    prompt_myc = cg.build_prompt(f"Gene knockdown: {kg['MYC'].strip()}", genes_k, ctrl_k, base_k)

    print("\n=== [Exp A] Loading google/cellgemma-e4b on local RTX 5060 ===")
    model, tokenizer, load_telemetry = cg.load_cellgemma(quantization="nf4", max_gpu_mem="4.5GiB", max_cpu_mem="11GiB")

    # 1. Calibration probe (short max_new_tokens=512 greedy) to measure true tokens/sec before longer runs
    print("\n=== [Exp A] 1/4 Calibration probe: Panobinostat (greedy, max_new_tokens=512) ===")
    txt_probe, st_probe = cg.generate_residual_degs(
        model, tokenizer, prompt_pano, seed=42, do_sample=False, max_new_tokens=MAX_NEW_TOKENS_PROBE
    )
    print(f"  probe: {st_probe['generated_tokens']} toks in {st_probe['wall_seconds']}s ({st_probe['tokens_per_sec']} tok/s), "
          f"hit_eos={st_probe['hit_eos']}, peak_vram={st_probe['peak_vram_mb']} MB")
    print(f"  text[:200]: {txt_probe[:200]}")

    # Adapt max_new_tokens safely based on measured throughput
    tps = st_probe["tokens_per_sec"]
    if tps >= 4.0:
        max_tok = MAX_NEW_TOKENS_REF
    elif tps >= 1.5:
        max_tok = 512
    else:
        max_tok = 256
    print(f"  Selected max_new_tokens={max_tok} based on measured {tps:.2f} tok/s")

    # 2. Determinism check: greedy x2 on Panobinostat
    print(f"\n=== [Exp A] 2/4 Greedy determinism check (2 runs, max_new_tokens={max_tok}) ===")
    txt_g1, st_g1 = cg.generate_residual_degs(model, tokenizer, prompt_pano, seed=42, do_sample=False, max_new_tokens=max_tok)
    expr_g1, lfc_g1, res_g1 = cg.reconstruct(txt_g1, genes_t, ctrl_t, base_t, dec_tahoe)
    txt_g2, st_g2 = cg.generate_residual_degs(model, tokenizer, prompt_pano, seed=42, do_sample=False, max_new_tokens=max_tok)
    expr_g2, lfc_g2, res_g2 = cg.reconstruct(txt_g2, genes_t, ctrl_t, base_t, dec_tahoe)
    det_text_exact = (txt_g1 == txt_g2)
    det_lfc_max_diff = float(np.max(np.abs(lfc_g1 - lfc_g2)))
    print(f"  determinism: exact_text={det_text_exact}, max_lfc_diff={det_lfc_max_diff:.2e}")

    # 3. Stochastic seed variability check: Panobinostat seeds 42 & 43 (temperature=0.7)
    print(f"\n=== [Exp A] 3/4 Stochastic sampling check (Panobinostat, seeds 42 & 43, temp=0.7) ===")
    txt_s42, st_s42 = cg.generate_residual_degs(model, tokenizer, prompt_pano, seed=42, do_sample=True, temperature=0.7, max_new_tokens=max_tok)
    expr_s42, lfc_s42, res_s42 = cg.reconstruct(txt_s42, genes_t, ctrl_t, base_t, dec_tahoe)
    txt_s43, st_s43 = cg.generate_residual_degs(model, tokenizer, prompt_pano, seed=43, do_sample=True, temperature=0.7, max_new_tokens=max_tok)
    expr_s43, lfc_s43, res_s43 = cg.reconstruct(txt_s43, genes_t, ctrl_t, base_t, dec_tahoe)
    up42, dn42 = cg.parse_genes(txt_s42, g2i_t)
    up43, dn43 = cg.parse_genes(txt_s43, g2i_t)
    pearson_42_43 = float(np.corrcoef(lfc_s42, lfc_s43)[0, 1]) if (np.std(lfc_s42) > 0 and np.std(lfc_s43) > 0) else float("nan")
    j_up = jaccard_topk(up42, up43, 50)
    j_dn = jaccard_topk(dn42, dn43, 50)
    print(f"  seed42 vs seed43: lfc_pearson_r={pearson_42_43:.4f}, jaccard_up@50={j_up:.3f}, jaccard_dn@50={j_dn:.3f}")

    # 4. Official Reference 2: K562 MYC knockdown (seed 42, temp=0.7 + greedy sanity)
    print(f"\n=== [Exp A] 4/4 K562 MYC knockdown (greedy, max_new_tokens={max_tok}) ===")
    txt_myc, st_myc = cg.generate_residual_degs(model, tokenizer, prompt_myc, seed=42, do_sample=False, max_new_tokens=max_tok)
    expr_myc, lfc_myc, res_myc = cg.reconstruct(txt_myc, genes_k, ctrl_k, base_k, dec_k562)
    up_myc, dn_myc = cg.parse_genes(txt_myc, g2i_k)
    myc_idx = g2i_k.get("MYC")
    myc_check = None
    if myc_idx is not None:
        myc_check = {
            "ctrl_expr": round(float(ctrl_k[myc_idx]), 4),
            "baseline_expr": round(float(base_k[myc_idx]), 4),
            "predicted_expr": round(float(expr_myc[myc_idx]), 4),
            "predicted_lfc": round(float(lfc_myc[myc_idx]), 4),
            "residual_delta": round(float(res_myc[myc_idx]), 4),
            "in_predicted_down": "MYC" in dn_myc,
            "down_rank": dn_myc.index("MYC") if "MYC" in dn_myc else None,
            "in_predicted_up": "MYC" in up_myc,
        }
    print(f"  MYC check: {myc_check}")

    # Save tabular predictions for reference runs (compact: only genes with nonzero LFC or in target LR set)
    target_lr = {"CXCL12", "CXCR4", "CD274", "PDCD1", "CD86", "CTLA4", "PTN", "SDC4", "MYC"}
    rows_csv = []
    for run_name, genes, ctrl, base, expr, lfc, res in [
        ("tahoe_panobinostat_greedy", genes_t, ctrl_t, base_t, expr_g1, lfc_g1, res_g1),
        ("tahoe_panobinostat_seed42", genes_t, ctrl_t, base_t, expr_s42, lfc_s42, res_s42),
        ("tahoe_panobinostat_seed43", genes_t, ctrl_t, base_t, expr_s43, lfc_s43, res_s43),
        ("k562_myc_kd_greedy", genes_k, ctrl_k, base_k, expr_myc, lfc_myc, res_myc),
    ]:
        # Save top 200 |residual| + target LR genes
        top_idx = set(np.argsort(np.abs(res))[::-1][:200].tolist())
        top_idx.update(i for i, g in enumerate(genes) if g in target_lr)
        for i in sorted(top_idx):
            rows_csv.append({
                "run": run_name,
                "gene": genes[i],
                "ctrl_expr": float(ctrl[i]),
                "mean_global_baseline": float(base[i]),
                "predicted_expr": float(expr[i]),
                "predicted_lfc": float(lfc[i]),
                "residual_delta": float(res[i]),
                "min_expr_nonneg_ok": bool(expr[i] >= 0.0),
            })
    pred_csv = OUT_DIR / "exp_a_predictions.csv"
    pd.DataFrame(rows_csv).to_csv(pred_csv, index=False)

    summary = {
        "experiment": "Phase 2 Experiment A - Local RTX 5060 CellGemma Smoke Test",
        "evidence_status": "MODEL_PREDICTION_SMOKE_TEST",
        "total_wall_seconds": round(time.perf_counter() - t_all, 2),
        "load_telemetry": load_telemetry,
        "selected_max_new_tokens": max_tok,
        "calibration_probe": {
            **st_probe,
            "parse_stats": cg.count_parse_stats(txt_probe, g2i_t),
            "text_preview": txt_probe[:400],
        },
        "determinism_check_panobinostat_greedy": {
            "exact_text_match": det_text_exact,
            "max_abs_lfc_diff": det_lfc_max_diff,
            "run1_stats": st_g1,
            "run2_stats": st_g2,
            "run1_parse": cg.count_parse_stats(txt_g1, g2i_t),
            "top_degs_run1": top_deg_summary(genes_t, lfc_g1, res_g1, 15),
        },
        "stochastic_check_panobinostat_temp07": {
            "lfc_pearson_r_seed42_vs_43": round(pearson_42_43, 4),
            "jaccard_up_top50": round(j_up, 4),
            "jaccard_down_top50": round(j_dn, 4),
            "seed42_stats": st_s42,
            "seed43_stats": st_s43,
            "seed42_parse": cg.count_parse_stats(txt_s42, g2i_t),
            "seed43_parse": cg.count_parse_stats(txt_s43, g2i_t),
            "seed42_text_preview": txt_s42[:400],
            "seed43_text_preview": txt_s43[:400],
        },
        "k562_myc_knockdown_ref": {
            "cell_meta": {k: v for k, v in meta_k.items() if k != "prompt_sentence"},
            "stats": st_myc,
            "parse": cg.count_parse_stats(txt_myc, g2i_k),
            "myc_sanity_check": myc_check,
            "top_degs": top_deg_summary(genes_k, lfc_myc, res_myc, 15),
            "text_preview": txt_myc[:400],
        },
        "tahoe_cell_0_meta": {k: v for k, v in meta_t.items() if k != "prompt_sentence"},
        "predictions_csv": str(pred_csv),
    }
    summary_path = OUT_DIR / "exp_a_smoke_summary.json"
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"\n=== [Exp A] DONE in {summary['total_wall_seconds']}s -> {summary_path} ===")


if __name__ == "__main__":
    main()
