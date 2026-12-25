"""Phase 2 Experiment C: Propagate CellGemma predictions as counterfactual CCC hypotheses.

Runs strictly on CPU in the thesis-model environment (numpy/scipy/pandas/sklearn/anndata).
Reads:
  - data/processed/xenium_breast_baseline.h5ad (7,163 x 280)
  - experiments/cellgemma/outputs/exp_b_full_shifts.npz (predicted LFC vectors on G_overlap)
  - experiments/cellgemma/outputs/exp_b_perturbation_runs.json (metadata & seeds)

Evaluates each perturbation under TWO explicitly separated biological counterfactual modes:
  1. uniform_cell_type:      w_i = I(c_i in target_cell_types)  (systemic shift)
  2. paracrine_gated_30um:   w_i = I(c_i in target_cell_types) * e_i_norm (local exp(-2d/r) exposure)

And across sensitivity alpha in {0.5, 1.0}, primary additive_bounded + multiplicative_clipped
check, and per-seed uncertainty intervals.

Every output is explicitly labeled:
  evidence_status = "MODEL_BASED_COUNTERFACTUAL_HYPOTHESIS"
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

THIS_DIR = Path(__file__).resolve().parent
MATCHED_DIR = THIS_DIR.parent / "matched_ccc_baseline"
sys.path.insert(0, str(THIS_DIR))
sys.path.insert(0, str(MATCHED_DIR))

import counterfactual_ccc as cf  # noqa: E402
import dyadic_ccc as dc  # noqa: E402

REPO_ROOT = THIS_DIR.parents[1]
H5AD_PATH = REPO_ROOT / "data" / "processed" / "xenium_breast_baseline.h5ad"
OUT_DIR = THIS_DIR / "outputs"
EXP_B_NPZ = OUT_DIR / "exp_b_full_shifts.npz"
EXP_B_JSON = OUT_DIR / "exp_b_perturbation_runs.json"

LR_PAIRS: list[tuple[str, str]] = [
    ("CXCL12", "CXCR4"),
    ("CD274", "PDCD1"),
    ("CD86", "CTLA4"),
    ("PTN", "SDC4"),
]
CXCR4_TARGETS = [
    "DUSP2", "DUSP5", "MAP3K8", "PIM1", "CDC42EP1", "CTTN",
    "S100A4", "MMP2", "SNAI1", "CCND1", "MKI67",
]
FOCAL_AXES = [
    ("fibroblast", "immune", "CXCL12", "CXCR4"),
    ("epithelial", "fibroblast", "CXCL12", "CXCR4"),
    ("fibroblast", "epithelial", "PTN", "SDC4"),
    ("epithelial", "fibroblast", "PTN", "SDC4"),
    ("immune", "immune", "CD86", "CTLA4"),
    ("epithelial", "immune", "CD274", "PDCD1"),
]

# Explicit biological cell-type targeting hypotheses per perturbation
TARGETING_HYPOTHESES = {
    "tahoe_panobinostat": {
        "target_cell_types": ["epithelial"],
        "source_cell_types": ["immune", "fibroblast"],
        "rationale": "HDACi acting on epithelial/tumour compartment (paracrine gate: immune/stroma proximity)",
    },
    "tahoe_trametinib": {
        "target_cell_types": ["epithelial"],
        "source_cell_types": ["fibroblast"],
        "rationale": "MEKi acting on epithelial/tumour compartment (paracrine gate: fibroblast proximity)",
    },
    "tahoe_palbociclib": {
        "target_cell_types": ["epithelial"],
        "source_cell_types": ["immune", "fibroblast"],
        "rationale": "CDK4/6i acting on epithelial/tumour compartment (paracrine gate: TME proximity)",
    },
    "tahoe_ifng_zeroshot": {
        "target_cell_types": ["epithelial", "immune"],
        "source_cell_types": ["immune"],
        "rationale": "IFN-gamma hypothesis on epithelial/immune receivers (paracrine gate: immune neighborhood)",
    },
    "tahoe_tgfb1_zeroshot": {
        "target_cell_types": ["fibroblast", "epithelial"],
        "source_cell_types": ["fibroblast", "epithelial"],
        "rationale": "TGF-beta hypothesis on fibroblast/epithelial receivers (paracrine gate: local stroma/tumour)",
    },
    "k562_cxcr4_kd": {
        "target_cell_types": ["immune", "fibroblast"],
        "source_cell_types": ["fibroblast"],
        "rationale": "Hypothetical CXCR4 knockdown in receiver types (paracrine gate: CXCL12-rich fibroblast niche)",
    },
    "k562_myc_kd": {
        "target_cell_types": ["epithelial"],
        "source_cell_types": ["immune"],
        "rationale": "MYC knockdown reference on epithelial compartment",
    },
}


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(H5AD_PATH)
    xy = np.asarray(adata.obsm["spatial"], dtype=np.float64)
    panel_genes = [str(g).upper() for g in adata.var_names]
    gi_panel = {g: i for i, g in enumerate(panel_genes)}
    X_base = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    X_base = np.asarray(X_base, dtype=np.float64)
    labels_str = np.asarray(adata.obs["cell_type"].astype(str).to_numpy())
    labels, types = dc.encode_labels(labels_str)
    ti = {t: i for i, t in enumerate(types)}
    lib_sizes = np.asarray(adata.obs["n_counts"].to_numpy(), dtype=np.float64)

    rows_6nn, cols_6nn, d_6nn = dc.extract_stored_graph(adata, xy=xy)
    r30, c30, d30 = dc.build_radius_graph(xy, radius_um=30.0)

    exp_b_meta = json.load(open(EXP_B_JSON, encoding="utf-8"))
    npz = np.load(EXP_B_NPZ, allow_pickle=True)
    pert_ids = [p["pert_id"] for p in exp_b_meta["perturbations"]]
    seeds = exp_b_meta["seeds"]

    # Baseline E1-E4 evidence ledger for focal axes (reference)
    base_ledger_by_axis = {}
    for s, rc, lig, rec in FOCAL_AXES:
        t_genes = CXCR4_TARGETS if rec == "CXCR4" else []
        led = cf.evaluate_counterfactual_evidence_gate(
            s, rc, lig, rec, X_base, panel_genes, xy, labels, ti[s], ti[rc],
            lib_sizes, t_genes, e2_status="pass", e3_status="fail",
            radius_um=30.0, tile_size_um=200.0, n_perms=200, seed=42,
        )
        base_ledger_by_axis[(s, rc, lig, rec)] = led

    ccc_rows: list[pd.DataFrame] = []
    ledger_rows: list[dict] = []
    summary_per_pert: list[dict] = []

    # Cache source signal for CXCL12-rich fibroblast paracrine gate
    cxcl12_sig = X_base[:, gi_panel["CXCL12"]]

    for pid in pert_ids:
        hyp = TARGETING_HYPOTHESES[pid]
        ov_genes = [str(g) for g in npz[f"{pid}__genes"].tolist()]
        mean_lfc = npz[f"{pid}__mean_lfc"].astype(np.float64)
        lfc_seeds = npz[f"{pid}__lfc_seeds"].astype(np.float64)
        shift_mean = {g: float(v) for g, v in zip(ov_genes, mean_lfc)}

        t_types = hyp["target_cell_types"]
        s_types = hyp["source_cell_types"]
        w_unif = np.where(np.isin(labels_str, t_types), 1.0, 0.0)
        src_sig = cxcl12_sig if pid == "k562_cxcr4_kd" else None
        w_para = cf.compute_paracrine_exposure_weights(
            xy, labels_str, target_cell_types=t_types, source_signal=src_sig,
            source_cell_types=s_types, radius_um=30.0, norm_percentile=95.0,
        )

        # Primary modes at alpha=1.0 on 6-NN (with 200-perm wtt100 null) + alpha=0.5 & multiplicative check
        configs = [
            ("uniform_cell_type", w_unif, 1.0, "additive_bounded", "6nn", rows_6nn, cols_6nn, d_6nn, True),
            ("paracrine_gated_30um", w_para, 1.0, "additive_bounded", "6nn", rows_6nn, cols_6nn, d_6nn, True),
            ("uniform_cell_type", w_unif, 0.5, "additive_bounded", "6nn", rows_6nn, cols_6nn, d_6nn, False),
            ("paracrine_gated_30um", w_para, 1.0, "multiplicative_clipped", "6nn", rows_6nn, cols_6nn, d_6nn, False),
            ("paracrine_gated_30um", w_para, 1.0, "additive_bounded", "r30um", r30, c30, d30, False),
        ]

        print(f"[Exp C] {pid} (overlap={len(ov_genes)}/280, target={t_types})")
        n_nonzero_lr = sum(1 for g in {x for p in LR_PAIRS for x in p} if abs(shift_mean.get(g, 0.0)) > 1e-6)
        max_abs_lr = max((abs(shift_mean.get(g, 0.0)) for g in {x for p in LR_PAIRS for x in p}), default=0.0)

        for spatial_mode, w_vec, alpha, prop_mode, graph_name, rr, cc, dd, do_null in configs:
            X_cf, modified = cf.apply_counterfactual_shift(
                X_base, panel_genes, shift_mean, w_vec, alpha=alpha, mode=prop_mode  # type: ignore[arg-type]
            )
            df = cf.evaluate_counterfactual_ccc(
                X_base, X_cf, panel_genes, LR_PAIRS, xy, labels, types, rr, cc, dd,
                tile_size_um=100.0, compatibility="product", kernel="uniform",
                n_perms=200, seed=42, run_nulls=do_null,
            )
            df.insert(0, "pert_id", pid)
            df.insert(1, "counterfactual_mode", spatial_mode)
            df.insert(2, "alpha", alpha)
            df.insert(3, "propagate_mode", prop_mode)
            df.insert(4, "graph", graph_name)

            # Seed-level uncertainty on delta_M_exact and delta_Q for primary 6-NN alpha=1.0 runs
            if do_null:
                dm_seeds = []
                dq_seeds = []
                for si in range(lfc_seeds.shape[0]):
                    sh_s = {g: float(v) for g, v in zip(ov_genes, lfc_seeds[si])}
                    X_s, _ = cf.apply_counterfactual_shift(
                        X_base, panel_genes, sh_s, w_vec, alpha=alpha, mode=prop_mode  # type: ignore[arg-type]
                    )
                    df_s = cf.evaluate_counterfactual_ccc(
                        X_base, X_s, panel_genes, LR_PAIRS, xy, labels, types, rr, cc, dd,
                        run_nulls=False,
                    )
                    dm_seeds.append(df_s["delta_M_exact"].to_numpy())
                    dq_seeds.append(df_s["delta_Q"].to_numpy())
                dm_arr = np.stack(dm_seeds, axis=0)
                dq_arr = np.stack(dq_seeds, axis=0)
                df["delta_M_exact_seed_min"] = np.nanmin(dm_arr, axis=0)
                df["delta_M_exact_seed_max"] = np.nanmax(dm_arr, axis=0)
                df["delta_Q_seed_min"] = np.nanmin(dq_arr, axis=0)
                df["delta_Q_seed_max"] = np.nanmax(dq_arr, axis=0)

            ccc_rows.append(df)

            # AAAI E1-E4 ledger comparison for focal axes on primary 6-NN alpha=1.0 additive_bounded
            if graph_name == "6nn" and alpha == 1.0 and prop_mode == "additive_bounded":
                for s, rc, lig, rec in FOCAL_AXES:
                    t_genes = CXCR4_TARGETS if rec == "CXCR4" else []
                    base_led = base_ledger_by_axis[(s, rc, lig, rec)]
                    cf_led = cf.evaluate_counterfactual_evidence_gate(
                        s, rc, lig, rec, X_cf, panel_genes, xy, labels, ti[s], ti[rc],
                        lib_sizes, t_genes, e2_status="pass", e3_status="fail",
                        radius_um=30.0, tile_size_um=200.0, n_perms=200, seed=42,
                    )
                    row_match = df[(df["sender"] == s) & (df["receiver"] == rc) & (df["ligand"] == lig) & (df["receptor"] == rec)].iloc[0]
                    ledger_rows.append({
                        "evidence_status": cf.EVIDENCE_STATUS,
                        "pert_id": pid,
                        "counterfactual_mode": spatial_mode,
                        "sender": s,
                        "receiver": rc,
                        "ligand": lig,
                        "receptor": rec,
                        "delta_M_exact": float(row_match["delta_M_exact"]),
                        "delta_E": float(row_match["delta_E"]),
                        "Q_base": float(row_match["Q_base"]),
                        "Q_cf": float(row_match["Q_cf"]),
                        "delta_Q": float(row_match["delta_Q"]),
                        "z_wtt_Q_base": float(row_match.get("z_wtt_Q_base", np.nan)),
                        "z_wtt_Q_cf": float(row_match.get("z_wtt_Q_cf", np.nan)),
                        "e4_status_base": base_led.get("e4_status"),
                        "e4_status_cf": cf_led.get("e4_status"),
                        "e4_rho_base": base_led.get("e4_sender_count_rho", np.nan),
                        "e4_rho_cf": cf_led.get("e4_sender_count_rho", np.nan),
                        "e4_p_base": base_led.get("e4_sender_count_p", np.nan),
                        "e4_p_cf": cf_led.get("e4_sender_count_p", np.nan),
                        "mde_z_base": base_led.get("mde_z", np.nan),
                        "mde_z_cf": cf_led.get("mde_z", np.nan),
                        "lambda_base": int(base_led.get("reporting_ceiling_lambda", 0)),
                        "lambda_cf": int(cf_led.get("reporting_ceiling_lambda", 0)),
                        "delta_lambda": int(cf_led.get("reporting_ceiling_lambda", 0)) - int(base_led.get("reporting_ceiling_lambda", 0)),
                    })

        # Summarize strongest shifts for this perturbation
        prim_u = ccc_rows[-5]  # uniform alpha=1.0 additive 6nn
        prim_p = ccc_rows[-4]  # paracrine alpha=1.0 additive 6nn
        max_dq_u = float(np.nanmax(np.abs(prim_u["delta_Q"]))) if np.any(np.isfinite(prim_u["delta_Q"])) else 0.0
        max_dq_p = float(np.nanmax(np.abs(prim_p["delta_Q"]))) if np.any(np.isfinite(prim_p["delta_Q"])) else 0.0
        max_dm_u = float(np.nanmax(np.abs(prim_u["delta_M_exact"]))) if np.any(np.isfinite(prim_u["delta_M_exact"])) else 0.0
        summary_per_pert.append({
            "pert_id": pid,
            "n_overlap_panel_genes": len(ov_genes),
            "n_nonzero_lr_genes": int(n_nonzero_lr),
            "max_abs_lr_gene_lfc": round(float(max_abs_lr), 4),
            "max_abs_delta_M_exact_uniform": round(max_dm_u, 5),
            "max_abs_delta_Q_uniform": round(max_dq_u, 5),
            "max_abs_delta_Q_paracrine": round(max_dq_p, 5),
            "n_cells_targeted_uniform": int(w_unif.sum()),
            "n_cells_pos_paracrine": int((w_para > 0).sum()),
            "mean_w_paracrine_among_target": round(float(w_para[w_unif > 0].mean()), 4),
            "rationale": hyp["rationale"],
        })

    all_ccc = pd.concat(ccc_rows, ignore_index=True)
    all_ledger = pd.DataFrame(ledger_rows)

    ccc_csv = OUT_DIR / "exp_c_counterfactual_ccc.csv"
    led_csv = OUT_DIR / "exp_c_evidence_ceiling_comparison.csv"
    sum_json = OUT_DIR / "exp_c_summary.json"
    all_ccc.to_csv(ccc_csv, index=False)
    all_ledger.to_csv(led_csv, index=False)

    n_ceiling_changed = int((all_ledger["delta_lambda"] != 0).sum()) if len(all_ledger) > 0 else 0
    summary = {
        "experiment": "Phase 2 Experiment C - Counterfactual CCC + AAAI Evidence Gate Propagation",
        "evidence_status": cf.EVIDENCE_STATUS,
        "disclaimer": (
            "All shifts represent model-predicted intracellular expression changes propagated onto "
            "fixed Breast Xenium geometry. They are NOT experimentally measured signaling changes."
        ),
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "n_ccc_rows": int(len(all_ccc)),
        "n_ledger_comparisons": int(len(all_ledger)),
        "n_lambda_ceiling_changes": n_ceiling_changed,
        "seeds_used": seeds,
        "per_perturbation": summary_per_pert,
        "outputs": {
            "ccc_csv": str(ccc_csv),
            "ledger_csv": str(led_csv),
        },
    }
    with open(sum_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== [Exp C] DONE in {summary['wall_seconds']}s ===")
    print(f"  CCC rows: {len(all_ccc)} -> {ccc_csv}")
    print(f"  Ledger rows: {len(all_ledger)} (ceiling changes: {n_ceiling_changed}) -> {led_csv}")


if __name__ == "__main__":
    main()
