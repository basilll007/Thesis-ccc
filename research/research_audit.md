# Complete Repository & Cycle 1 Scientific Audit

**Audit Date:** 2026-12-25  
**Base Commit:** `framework-v1` @ `8a9d8ea`  
**Active Research Branch:** `plos-research-v1`  
**Inventory Table:** [`research/experiment_inventory.csv`](experiment_inventory.csv)

---

## 1. Repository Architecture Summary

The repository spans **five sequential research generations** plus one untracked/parallel worktree (`framework-v2`):

1. **Breast Xenium Prototype v0 (`src/`):** 10x Genomics Xenium V1 Human Breast 2-FOV (`7,163 × 280`, CC BY 4.0). Includes QC, Leiden clustering, coarse marker labels (`epithelial` 5,355, `fibroblast` 1,398, `immune` 361, `endothelial` 49), 6-NN Squidpy graph (`42,978` directed edges, 0 self-loops, median distance `11.41 µm`), 4 LR axes, `scGPT` zero-shot embeddings (`models/scgpt_whole_human`), and `GraphSAGE` link-prediction experiments.
2. **PDAC CosMx Audits v1–v3 (`src/pdac/`):** Mendeley PDAC-SMI CosMx (`16 sections / 13 tumours`, CC BY 4.0). Introduced first-pass `C/M/E/Q` decomposition (`phase1_matched_baseline.py`), p-value convention audit (`phaseA`), protein-guided & consensus T labels (`phaseB`), constrained block/distance nulls (`v3_phase1`), simulation calibration (`v3_phase2`), block-bootstrap & mixed models (`v3_phase3`), GSE310352 consistency (`v3_phase4`: 8 slides, 632,260 cells), and GSE277783 Visium metastasis programs (`v3_phase5`: 13 paired patients).
3. **Multi-Hop Chain & Neighbourhood Modelling (`src/chain/`, `model_dev/`):** Same-type neighbours dominate cell-state prediction (`delta R2 = 0.141` tumour classical; `44/44` chains unsupported, power `≤ 0.04`). GPU `GraphSAGE` does not beat XGBoost (`+0.0025 [-0.013, 0.015] R2`). **Crucial falsification (`model-v2`):** CAF→macrophage cross-type lead is **`EXPLAINED_BY_SPILLOVER`** (23% [17%, 26%] excess CAF-marker RNA in touching macrophages).
4. **Translational Track (`src/translational/`, `results/translational/`):** TCGA (`141` patients) / CPTAC (`129` patients) survival — `0/9` signatures pass adjusted BH `q < 0.05` (hypoxia HR `1.32`, `q = 0.078`). **CRITICAL OVERLAP FLAG:** `framework-v2` git log commit `d62f3a9` records `GSE28735 is a subset of GSE62452`. Therefore `framework-v1`'s Phase B pooled HR (`1.383`, 107 patients) must **not** be cited without auditing that overlap and checking the `GSE57495` confirmation!
5. **Packaged Frameworks (`framework/`, worktree `F:/Thesis-framework-v2`):** `ccc_audit` v0.1.0 (10/10 tests pass, full U5-a `74,793` cells in `3.10 s` / `< 220 MB` RAM) and `cellalibi` v0.2.1 (`framework-v2` worktree; partial Phase 5 multi-tool benchmark interrupted by system memory pressure).

---

## 2. Environment & Hardware Verified

- **CPU:** AMD Ryzen 9 8940HX (16C / 32T); **RAM:** 31.1 GB total (~12.7 GB free)
- **GPU:** NVIDIA GeForce RTX 5060 Laptop GPU (**8,151 MiB VRAM**, ~6,339 MiB free)
- **Disk (`F:`):** 301.3 GB free
- **Primary Env (`thesis-model`):** Python 3.11.18, PyTorch `2.11.0+cu128`, Scanpy `1.11.5`, AnnData `0.12.19`, SciPy `1.17.1`, scikit-learn `1.9.1`, XGBoost `3.2.0`, pytest `9.2.0`.
- **Legacy Env (`thesis-spatial-ccc`):** Python 3.11.10, Scanpy `1.10.3`, Squidpy `1.6.5`, LIANA `1.5.1` (no pytest).

---

## 3. Verified Non-Destructive Reproduction Check (Cycle 1)

Artifact: [`results/provenance/reproduction_check.json`](../results/provenance/reproduction_check.json)

- **Breast Xenium 6-NN (`paper22` vs `breast_matched_baseline_paper22.csv` & `spatial_edge_null.csv`, 500 perms, `default_rng(42)`):** **PASS** (`< 1e-8`)
  - Max abs diff `comp_obs`: `4.44e-16`, `comp_z`: `3.55e-14`, `comp_p_plus1`: `7.20e-17`
  - Max abs diff `matched_legacy_obs`: `1.78e-15`, `edge_obs`: `1.42e-14`, `edge_z`: `6.75e-14`, `edge_p_legacy`: `0.0`
- **Breast Xenium 15 µm 4-Axis (`multi_axis_summary.csv`, 200 perms, `RandomState(42)`):** **EXACT MATCH (4/4)**
  - `CXCL12→CXCR4 (fib→imm)`: `z = 36.20`, `p_legacy = 0.000`, `p_plus1 = 0.0050`
  - `PTN→SDC4 (fib→epi)`: `z = -1.36`, `p_legacy = 0.920`, `p_plus1 = 0.9204`
  - `CD86→CTLA4 (imm→imm)`: `z = 3.56`, `p_legacy = 0.035`, `p_plus1 = 0.0398`
  - `CD274→PDCD1 (epi→imm)`: `z = 0.00`, `p_legacy = 1.000`, `p_plus1 = 1.0000`

---

## 4. Cycle 1 Phase 1 Key Results — Disentangled Matched Dyadic CCC (Breast Xenium, 64 Interactions)

Artifacts: [`results/benchmark_summary.csv`](../results/benchmark_summary.csv), [`experiments/matched_ccc_baseline/outputs/`](../experiments/matched_ccc_baseline/outputs/)

### 4.1 Summary Across Graph & Annotation Settings
| Setting | Evaluated | Global `C` sig | Global `M_exact` sig | Global `E` sig | Global `Q` sig | `within_type_expr` `Q` BH-sig | `within_type_tile_100µm` `Q` BH-sig | `exp(15µm)` `wt` `Q` BH-sig | Local Beyond Zonation | Zonation Only | Expr Only | Max Self-Loop Bias |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `6nn_marker` | 64 | 30 | 22 | 12 | 6 | 9 | **5** | 7 | **8** | 4 | 15 | **2.04%** |
| `15um_marker` | 64 | 30 | 22 | 14 | 12 | 7 | **0** | 5 | **6** | 2 | 15 | **2.04%** |
| `6nn_leiden` | 36 | 19 | 15 | 9 | 3 | 6 | **0** | 4 | **4** | 2 | 11 | **0.16%** |

### 4.2 Critical Biological & Methodological Findings
1. **Headline `CXCL12→CXCR4 (fibroblast→immune)` is expression compatibility + regional zonation, NOT touching-cell coupling:**
   - 6-NN: `M_exact z = +67.37`, `E z = +29.51`, `Q = 1.288`, `glob Q z = +0.45` (`p = 0.317`), `wt Q z = +6.03` (`q_BH = 0.012`), **`wtt100 Q z = +1.25` (`q_BH = 0.584`)**.
   - Distance ring: touching `(0,12] µm` **`Q = 1.015`** (sender fold `1.005`, receiver fold `1.000`), near `(12,30] µm` `Q = 1.302`, distal `(30,60] µm` `Q = 1.285`.
   - Radius sweep (`15 → 200 µm`): global `z(E)` inflates monotonically `35.34 → 73.64` (edge-count growth `560 → 83,580`), whereas `Q` stays flat (`1.17 → 1.21`) and `wtt100 z(Q)` is negative (`-1.69`) at contact (`15 µm`).
2. **Top remaining `local_spatial_coupling_beyond_zonation` hits show classic optical-spillover directionality:**
   - `epithelial→fibroblast CXCL12→CXCR4` (`Q = 2.691`, `wtt100 z = +6.36, q_BH = 0.027`): **epithelial sender `CXCL12` is `2.16×` higher** at touching `(0,12] µm` (falling to `1.94×` at `12–30 µm`, `1.55×` at `30–60 µm`), while receiver `CXCR4` is `0.89×`. Fibroblasts are the high-`CXCL12` type (`60.5%` vs `6.2%` detected) — signature matches fibroblast→epithelial transcript bleed.
   - `epithelial→fibroblast PTN→SDC4` (`Q = 1.862`, `wtt100 z = +5.13, q_BH = 0.027`): **fibroblast receiver `SDC4` is `1.67×` higher** at touching `(0,12] µm` (falling to `1.50×` at `12–30 µm`, `1.36×` at `30–60 µm`), while sender `PTN` is `0.98×`.
   - Consistent across `product`, `geom_mean`, and `co_detection` compatibility modes and across `0/20/50 µm` boundary-exclusion margins.
3. **`CD86→CTLA4 (immune→immune)` does not survive matched within-type coupling tests:**
   - `6-NN`: `Q = 1.163`, `wt z = +0.38`, `wtt100 z = +0.11`. `15 µm`: `Q = 1.291`, `wt z = +0.55`, `wtt100 z = +0.18` (`p = 0.413`).
4. **Physical opportunity cleanly separates from expression:**
   - Homotypic enrichment: `endothelial→endothelial` `OR = 13.70`, `immune→immune` `OR = 7.60`, `fibroblast→fibroblast` `OR = 2.87`; `fibroblast→immune` `OR = 2.30`.
   - Tumor–stroma segregation: `epithelial→fibroblast` `OR = 0.36`, `epithelial→immune` `OR = 0.21`.
5. **Exact self-loop bias repair (`M_legacy - M_exact`):**
   - Peaks at **`-2.04%`** (`endothelial CD86→CTLA4`) and **`+1.93%`** (`endothelial PTN→SDC4`) for rare endothelial cells (`n = 49`), matching theoretical $O(1/(n_s - 1))$ scaling.

---

## 5. Foundation-Model Audit Summary

- **Breast Xenium 2-FOV (`280` genes, median `46` detected/cell):**
  - `scGPT`: `274/280` (`97.86%`) direct overlap; prior baseline **negative** (silhouette `0.1359` vs PCA `0.1476`; GraphSAGE link-pred AUC `0.7011` vs PCA `0.9786`).
  - `CellGemma`: **INCOMPATIBLE directly** (`1.41%` of `19,881` vocab; `4.6%` median fill of `1,000` prompt slots; no `ExpressionDecoder`; local 8 GB VRAM insufficient for `bfloat16` ~15–16 GB). See [`experiments/cellgemma/compatibility_matrix.md`](../experiments/cellgemma/compatibility_matrix.md).
  - `Arc State` / `Arc Stack`: Audited specs, licenses (`CC BY-NC-SA 4.0` / non-commercial weights), and VRAM requirements. See [`experiments/arc_models/compatibility_matrix.md`](../experiments/arc_models/compatibility_matrix.md).
