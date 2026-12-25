# Methodology Gap Analysis

**Audit Date:** 2026-12-25  
**Scope:** Full repository (`framework-v1` @ `8a9d8ea`, Breast Xenium, PDAC v1–v3, Chain v1, Model Dev v1–v2, `framework/`, `scGPT`, `GraphSAGE`, `framework-v2` worktree inspection)

---

## 1. Critical Methodological Issues Identified & Cycle 1 Status

| # | Gap / Weakness | Where Found | Severity | Cycle 1 Resolution |
|---|---|---|---|---|
| **G1** | **Score-form mismatch:** Original Breast paper compared additive `C = (Lbar_s + Rbar_r)/2` against multiplicative edge score `E = mean(L_i * R_j)` | `src/spatial_null.py`, `src/run_spatial_edge_null.py` | **Critical** | Fixed: shared dyadic `S(i,j,L,R)` used for both `M_exact` and `E` (`dyadic_ccc.py`). |
| **G2** | **Autocrine self-loop bias in `M_ss`:** Earlier matched baseline `M_legacy = Lbar_s * Rbar_s` includes `i == j` self-pairs while graph `G` excludes self-loops, biasing `Q_ss = E_ss / M_legacy` downward whenever `L` and `R` are cis-co-expressed | `src/pdac/phase1_matched_baseline.py`, `framework/src/ccc_audit/scores.py` | **High** | Fixed: closed-form `O(N)` `M_exact` excludes `i == j` (`test_self_loop_bias_exact_vs_legacy`, `test_complete_graph_exact_identity` PASS). |
| **G3** | **Conflated null hypothesis:** Global cell-type label permutation destroys BOTH type-specific expression differences AND spatial cell-type layout simultaneously. Low `M` also produces denominator-driven `Q > 1` spikes even when `z_E < 0` (e.g., `epithelial→fibroblast CXCL12→CXCR4` `Q=2.69, z_E=-5.25`) | `src/pdac/ccc_audit.py`, `results/pdac/phase1/` | **Critical** | Fixed: 4 separated nulls (`global_label`, `within_type_expr`, `block_label`, `within_type_tile_expr`). `M_exact` is strictly invariant under `within_type_expr`. |
| **G4** | **No distance-weighted dyadic scoring** on Breast Xenium | `src/spatial_edge_score.py`, `src/run_multi_axis_expansion.py` | **Medium** | Fixed: `uniform`, `exp(-d/l)`, `1/(1+d/l)` kernels with identical `S(i,j,L,R)`. |
| **G5** | **Radius-sweep z-score inflation misinterpreted in early dashboard:** `z_E` grows monotonically with radius (`36.2 → 83.7` at `15 → 300 µm`) due to edge-count growth (`560 → 83,580`) shrinking null SD, not stronger local signaling | `results/multi_axis_expansion/`, `results/distance_decay_horizon/` | **High** | Repaired: side-by-side tracking of `z_E (global)`, `Q`, `wt_ratio_z`, and `wtt100_ratio_z` across radii (`15–200 µm`) & k-NN (`4–30`). |
| **G6** | **Legacy p-value `mean(null >= obs) = 0`** entered BH as `0`, causing 3 BH flips on Breast `extra` and 4,530 BH flips on PDAC | `src/spatial_null.py`, `src/run_spatial_edge_null.py` | **High** | Enforced add-one `(k+1)/(n_valid+1)` as primary throughout Cycle 1; legacy retained only for exact reproduction checks. |
| **G7** | **Optical/segmentation spillover confounding:** `model-v2` found 23% [17%, 26%] excess CAF-marker RNA in touching macrophages, falsifying the CAF→macrophage GNN cross-type lead | `model_dev/reports/MODEL_REPORT_v2.md` | **Critical** | Added distance-ring check (`(0,12]`, `(12,30]`, `(30,60] µm`) in Breast Xenium; full spillover-free receiver-contrast model exists in `framework_v2/contrast.py`. |
| **G8** | **Targeted panel vs foundation-model contract mismatch:** Breast Xenium has 280 genes (median 46 detected/cell = 4.6% of CellGemma's 1,000 prompt slots; 1.41% of 19,881 vocab). Naive zero-padding would fabricate unmeasured genes | `experiments/cellgemma/panel_compatibility_audit.json` | **Critical** | Documented as `INCOMPATIBLE` for direct Xenium→CellGemma; Stage 2B/3 plan restricts CellGemma/State ST/Stack perturbation benchmarks to valid whole-transcriptome data. |
| **G9** | **Single-sample pseudoreplication risk in Breast Xenium:** 7,163 cells from 2 FOVs of one sample are spatially autocorrelated, NOT 7,163 independent replicates. Margin-vs-core split is internal consistency, not replication | `src/run_cross_fov_replication.py`, `data/processed/xenium_breast_baseline.h5ad` | **Critical** | Explicitly labeled as within-sample diagnostic; multi-patient inference anchored on PDAC (13 tumours) and future multi-patient breast Xenium validation. |
| **G10** | **Marker-gene coverage gap in Breast Xenium:** Only 8/16 genes in `pipeline.py:MARKERS` exist in the 280-gene panel; `PDCD1` detected in only 5/7,163 (0.07%) cells | `experiments/cellgemma/panel_compatibility_audit.json`, `results/gene_detection_diagnostic.csv` | **High** | Documented; Leiden-consensus vs per-cell marker sensitivity run alongside sparse-gene detection metrics. |
| **G11** | **Unfair scGPT GraphSAGE link-prediction framing:** Existing `scgpt_step2` computes undirected cosine similarity between cell embeddings (identical across all LR pairs sharing `(s,r)`) and compares against directed LR-specific `edge_z_score` | `src/scgpt_step2_embedding_comm_score.py` | **High** | Flagged in audit; future Phase 3 evaluation must use identical train/test splits and LR-aware or cell-state prediction probes. |
| **G12** | **Cohort overlap in Phase B hypoxia survival claim (CRITICAL):** `framework-v2` git log `d62f3a9` states `GSE28735 is a subset of GSE62452`. Therefore `framework-v1` Phase B's pooled HR (`1.383`, 107 patients) double-counts patients | `git log framework-v2` (`d62f3a9`) | **Critical** | Flagged prominently in `docs/plos_readiness.md`, `docs/reproducibility.md`, and `research/research_audit.md`; do NOT cite Phase B pooled HR without auditing `d62f3a9` / `GSE57495`. |

---

## 2. Unresolved Gaps Requiring Next Cycles

1. **Multi-tool harmonized CCC benchmark:** Complete `Squidpy`, `LIANA+`, `SpatialDM`, `COMMOT` (and `CellChat` if R installed) on identical LR catalogue and matched semi-synthetic + real datasets (`framework-v2` Phase 5 stopped from memory pressure).
2. **External multi-patient breast spatial validation:** Acquire a public multi-patient breast Xenium/CosMx dataset to move Breast findings from single-sample diagnostic to cross-patient replication.
3. **Whole-transcriptome perturbation validation of CellGemma / Arc State ST / Arc Stack:** Requires approved ≥ 24 GB VRAM GPU (`docs/gpu_cost_plan.md`).
4. **Spillover-free transcriptomic validation:** Integrate the matched-stratum receiver-response contrast (`framework_v2/contrast.py`) into the unified package.
5. **Packaging & open-science release:** Unify `dyadic_ccc`, `ccc_audit`, and `cellalibi` into a single installable `spatialccc` package with root OSI license, CI, and Zenodo archive.
