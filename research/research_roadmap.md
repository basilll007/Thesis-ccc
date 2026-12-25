# Research Roadmap Toward PLOS Computational Biology

**Date:** 2026-12-25  
**Guiding Principle:** Earn complexity sequentially — do not adopt foundation models or GNNs unless controlled experiments demonstrate incremental predictive or biological value beyond matched interpretable baselines.

---

## Completed Foundation (Historical + Cycle 1)
- **Historical (`framework-v1` & merged branches):** Breast Xenium prototype & 6-NN/15-µm audits; PDAC CosMx v1–v3 (16 sections, 13 tumours, constrained nulls, power calibration, GSE310352 consistency); Chain v1 (neighbourhood prediction & chain power failure); Model Dev v1–v2 (ridge/XGBoost/SAGE, **23% spillover** falsification); `ccc_audit` v0.1.0 package (10/10 tests); `model_dev` (20/20 tests).
- **Cycle 1 (`plos-research-v1`):** Exact matched dyadic framework (`M_exact` self-loop repair, 4 separated nulls, distance kernels, compatibility modes, boundary/annotation/spillover checks), 12/12 unit tests, non-destructive reproduction check, CellGemma/Arc compatibility matrices, GPU cost plan, PLOS readiness gap analysis.

---

## Cycle 2 — Harmonized External-Tool Benchmark & Overlap Audit (CPU / Local GPU, \$0)
1. **Resolve Phase B hypoxia overlap:** Inspect `framework-v2` commit `d62f3a9` (`GSE28735 ⊂ GSE62452`) and `GSE57495` confirmation; issue corrected translational status before writing any manuscript text touching survival.
2. **Finish harmonized multi-tool CCC benchmark:** Compare `dyadic_ccc` (`M_exact`, `Q`, `within_type_expr`, `within_type_tile_expr`), `Squidpy`, `LIANA+`, `SpatialDM`, and `COMMOT` on identical LR pairs across (a) planted contact vs zonation vs spillover semi-synthetic tissues and (b) Breast Xenium + PDAC U5-a (using memory-safe per-tool subprocesses).
3. **Package consolidation (`spatialccc`):** Decide whether to extend `framework-v2`'s `cellalibi` v0.2.1 or merge `dyadic_ccc` into a unified `src/spatialccc` layout with root `pyproject.toml`, MIT/Apache-2.0 license, CLI, and synthetic GitHub Actions CI.

## Cycle 3 — External Multi-Patient Breast Spatial Validation (CPU / Local GPU, \$0)
1. Acquire a public multi-patient breast cancer single-cell spatial cohort (e.g., 10x Xenium or GEO breast tumour tissue microarray with patient IDs and CC BY / public terms).
2. Run the exact locked `dyadic_ccc` + spillover-free receiver-contrast protocol with **patient** as the unit of inference, evaluating `CXCL12–CXCR4`, `CD86–CTLA4`, `PTN–SDC4`, and `CD274–PDCD1` (plus panel-wide LR catalogue with BH FDR).

## Cycle 4 — Foundation-Model Smoke Tests & Controlled Evaluation (Pending Approval, ~\$1–\$16)
1. **Local / Free-tier Stage 2A:** `Arc State SE-600M` embedding inference smoke test on PDAC U5-a (960 genes) and Breast Xenium (280 genes) using patient-grouped CV vs raw/PCA/scGPT.
2. **Approved Cloud Stage 2B:** `google/cellgemma-e4b` (`bfloat16`, RTX 4090 / L40S, est. \$0.80–\$2.50) + official `ExpressionDecoder` on a **valid whole-transcriptome perturbation dataset** (e.g., Tahoe-100M breast cell line).
3. **Stage 3 (Only if Stage 2A/2B pass):** Align CellGemma, Arc State `ST`, and Arc Stack on shared whole-transcriptome perturbation benchmarks; propagate predicted ligand/receptor fold-changes as **counterfactual hypotheses** into `dyadic_ccc`.

## Cycle 5 — Manuscript Drafting & Submission Package
1. Draft full *PLOS Computational Biology* manuscript (*"Disentangling Expression Compatibility and Spatial Opportunity in Cell–Cell Communication Inference"*).
2. Populate verified claims-evidence matrix, Methods with exact equations, Data/Code Availability Statement, Zenodo-archived release DOI, and reviewer-rebuttal appendices.
