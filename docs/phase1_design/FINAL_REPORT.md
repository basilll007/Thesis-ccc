# Milestone 1 Final Report — Initialization, Multi-Agent Audit & Phase 1 Research Design

**Researcher:** Basil Ebinesar (MS in Applied Artificial Intelligence, Purdue University Northwest)
**Principal Research Coordinator:** Antigravity (Gemini 4 Neon)
**Orca Orchestration Run:** `run_118e4d098523`
**Date:** 2026-12-26
**Status:** Stopped at Research-Design Milestone for Director Review (Zero Model Training / Zero GPU Consumed)

---

## 1. Scientific Question Investigated
Whether spatially resolved transcriptomics (primarily 10x Xenium, with PDAC as a separate non-pooled comparative context) can distinguish tumor neighborhoods consistent with **immune exclusion** from infiltrated neighborhoods exhibiting molecular evidence consistent with **immune suppression**, and identify spatially supported ligand–receptor pathways associated with these phenotypes — grounded in a rigorous, interpretable, reproducible Phase 1 baseline.

## 2. Methods Evaluated
Four specialist tracks were independently designed and critically compared:
- **Track A — Calibrated Spatial Biostatistics (Claude Code):** Continuous two-axis `(E, S)` neighborhood scoring (geometric exclusion `E` vs. molecular suppression `S`), patient-level independence testing, mandatory `NOT_TESTABLE` routing, mechanism-matched scale ladder (`Delaunay / <=15–20 µm`, `20`, `30`, `40`, `65`, `100`, `150 µm` + capped `6-NN`), `M_exact`/`Q` decomposition, `block200` zonation-preserving null, spillover controls, BH multiplicity across the full axis × pair × radius family, and `MDE` power floors.
- **Track B — Traditional Machine Learning & Data Engineering (Codex):** Strict data contract, pre-transform target-gene masking, blinded adjudication / disjoint surrogate hierarchy, nested patient-grouped `StratifiedGroupKFold`, patient-weighted `AUPRC` + calibration, progressive baselines (`Prevalence` -> `Technical-only Ridge` -> `L2 Logistic` -> `Elastic Net` -> `RF` -> `Shallow XGBoost`), and spatially eroded blocks for `n = 1` exploratory demos.
- **Track C — Spatial Graphs & Deep Learning (GitHub Copilot):** Boundary-contact / filtered Delaunay vs. mesoscale radius graphs, ranking of `GraphSAGE`, `GCN`, `GAT`, `GIN`, and graph transformers, with a strict stop-rule deferring deep learning until multi-patient data, non-circular labels, and CPU tabular/DeepSets baselines are established.
- **Track D — Independent Quality Assurance (Freebuff + Antigravity):** Independent audit of reproducibility, claims-evidence integrity (`E01–E31`, `C01–C18`), statistical/ML/DL leakage hazards, and verification of executable baselines.

## 3. Experiments Successfully Completed (Non-Destructive Audits & Verification Only)
No model training or GPU allocation was performed. The following non-destructive verification checks executed cleanly:
1. **Orca Multi-Agent Initialization & Peer Messaging:** Established `run_118e4d098523` with 6 tasks (`T1`–`T5`, `T5a`), verified live bidirectional Orca communication with Claude, Codex, and Copilot, and empirically characterized Freebuff's pull-only terminal integration.
2. **Harmless Supervised Worker Handoff & Recovery Drill (`task_699c99036651`):** Verified Stage 1 checkpoint (`codex/gpt-6-luna`), confirmed `worker-stop` fencing (`ptyKilled: true`, `liveness: exited`), reassigned via `worker-start --retry-of` to `claude/claude-haiku-5-5`, preserved Stage 1 data, verified exact SHA-256 & row count match (`verified_match: true`), and settled via `worker_done`.
3. **Independent Permutation Audit of Provisional Baseline (`results/baseline_20261226/`):** Re-executed `src/baseline/train_niche_baseline.py` under patient-level label permutations (Claude: `1,740/2,000` valid draws, seed `0`; Antigravity: `430/500` valid draws, seed `42`).
4. **Repository & Dataset Audit (`docs/ml_baseline_02/audit.py`):** Deterministic inventory confirming absence of local `data/` directory and checking derived CSV/JSON artifacts (`0` scan errors).
5. **Baseline Contract Unit Test Suite:** `python3 -m pytest tests/test_baseline_contracts.py -q` (`8/8` passed in `0.14 s`).

## 4. Quantitative Results (Audits & Verified Prior Constraints)
- **Provisional Baseline Audit (`results/baseline_20261226/metrics.csv`, `n = 13` PDAC tumours, 6 features, treatment-status target):**
  - Reported: `mean ROC AUC = 0.8333`, `mean AP = 0.8611`, `mean balanced accuracy = 0.4722`.
  - Claude permutation null (`1,740` valid draws, seed `0`): `null AUC = 0.509 ± 0.241`, `P(null >= 0.833) = 0.126`; observed balanced accuracy `0.472 < null 0.509`.
  - Antigravity independent reproduction (`430` valid draws, seed `42`): `null AUC = 0.5112 ± 0.2487`, `add-one p = 0.1392`; `null balanced accuracy = 0.5129 ± 0.1636`, `add-one p = 0.6520`.
- **Verified Prior Constraints Inherited from Repository:**
  - Breast Xenium 2-FOV: `7,163` cells, `280` genes (median `46` detected/cell), `n = 1` patient; `CD274` detected in `0.74%` (`53/7,163`), `PDCD1` in `0.07%` (`5/7,163`), `TGFB1/TGFBR1/2` absent.
  - PDAC CosMx: `16` sections / `13` tumours, `960` genes; `Q` audit has `0%` power at ~25 T cells; `42–88%` false positives from 200 µm zonation under all nulls except `block200`; max pooled `Q` power `0.33`; CAF-to-macrophage touching spillover `+23% [17%, 26%]`; `GraphSAGE - XGBoost = +0.0025 [-0.013, 0.015] R²` (external `+0.014` vs `+0.072`).
- **Handoff Drill Artifact (`results/baseline_lr_ranked.csv`):** SHA-256 `12f6052452fd8876168286e268dd2e74ec452ce85adc0846cdf05c0ec8a99451`, `22` data rows — exact 3-way match (Codex, Claude, Antigravity).

## 5. Statistical Evidence & Uncertainty
- **Established evidence:** `results/baseline_20261226/` is statistically indistinguishable from chance (`p = 0.126–0.139`, balanced accuracy below chance) and must not be cited as a scientific baseline.
- **Statistical association (inherited):** Spatial co-expression scores at 65–200 µm are heavily confounded by zonation (`42–88%` FPR) and at contact distances by spillover (`+23%`); `n = 1` Breast 2-FOV provides zero patient-level statistical uncertainty.
- **Computational prediction:** No new Phase 1 predictive models were fit during this brainstorming milestone.

## 6. Biological Interpretation
- **Biological hypothesis (untested on new Phase 1 data):** Immune exclusion and immune suppression are modeled as two potentially independent dimensions — geometric exclusion (`E`) and molecular suppression (`S`) — rather than a forced binary contrast. `65 µm` (~4–8 cell diameters, `13,273 µm²`) corresponds to a mesoscale/diffusible niche (e.g., chemokine gradients), whereas membrane-contact interactions (`CD274–PDCD1`, `CD86–CTLA4`) require cell-boundary apposition (`<= 15–20 µm`).
- **Epistemic boundary:** RNA proximity and co-detection cannot confirm protein expression, receptor binding, pathway activation, functional suppression, or clinical treatment benefit.

## 7. Negative Findings
1. **Provisional baseline ROC AUC 0.833 is chance noise** (`p = 0.126–0.139`, balanced accuracy `0.472` below chance) on the wrong target (treatment status).
2. **No raw Xenium or CosMx datasets are present on this MacBook** (`data/` missing locally), blocking immediate execution.
3. **Documented Breast Xenium 2-FOV (`n = 1` patient) is unsuitable for patient-level generalization** and severely sparse/missing for checkpoint and TGFB axes.
4. **Prior GNN (`GraphSAGE`) failed to outperform XGBoost** (`+0.0025 R²`, CI crossing zero) and failed external transfer; deep learning is unjustified as an initial Phase 1 default.
5. **Pre-existing `FINDINGS.md` pooled Phase B hypoxia survival HR (`1.383`) is invalid** due to `GSE28735 ⊂ GSE62452` donor double-counting (Claim `C17` withdrawn).

## 8. Limitations & Threats to Validity
- **Circularity:** No independent pathology/protein immune-exclusion labels exist locally; expression-derived cell-type calls create residual circularity even after pre-transform gene masking.
- **Eligibility-label confound:** Filtering out low-T-cell neighborhoods deletes immune-excluded/desert regions (mitigated by mandatory `NOT_TESTABLE` routing).
- **Power ceiling:** Small sample sizes (`n = 13` PDAC tumours; low T-cell counts in many sections) mean many L–R axes will legitimately yield `NOT_TESTABLE` or underpowered nulls under zonation-safe nulls (`block200`).
- **Orchestration/infrastructure limits:** Freebuff is pull-only (no Orca push-wake); Windows Ryzen 9 / RTX 5060 is not paired in Orca; autonomous coordinator failover daemon is not active (state-persisted manual/backup-coordinator recovery only); `.venv` lacks `torch`, `torch_geometric`, `xgboost`, `lightgbm`, `lifelines`, and `pytest`.

## 9. Independent Validation Results
- Antigravity independently verified Claude's permutation test, Codex's `audit.py`, the Codex -> Claude handoff drill SHA-256, and `tests/test_baseline_contracts.py` (`8/8` pass).
- Freebuff completed a 9-file independent audit in `publication/reviews/`. Coordinator QA caught a factual error in Freebuff's `EXPERIMENTAL_RISK_REGISTER.md` (`MR-3`, `MR-9`, `LR-7` misattributed `960` PDAC CosMx genes to the `280`-gene Breast Xenium panel), logged in `DECISION_LOG.md` (`D08`) and `VALIDATION_REPORT.md`.

## 10. Files & Reproducible Execution Commands
**Key Milestone 1 Artifacts Created:**
- Protocol & Coordination (`docs/phase1_design/`): `RESEARCH_PROTOCOL.md`, `TASK_REGISTRY.json`, `AGENT_STATUS.json`, `DATA_MANIFEST.json`, `EXPERIMENT_REGISTRY.json`, `DECISION_LOG.md`, `VALIDATION_REPORT.md`, `HANDOFF.md`, `FINAL_REPORT.md`, `handoff_drill_checkpoint.json`
- T1 Claude Biostats: `docs/phase1_design/claude_biostats_proposal.md`
- T2 Codex ML & Data Contract: `docs/ml_baseline_02/` (`DATASET_AUDIT.md`, `DATA_CONTRACT.md`, `FEATURE_DICTIONARY.md`, `ML_EXPERIMENT_PLAN.md`, `CROSS_VALIDATION_PROTOCOL.md`, `DATA_LEAKAGE_RISK_REGISTER.md`, `COMPUTE_REQUIREMENTS.md`, `HANDOFF_CODEX.md`, `audit.py`, `evidence.json`)
- T3 Copilot Spatial Graph / DL: `docs/phase1_design/copilot_gnn_proposal.md`
- T4 Freebuff QA Audit: `publication/reviews/` (9 markdown files incl. `INDEPENDENT_SCIENTIFIC_REVIEW.md`, `EXPERIMENTAL_RISK_REGISTER.md`, `REPRODUCIBILITY_CHECKLIST.md`, `HANDOFF_FREEBUFF.md`)

**Reproducible Commands Executed:**
- `python3 -B docs/ml_baseline_02/audit.py`
- `python3 -m pytest tests/test_baseline_contracts.py -q`
- `shasum -a 256 results/baseline_lr_ranked.csv && wc -l results/baseline_lr_ranked.csv`
- `orca orchestration task-list --environment local --run run_118e4d098523 --json`
- `orca orchestration worker-list --environment local --run run_118e4d098523 --json`

## 11. Agent Contributions & Reassignment History
- **Antigravity (Lead Coordinator):** Orca Run creation, capability & compute verification, task ownership & conflict prevention, independent permutation/script/QA verification, resolution of design tensions, unified protocol & all coordination records.
- **Claude Code (`T1`, `task_28c573e36258`):** Permutation falsification of `baseline_20261226`, continuous `(E, S)` & `NOT_TESTABLE` framework, scale-ladder & spillover/zonation design, peer review with Codex & Copilot; served as verified Stage 2 replacement (`ctx_33bf8086fd33`) in handoff drill.
- **Codex (`T2`, `task_1091c799595a`):** Early scope/leakage alert (`msg_740eaa6462cb`), deterministic dataset audit (`audit.py`), multi-sample data contract, feature dictionary, traditional ML & nested CV protocol, leakage register, CPU compute plan; served as Stage 1 worker (`ctx_d55b8dd8cd92`) in handoff drill.
- **GitHub Copilot (`T3`, `task_fc0c88567e00`):** Spatial graph representation analysis, 8-architecture comparison, minimal 1-hop GraphSAGE specification, matched ablation & stop-rule protocol, GPU memory planning.
- **Freebuff (`T4`, `task_1c45abaebdac`):** 9-file independent QA review, reproducibility checklist, edge-case test design, and risk register (via pull-only live terminal integration).
- **Reassignment History:** One intentional harmless handoff drill (`task_699c99036651`): `codex/gpt-6-luna` (`ctx_d55b8dd8cd92`, cleanly stopped at Stage 1 checkpoint) -> `claude/claude-haiku-5-5` (`ctx_33bf8086fd33`, completed Stage 2 via `--retry-of`). Zero unplanned agent failures or quota exhaustions occurred.

## 12. Compute Resources Consumed
- **Local MacBook CPU:** Lightweight shell, Python audit, pytest (`0.14 s`), and 500-draw CPU permutation check (`34 s`).
- **Windows Ryzen 9 / RTX 5060:** `0` compute (not paired to Orca).
- **Google Colab Pro:** `0.00` compute units consumed (`235.25` units remaining, `0` active sessions).
- **Additional Paid APIs / Credits Purchased:** `$0.00` (none requested or activated).

## 13. Recommended Next Experiment
**Stage G0 (Data Intake & Detection-Floor Audit — CPU only):** Upon your approval of `RESEARCH_PROTOCOL.md`, acquire/mount the approved target cohort(s) into read-only `data/raw/`, verify coordinate units/polygons/patient crosswalks, produce the per-gene detection-floor table for all candidate exclusion, suppression, and L–R genes, implement the edge-case contract tests, and commit the locked pre-registered Phase 1 analysis plan before computing any scientific test statistics.

## 14. Decisions Requiring Basil's Attention
1. **Cohort Selection & Acquisition:** Approve whether to acquire a public **multi-patient 10x Xenium breast cancer cohort** for confirmatory Phase 1 inference, mount **Mendeley PDAC-SMI CosMx** (`13` tumours) as a separate non-pooled comparative track, and/or download the **10x Xenium Breast 2-FOV** bundle (`379 MB`, `n = 1`) strictly for pipeline smoke-testing.
2. **Ground-Truth Phenotype Strategy:** Confirm whether independent pathology/protein immune-exclusion annotations are available for any target cohort, or approve proceeding with our continuous geometric `E` + disjoint molecular `S` design (explicitly declaring residual cell-type circularity).
3. **Pre-Agreement on Calibrated Negative / `NOT_TESTABLE` Outcomes:** Confirm that returning calibrated null or `NOT_TESTABLE` L–R verdicts (with explicit power floors) is an acceptable thesis baseline outcome.
4. **Repository Hygiene Edits:** Authorize updating `FINDINGS.md` to withdraw/correct the double-counted Phase B hypoxia pooled HR (`1.383`, Claim `C17`) and adding an explicit smoke-test-only flag to `results/baseline_20261226/manifest.json`.
5. **Compute Strategy:** Confirm whether to stay on Mac CPU + scheduled Google Colab Pro (`235.25` units) or pair the Windows Ryzen 9 / RTX 5060 workstation to Orca before any heavy sweeps or conditional Stage E4 GNN runs.
