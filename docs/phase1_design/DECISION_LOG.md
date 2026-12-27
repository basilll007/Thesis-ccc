# Research Coordination Decision Log — Phase 1 Research Design

**Run ID:** `run_118e4d098523`
**Coordinator:** Antigravity (Principal Research Coordinator)
**Date:** 2026-12-26

---

## D01 — Reuse Existing Live Specialist Terminals Instead of Spawning Duplicate Workers
- **Date:** 2026-12-26
- **Decision:** Reused the four live specialist Orca terminals already open in `/Users/basil/Documents/Thesis-ccc` (`Claude`, `Codex`, `Copilot`, `Freebuff`) under one new Run (`run_118e4d098523`) with non-overlapping exclusive write paths, rather than spawning duplicate workers.
- **Evidence:** `orca terminal list --json` showed all 5 agents already active in the worktree; Master Instructions Section 1 explicitly forbids duplicate workers when an appropriate existing worker is available.
- **Exception:** Spawned one isolated, short-lived harmless drill worker pair (`task_699c99036651`, Codex `gpt-6-luna` -> Claude `claude-haiku-5-5`) strictly to test and verify Orca's `worker-stop` + `worker-start --retry-of` recovery path.

## D02 — Honest Reporting of Freebuff and Remote Compute Capabilities
- **Date:** 2026-12-26
- **Decision:** Classified Freebuff (`term_7897f733-0fc4-412c-bf0a-acccd955b048`, CLI `0.2.39`, Nemotron 3.5 Lightning) as **partially integrated (pull-only terminal mailbox, no Orca push-wake, no `worker-start` model probe)**. Classified Windows Ryzen 9 / RTX 5060 as **not paired in Orca**, and independent coordinator failover as **not autonomously active** (state-persisted manual/backup-coordinator recovery only).
- **Evidence:** `orca orchestration send` receipt `msg_5ec08a44cc5f` explicitly returned `"Queued. Orca can't notify the agent in term_7897f733-0fc4-412c-bf0a-acccd955b048 right now"`; `orca environment list --json` returned `[]`; `orca host list --json` showed only `local` connected.

## D03 — Classify `results/baseline_20261226/` (ROC AUC 0.833) as Plumbing Smoke Test Only
- **Date:** 2026-12-26
- **Decision:** Prohibit citing `results/baseline_20261226/metrics.csv` (`mean ROC AUC = 0.833`) as a scientific baseline result. Preserve the code engineering (patient-disjoint CV, overlap check, schema contract), but require a `smoke_test_not_a_scientific_result` flag in future manifests.
- **Evidence:** Claude's patient-level permutation test (1,740 valid perms, seed 0: null AUC `0.509 ± 0.241`, `p = 0.126`; observed balanced accuracy `0.472 < null 0.509`) independently reproduced by Antigravity (430/500 valid perms, seed 42: null AUC `0.5112 ± 0.2487`, add-one `p = 0.1392`; null balanced accuracy `0.5129 ± 0.1636`, `p = 0.6520`). Additionally, target is PDAC treatment status, not immune exclusion vs suppression.

## D04 — Adopt Continuous Two-Axis `(E, S)` Primary Formulation + Mandatory `NOT_TESTABLE` Category
- **Date:** 2026-12-26
- **Decision:** Resolve potential tension between continuous biostatistical inference and categorical ML classification by adopting Claude's and Codex's converged design:
  - **Primary scientific representation:** Two continuous axes — **E** (geometric immune exclusion) and **S** (molecular suppression signature) — evaluated for joint distribution and statistical independence at patient level.
  - **Secondary descriptive categories:** Excluded, Infiltrated-with-suppression-evidence, Infiltrated-without-evidence, Intermediate/Mixed, Immune-Desert, plus mandatory **`NOT_TESTABLE`** (never drop low-T-cell disks via an eligibility filter, because filtering on minimum T count is confounded with the exclusion/desert label).
  - **Disjoint feature/target architecture:** Any supervised ML benchmark requires either independent pathology/protein labels OR strictly disjoint molecular-vs-geometric predictors with target genes removed **before** normalization, HVG selection, clustering, and cell-typing.
- **Evidence:** Direct peer convergence across Claude (`docs/phase1_design/claude_biostats_proposal.md`), Codex (`docs/ml_baseline_02/ML_EXPERIMENT_PLAN.md`), and Copilot (`docs/phase1_design/copilot_gnn_proposal.md`).

## D05 — Reframe 65 µm as a Prespecified Mesoscale/Secreted Anchor Within a Mechanism-Matched Scale Ladder
- **Date:** 2026-12-26
- **Decision:** Retain 65 µm as the prespecified primary candidate for secreted/paracrine gradients (e.g., CXCL12–CXCR4), **never** as a physical contact scale (~4–8 cell diameters, 13,273 µm²). Evaluate the full pre-registered scale ladder `{boundary-contact / filtered Delaunay (<=15–20 µm), 20, 30, 40, 65, 100, 150 µm}` plus capped 6-NN, counting the radius sweep in BH multiplicity and pairing every radius with BOTH spillover control and zonation-preserving null (`block200` primary).
- **Evidence:** Independent convergence from Claude, Codex, and Copilot grounded in prior repo findings (touching spillover +23% [17%, 26%] vs 200 µm zonation FPR 42–88%).

## D06 — Defer Deep Learning / GNNs Behind a Hard Tabular-Baseline & Data-Eligibility Gate
- **Date:** 2026-12-26
- **Decision:** Do NOT implement or train GraphSAGE/GCN/GAT during initial Phase 1 execution. Prioritize CPU statistical/audit baselines (`ccc_audit` + calibrated spatial nulls) and traditional ML baselines (prevalence, technical-only, L2 logistic, Elastic Net, RF, shallow XGBoost). Unlock a single minimal 1-hop residual GraphSAGE **only if** multi-patient data, non-circular labels, and CPU tabular baselines are established, with a hard stop rule if paired patient-bootstrap 95% CI for `GNN - strongest tabular baseline` includes zero.
- **Evidence:** Prior `model_dev` PDAC result (`GraphSAGE - XGBoost = +0.0025 [-0.013, 0.015] R²`; external transfer `+0.014` vs `+0.072`), local `.venv` lacks PyTorch/PyG, and all 4 agents independently converged against premature DL complexity.

## D07 — Separate Breast Xenium and PDAC CosMx Contexts; Block Execution Pending Data Intake
- **Date:** 2026-12-26
- **Decision:** Never pool breast Xenium and PDAC CosMx. Treat the documented 10x Xenium Human Breast 2-FOV dataset (`n = 1` patient, 280 genes, `PDCD1` 0.07%, missing `TGFB1/TGFBR1/2`) strictly as a **methods demonstration / feasibility specimen** unless a multi-patient breast Xenium cohort is acquired. Anchor initial multi-patient inference on PDAC CosMx (`n = 13` tumours) only after raw files are mounted and verified, while explicitly flagging its CosMx (non-Xenium) platform difference and power ceiling.
- **Evidence:** `DATA_MANIFEST.json`, Codex `DATASET_AUDIT.md`, `experiments/cellgemma/panel_compatibility_audit.json`, `docs/PDAC_SUMMARY_v3.md`.

## D08 — QA Correction on Freebuff Risk Register
- **Date:** 2026-12-26
- **Decision:** Logged an independent coordinator QA correction on Freebuff's `publication/reviews/EXPERIMENTAL_RISK_REGISTER.md`: rows `MR-3`, `MR-9`, and `LR-7` are duplicated and erroneously state `"Breast panel measures 960 genes"`. The verified panel sizes are **280 genes** for Breast Xenium V1 2-FOV and **960 genes** for PDAC CosMx SMI.
- **Evidence:** `research/research_audit.md`, `logs/prototype.log`, `docs/ml_baseline_02/DATASET_AUDIT.md`.
