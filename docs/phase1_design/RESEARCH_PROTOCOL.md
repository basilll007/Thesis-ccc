# Phase 1 Research Protocol & Implementation Roadmap

**Project:** Master's Thesis — Spatial Transcriptomics of Tumor Immune Exclusion vs. Immune Suppression and Associated Ligand–Receptor Pathways
**Researcher:** Basil Ebinesar (MS in Applied Artificial Intelligence, Purdue University Northwest)
**Principal Research Coordinator:** Antigravity (Gemini 4 Neon)
**Orca Orchestration Run:** `run_118e4d098523`
**Status:** Protocol v1.1 — **Approved by Human Research Director for G0 -> E1 -> E2 Execution** (with Hypothesis 1/2 Amendment & Section 8 Decisions)
**Date:** 2026-12-26

---

## 1. Central Scientific Question, Dual-Hypothesis Structure & Epistemic Framing

> **Central Question:** Can spatially resolved transcriptomics distinguish tumor neighborhoods consistent with immune exclusion from infiltrated neighborhoods exhibiting molecular evidence consistent with immune suppression, and identify the ligand–receptor pathways associated with these spatial phenotypes—and to what extent do measurement limitations and insufficient detection opportunities confound or bound these inferences?

### Formal Thesis Hypotheses (Amended per Director Directive)

- **Hypothesis 1 (Major Thesis Claim — Measurement & Detectability):**
  *The absence of detectable ligand–receptor co-expression in spatial transcriptomics can arise from measurement limitations and insufficient detection opportunities, leading to unreliable conclusions about biological communication.*
  **Mandatory Primary Outputs (Headline Result 1 — NEVER relegated to QC footnotes):**
  1. Per-gene transcript detection rates & expression sparsity across panels/sections (Breast Xenium 280-gene vs. PDAC CosMx 960-gene, strictly separate).
  2. Cell-type abundance & local T-cell / tumor cell count distributions per section and per 65 µm neighborhood.
  3. Sensitivity to spatial neighborhood definitions (radius ladder `{contact/Delaunay, 20, 30, 40, 65, 100, 150 µm}` vs. capped `6-NN`).
  4. Statistical power & minimum detectable effect (MDE) curves / detection sensitivity floors.
  5. Explicit **`NOT_TESTABLE` vs. testable stratification** reported as a primary Result 1 table and publication figure.

- **Hypothesis 2 (Major Thesis Claim — Spatial Phenotypes & Active Pathways):**
  *Conditional on passing Hypothesis 1 detectability floors, spatially resolved transcriptomics can distinguish tumor neighborhoods consistent with immune exclusion from infiltrated neighborhoods exhibiting molecular evidence consistent with immune suppression (continuous geometric `E` and disjoint molecular `S` axes), and identify spatially supported ligand–receptor pathways surviving abundance, zonation (`block200`), spillover, and BH FDR controls.*

### Director-Approved Section 8 Execution Decisions (Locked 2026-12-26)
1. **Primary Cohort Track:** Mount **Mendeley PDAC-SMI CosMx** (`16` sections / `13` tumours, CC BY 4.0) immediately as the primary multi-patient track (strictly separate, never pooled). Download **10x Xenium Human Breast 2-FOV** (`n = 1`, `379 MB`, CC BY 4.0) strictly for fast pipeline smoke-testing and single-specimen H1 detectability illustration. Search for public multi-patient 10x Xenium breast cohorts in parallel without blocking G0/E1/E2.
2. **Phenotype Ground Truth:** Proceed with pre-registered **continuous geometric `E` + disjoint molecular `S`** (Track A primary), explicitly documenting residual expression-derived cell-type circularity.
3. **Negative / `NOT_TESTABLE` Outcomes:** Formally accepted as primary thesis outcomes substantiating Hypothesis 1; zero post-hoc threshold or null shopping.
4. **Repository Hygiene:** Approved (applied locally, no auto-commits): (a) withdrew/corrected `C17` double-counted hypoxia HR in `FINDINGS.md`, (b) flagged `results/baseline_20261226/manifest.json` as plumbing smoke-test-only.
5. **Compute:** Local MacBook CPU first + scheduled Google Colab Pro (`235.25` CU) only if a bottleneck arises.
6. **Visual Deliverables:** Generate publication-ready multi-panel figures (high-DPI PNG + PDF) including **biological cell-level spatial tissue & cell-communication graph visualizations** with clear scientific explanations.

### Evidence-Level Guardrail (Mandatory Across All Outputs)
Every result in Phase 1 must be tagged on an explicit evidence ladder and never cross rungs without independent non-RNA measurement:

1. **Established evidence:** Verified dataset provenance, QC metrics, coordinate/unit calibration, unit-tested null behavior, and reproducible negative/calibration results.
2. **Statistical association:** Spatial cell-type co-occurrence (`OR`), dyadic RNA co-expression ratios (`Q = E / M_exact`), continuous `(E, S)` joint distribution, and patient-level bootstrap intervals.
3. **Computational prediction:** Held-out patient-grouped classification/regression performance (`AUPRC`, `AUROC`, calibration, `R²`, `MAE`) using strictly disjoint predictors.
4. **Biological hypothesis:** Candidate ligand–receptor pathways surviving abundance, zonation (`block200`), spillover, and BH FDR controls.
5. **Unverified interpretation (PROHIBITED AS CLAIMS):** Protein abundance, physical ligand–receptor binding, downstream pathway activation, functional T-cell suppression, causal signaling, or therapeutic efficacy inferred from spatial RNA alone.

---

## 2. Critical Review of the Proposed Hypothesis & Strongest Counter-Arguments

Before designing experiments, the team independently audited the repository (`Thesis-ccc`, HEAD `f22b79a`) and challenged the central thesis hypothesis. **Five structural threats could invalidate or bound Phase 1 if ignored:**

1. **No Raw Spatial Data Currently Mounted Locally (`BLOCKING`):**
   - Verified independently by Antigravity, Claude, Codex, and Copilot: `data/` does not exist in this local MacBook checkout. No raw 10x Xenium or CosMx matrices, segmentation polygons, or coordinate transforms are locally present.
   - Panel coverage and detection rates for focal genes (`CXCL12`, `CXCR4`, `CD274`, `PDCD1`, `CD86`, `CTLA4`, `PTN`, `SDC4`, `TGFB1`, `TGFBR1/2`) cannot be freshly verified on raw counts until datasets are acquired. Prior diagnostics already show `CD274` detected in `53/7,163` (`0.74%`), `PDCD1` in `5/7,163` (`0.07%`), and `TGFB1/TGFBR1/2` **absent** from the 280-gene Breast Xenium V1 panel.
2. **Severe Sample-Size & Platform Mismatch:**
   - The documented 10x Xenium V1 Human Breast 2-FOV bundle is **n = 1 patient** (`7,163` post-QC cells across 2 spatially dependent FOVs; prior "Margin/Core" split was a median-x cut, not independent histology or patients). It **cannot** establish patient-level generalization.
   - The only verified multi-patient single-cell spatial cohort in prior repo work is **PDAC-SMI CosMx** (`16` sections / `13` tumours, `960` genes), which is a **different technology (CosMx, not Xenium)** and **different disease (PDAC, not breast)**, mixing Untreated and CRT/CRTL-treated tumours. Breast Xenium and PDAC CosMx **must never be pooled**.
   - External PDAC `GSE310352` (`8` slides, `632,260` cells) has **unverified patient independence and unverified pixel-to-µm physical scale**; `65 µm` geometry cannot be applied to it. `GSE277783` Visium (`55 µm` multicellular spots) is out of scope for single-cell neighborhood CCC.
3. **Circular Classification Risk (`STUDY-ENDING IF UNHANDLED`):**
   - No independent pathologist immune-exclusion annotation, multiplex IF/IHC, or protein ground truth exists in this checkout.
   - If immune exclusion/suppression labels are defined from expression/markers and those same genes (or downstream normalized/HVG/clustered/cell-typed features) enter predictors, high ML/GNN metrics are tautological.
4. **Eligibility-Filter vs. Label Confound (`STUDY-ENDING IF UNHANDLED`):**
   - Flagged by Claude and adopted by Codex: statistical power for molecular suppression or L–R tests requires T cells, **yet immune-excluded and immune-desert neighborhoods by definition have few or zero T cells**. Dropping low-T-cell neighborhoods via a minimum-T-count eligibility filter deletes the positive exclusion class and biases the study toward infiltrated regions.
   - **Mandatory Solution:** Never filter-and-proceed. Keep every valid spatial anchor in the ledger and route low-count / low-coverage / underpowered disks to an explicit **`NOT_TESTABLE`** state, reporting the `NOT_TESTABLE` fraction by patient, class, and batch as a headline metric.
5. **Inherited Statistical Power vs. Zonation/Spillover Trap:**
   - Prior thesis calibration (`docs/PDAC_SUMMARY_v3.md`, `model_dev/reports/MODEL_REPORT_v2.md`) established two opposing confounders across spatial scales:
     - **Short scale (contact / `<= 15–20 µm`):** Maximal segmentation spillover (**+23% [17%, 26%]** excess CAF-marker RNA in touching macrophages).
     - **Long scale (`65–200 µm`):** Regional tissue zonation causes **42–88% false positives** under every null except `block200`.
     - **Power ceiling:** Zero power at ~25 T cells (`5/16` PDAC sections have `< 100` T cells); no score/null combination in v3 was simultaneously sensitive at `<= 1.5×` and robust to 200 µm zonation (max pooled `Q` power `0.33`).
   - **Thesis-Level Implication:** A largely null or `NOT_TESTABLE` L–R screen with calibrated detection floors (`MDE`) is a **scientifically honest, expected, and publishable outcome** — not a failure to be rescued by post-hoc threshold or null shopping.

---

## 3. Synthesis of Specialist Proposals & Resolution of Disagreements

Four specialist perspectives were independently solicited and peer-reviewed across `run_118e4d098523`:
- **T1 Claude Code** (`docs/phase1_design/claude_biostats_proposal.md`): Biostatistics, tumor immunology, spatial nulls, power.
- **T2 Codex** (`docs/ml_baseline_02/`): Dataset audit, data contract, feature dictionary, traditional ML, leakage & CV protocol.
- **T3 GitHub Copilot** (`docs/phase1_design/copilot_gnn_proposal.md`): Spatial graph construction, GNN architectures, ablations, stop rules.
- **T4 Freebuff** (`publication/reviews/`): Independent scientific/statistical/ML/DL QA audit and risk register (note: coordinator QA caught and corrected a panel-size conflation in Freebuff's `MR-3/MR-9/LR-7`, where 960 CosMx genes were misattributed to the 280-gene Breast Xenium panel).

### Where All Agents Independently Converged
1. **Do NOT cite `results/baseline_20261226/` (ROC AUC 0.833):** Independently verified via patient-level permutation tests (Claude `p = 0.126`, Antigravity `p = 0.1392`; observed balanced accuracy `0.472` below chance `0.513`; wrong target = treatment status). Keep its sound CV/schema plumbing, flag output as smoke-test-only.
2. **65 µm is a mesoscale/secreted anchor, NOT physical contact:** All specialists converged on a pre-registered mechanism-matched scale ladder `{boundary-contact / filtered Delaunay (<=15–20 µm), 20, 30, 40, 65, 100, 150 µm}` + capped `6-NN`, with radius treated as a sensitivity axis counted in BH multiplicity.
3. **Earn complexity sequentially (CPU first; defer DL/GNNs):** Prior `model_dev` showed GPU `GraphSAGE` did not beat `XGBoost` (`+0.0025 [-0.013, 0.015] R²`) and failed external transfer (`+0.014` vs `+0.072`). No GPU or foundation-model fine-tuning is justified until multi-patient data, non-circular targets, and interpretable CPU baselines exist.
4. **Never pool Breast Xenium and PDAC CosMx; patient is the sole unit of inference.**

### Disagreements & Tensions Resolved by Coordinator

| Tension | Positions | Coordinator Resolution (Evidence-Based) |
|---|---|---|
| **1. Continuous `(E, S)` axes vs. Categorical / Binary ML endpoints** | Claude recommends continuous `(E, S)` joint inference as primary to avoid threshold arbitrariness and information loss at small `n`. Codex specifies a rigorous multi-state adjudicated rubric (`Excluded`, `Infiltrated+Evidence`, `Infiltrated-NoEvidence`, `Desert`, `Mixed`, `NOT_TESTABLE`) with a conditional binary ML benchmark (`0 = Excluded`, `1 = Infiltrated+Evidence`) plus separate within-infiltrated contrast. | **Adopt a two-tier unified hierarchy:** (a) **Primary scientific inference (Track A — Biostats):** Continuous two-axis `(E, S)` joint distribution, patient-level independence test, and `NOT_TESTABLE` accounting; (b) **Secondary / Predictive Benchmark (Track B — ML):** Categorical/binary classification **only** if independent pathology/protein labels are acquired (testing both overall contrast AND within-infiltrated suppression matched for T abundance); otherwise, restrict Track B to strictly disjoint continuous surrogate prediction (e.g., geometric inside-minus-outside T gradient from non-immune molecular summaries, or held-out lineage program from pure architecture). |
| **2. Primary Disease/Modality Context** | Master prompt names 10x Xenium as primary modality across breast and PDAC. Claude notes PDAC CosMx (`n = 13` tumours) is the only current multi-patient spatial cohort, while Breast Xenium 2-FOV is `n = 1` patient. Codex & Copilot note neither currently satisfies a confirmatory multi-patient Xenium benchmark. | **Gate on Basil's cohort acquisition decision (Section 8):** (i) Use Breast Xenium 2-FOV (`n = 1`) strictly for **pipeline smoke testing and single-specimen methods illustration**; (ii) Treat **PDAC CosMx (`n = 13` tumours)** as a **separate, non-pooled CosMx comparative track** once raw files are mounted; (iii) Acquire a **public multi-patient 10x Xenium breast (and/or PDAC Xenium) cohort** (`>= 10–15` patients with verified donor IDs and µm coordinates) before any confirmatory Xenium generalization claim. |
| **3. Scope of Mechanistic / Diffusion Modeling** | Prompt asks to distinguish contact-dependent vs. secreted signaling. Claude warns reaction-diffusion parameters are unidentifiable from static RNA snapshots. | **No fitted mechanistic PDE/ODE models in Phase 1.** Enforce contact vs. secreted distinction structurally via the pre-registered distance ladder (`Delaunay / <=20 µm` for membrane pairs vs. `20–50 µm` matrix-bound vs. `65–150 µm` diffusible chemokines) and distance-decay kernels (`uniform`, `exp(-d/l)`). |
| **4. Reusing `ccc_audit` vs. Building New Code** | Claude urges reusing `framework/ccc_audit` (`10/10` tests, 5-way verdict). Freebuff notes `framework v0.1.0` had a historical nearest-neighbor defect (fixed on `main`, verdicts withdrawn under `C18`). | **Reuse verified components selectively:** Audit and test `framework/` + `experiments/matched_ccc_baseline/dyadic_ccc.py` (`M_exact` self-loop fix, 4 separated nulls, `E1–E4` ledger) under automated edge-case unit tests before running Phase 1; do not copy legacy `v0.1.0` withdrawn verdicts. |

---

## 4. Comparison of Statistical, Traditional ML, and Deep Learning Approaches

| Dimension | Track A: Calibrated Spatial Biostatistics (`ccc_audit` + `(E, S)`) | Track B: Traditional ML (`L2 Logistic`, `Elastic Net`, `RF`, `XGBoost`) | Track C: Deep Learning / GNN (`1-hop residual GraphSAGE`) |
|---|---|---|---|
| **Core Question Answered** | Are exclusion `E` and suppression `S` independent axes? Which L–R pairs show spatial co-localization beyond abundance, zonation, and spillover? | Can disjoint neighborhood molecular/architectural features predict unseen patients' independently defined spatial phenotypes with calibrated probabilities? | Does topology-aware graph message passing add patient-held-out predictive value beyond matched tabular aggregates, MLP, and DeepSets? |
| **Strongest Scientifically Defensible Baseline** | **PRIMARY PHASE 1 BASELINE:** Continuous `(E, S)` + `M_exact`/`Q` + `block200` & spillover controls + patient bootstrap + BH FDR | **PRIMARY PREDICTIVE BASELINE:** Patient-weighted Prevalence -> Technical-only Ridge -> L2 Logistic (`C in {0.1,1,10}`) -> Elastic Net -> RF / Shallow XGBoost | **CONDITIONAL / DEFERRED:** Single 1-hop residual GraphSAGE (32–64 hidden, fixed distance weights) vs. MLP, DeepSets, and degree/distance-matched rewired graphs |
| **Interpretability & Non-Circularity** | Highest; exact mathematical decomposition (`C`, `M_exact`, `E`, `Q`), explicit `NOT_TESTABLE` and detection floor (`MDE`) | High (standardized ORs, grouped permutation loss, group ablations); strict pre-transform target-gene masking | Lower; attention/saliency weights are NOT biological mechanisms; susceptible to oversmoothing & spillover mimicry |
| **Data & Compute Requirement** | Local CPU (`~3 s`, `< 250 MB` RAM per 75k-cell slide for `ccc_audit`; minutes–hours for full permutation sweeps) | Local CPU / Ryzen 9 32 GB RAM (`~25` serial min for 5×3 nested CV logistic grid; chunked `cKDTree` + sparse CSR, `<= 20 GiB` RSS) | Requires PyTorch + PyG (not in Mac `.venv`), memory profiling on actual graph density, and RTX 5060 (8 GB) or scheduled Colab Pro GPU |
| **Phase 1 Authorization Status** | **RECOMMENDED FIRST** (immediately after Gate G0 data intake) | **RECOMMENDED SECOND** (after G0 + locked non-circular endpoint) | **DEFERRED** behind hard Gate E3 (only unlock if multi-patient data + non-circular target + CPU baselines pass) |

---

## 5. Locked Shared Experimental Protocol (Applies to All Agents & Models)

### 5.1 Gate G0 — Data Intake, Provenance & Pre-Flight Verification (Mandatory Before Modeling)
1. **Immutable Raw Storage:** Mount/download authorized raw datasets read-only under `data/raw/<dataset_id>/` with recorded URI, license, byte size, and SHA-256 checksums. Never edit raw files.
2. **Coordinate & Unit Verification:** Verify native units, micron transforms, bounding boxes, and polygon validity (if available) before computing any distance. Block µm radii on pixel-only datasets (`GSE310352`).
3. **Panel & Detection-Floor Table:** Compute per-gene detection rate, zero fraction, background/negative-probe ratio, and cell-type counts per section/patient for all candidate suppression and L–R genes. Any gene/axis failing coverage or background separation is tagged `NOT_TESTABLE` before hypothesis testing.
4. **Canonical Patient Crosswalk:** Assign opaque string `patient_id` and `related_group_id` linking all serial sections/FOVs from the same donor. Quarantine unresolved donor links from patient-level inference.

### 5.2 Spatial Neighborhood & Scale Construction
- **Anchor Sampling (Track A/B):** Sample tumor–stroma interface anchors at fixed deterministic spacing (or full-tissue valid grid within connected tissue components) **without** anchoring on T-cell presence.
- **Tissue Boundary & Gap Handling:** Intersect disks strictly within `(patient_id, section_id, fov_id, tissue_component_id)`. Record visible tissue fraction, tumor area, and stroma area. Reject edges crossing tissue voids/gaps. Drop self-loops (`i != j`). Repeat key analyses on intact (non-edge) disks as a sensitivity check.
- **Pre-Registered Mechanism-Matched Scale Ladder:**
  - *Contact-dependent (membrane apposition, e.g., CD274–PDCD1, CD86–CTLA4):* Cell-boundary contact (if polygons pass QC) or filtered Delaunay / capped centroid proximity (`<= 15–20 µm`).
  - *Matrix-bound / short-range (e.g., TGFB1, PTN–SDC4):* `20, 30, 40 µm`.
  - *Diffusible / mesoscale niche (e.g., CXCL12–CXCR4):* **`65 µm` (prespecified primary mesoscale anchor)**, bracketed by `100 µm` and `150 µm`, plus capped `6-NN` density-adaptive comparator.
  - **Multiplicity Rule:** All tested radii enter the Benjamini–Hochberg FDR family. A finding at only one isolated radius is flagged as scale-sensitive, not robust.

### 5.3 Anti-Circularity & Leakage Prevention Contract
- **Pre-Transform Gene Masking:** Fork raw integer counts into **target/evidence** and **predictor** branches. Remove all target-defining genes, aliases, probes, and derived scores **before** predictor library-size totals, normalization, HVG selection, PCA/embeddings, clustering, or cell-type annotation. Automated negative test: mutating held-out target counts must leave predictor bytes bit-for-bit identical.
- **No Shared Patients or Overlapping Supports:** Patient-grouped `StratifiedGroupKFold` (up to 5 outer × 3 inner folds, seed `42`, reduced only as needed so both classes appear in every training/test fold; or leave-one-patient-out where `n` is small). Every normalization, imputation, feature filter, calibration, and early-stopping step is fit strictly inside training folds.
- **Single-Specimen Exploratory Rule (e.g., Breast 2-FOV):** If only `n = 1` patient is analyzed for methods demonstration, use spatially separated contiguous blocks eroded by `>= 2R` (`> 130 µm` center separation for `65 µm` disks; `> 300 µm` for `150 µm`), drop crossing edges, and explicitly prohibit patient-level generalization claims or CIs.
- **Spillover & Zonation Controls:** Pair every contact/short-scale test with distance rings (`(0,12]`, `(12,30]`, `(30,60] µm`), contamination covariates, and spillover-free gene sets; pair every mesoscale test with `block200` (primary) and within-type-tile nulls (`wtt100`).

### 5.4 Evaluation Metrics, Uncertainty & Explicit Stop Rules
- **Track A (Biostatistics):** Continuous `(E, S)` joint summaries + patient-level independence test + `Q = E / M_exact` with patient-level block-bootstrap 95% CIs (`2,000` draws, seed `42`), add-one permutation p-values reported alongside `z` and `n_perm`, BH `q < 0.05`, and `MDE` power floor for every negative. Five explicit verdicts: `SUPPORTED`, `EXPLAINED_BY_ABUNDANCE`, `EXPLAINED_BY_ZONATION`, `EXPLAINED_BY_SPILLOVER`, `NOT_TESTABLE`.
- **Track B (Traditional ML):** Primary binary metric = **patient-weighted Average Precision (AUPRC)** on pooled outer OOF probabilities (plus AUROC, balanced accuracy, Brier score, calibration intercept/slope, and within-infiltrated suppression contrast). Primary continuous metric = **patient-macro MAE** vs. training median (secondary `R²`). Pass requires paired patient-bootstrap 95% CI lower bound `> 0` over both prevalence and technical-only baselines.
- **Track C (GNN Gate & Hard Stop Rule):** Evaluate `1-hop residual GraphSAGE` on the exact same frozen outer folds and scored anchor/node keys as Track B + MLP + DeepSets + degree/distance-matched rewired graphs. **Reject GNN escalation** if the paired patient-bootstrap 95% CI for `Metric(GraphSAGE) - Metric(strongest tabular/DeepSets baseline)` includes zero, fails to exceed the pre-declared practical minimum (`ΔR² >= 0.01` for continuous targets or agreed `ΔAP` for binary targets), or is matched by rewired graphs.

---

## 6. Compute & Resource Plan

- **Current Milestone (Brainstorming & Design):** Local MacBook CPU only. `0` GPU hours, `0.00` Colab compute units consumed (`235.25` units preserved untouched).
- **Phase 1 Stages G0, E1, E2, E3:** Local CPU (MacBook for lightweight QC/audits; Windows Ryzen 9 32 GB RAM for full multi-section sweeps once paired or synced via git). Sparse CSR matrices + chunked `cKDTree`, RSS capped `<= 20 GiB`.
- **Conditional Stage E4 (GNN only if unlocked):** Profile graph node/edge memory on one section first; prefer local RTX 5060 (8 GB VRAM) with neighbor-sampled mini-batches (`256–512` seeds, `<= 12–32` neighbors). Allocate Google Colab Pro via `colab run` **only** with Antigravity scheduling, checkpointing, and immediate teardown after completion/failure.

---

## 7. Phased Implementation Roadmap (Blocked Pending Director Sign-Off)

| Stage | Objective | Owner(s) | Hard Gate / Deliverable |
|---|---|---|---|
| **G0** | Acquire & verify datasets, coordinate units, patient crosswalks, and per-gene detection floors; fix repo hygiene (`FINDINGS.md` C17 overlap & `results/baseline_20261226/` smoke-test flag) | Codex (intake/contract), Claude (detection/power audit), Antigravity (hygiene & sign-off) | Versioned `DATA_MANIFEST.json` with SHA-256 + detection table + passing schema/edge-case tests |
| **E1** | Implement & run Track A continuous `(E, S)` mapping, independence test, and `NOT_TESTABLE` audit (separate Breast demonstration vs. PDAC / multi-patient Xenium) | Claude (biostats), Codex (pipeline), Freebuff (QA) | Pre-registered analysis plan committed; patient-level `(E, S)` CIs & `NOT_TESTABLE` fractions |
| **E2** | Run Track A mechanism-matched scale-ladder L–R screen (`Delaunay` to `150 µm`) via verified `ccc_audit` / `dyadic_ccc` (`block200`, spillover rings, BH FDR, `MDE`) | Claude & Codex; Freebuff independent reproduction | 5-way verdict table + sensitivity curves + spillover & zonation diagnostics |
| **E3** | Run Track B traditional ML baselines (`Prevalence`, `Technical`, `L2 Logistic`, `Elastic Net`, `RF`, `Shallow XGBoost`, calibration) under locked nested patient-grouped CV | Codex (ML), Claude (statistical audit), Freebuff (leakage QA) | Immutable timestamp+hash run manifest, OOF predictions, calibration & paired bootstrap vs. controls |
| **E4** | *Conditional:* Only if G0–E3 establish multi-patient non-circular signal, run minimal `1-hop residual GraphSAGE` vs. `MLP`/`DeepSets`/rewired graphs | Copilot (GNN), Codex (shared splits), Freebuff (leakage/repro QA) | Paired patient-bootstrap comparison + stop-rule verdict |
| **E5** | Independent validation, cross-agent replication, and Phase 1 Milestone Report to Basil | Freebuff + non-author specialist + Antigravity | Verified `VALIDATION_REPORT.md` & `FINAL_REPORT.md` |

---

## 8. Decisions Required from Basil Before Phase 1 Execution

1. **Primary Cohort Acquisition Decision:** Should we (a) acquire a public **multi-patient 10x Xenium breast cancer cohort** (required for confirmatory breast Xenium patient-level inference), (b) also mount **Mendeley PDAC-SMI CosMx** (`13` tumours) as a separate non-pooled comparative track, and/or (c) download the **10x Xenium Breast 2-FOV** bundle (`379 MB`, `n = 1`) for immediate pipeline/methods smoke-testing?
2. **Phenotype Ground-Truth Choice:** Do we have access to independent pathology/IF immune-exclusion annotations for any Xenium cohort, or should Phase 1 proceed with our pre-registered **continuous geometric `E` + disjoint molecular `S`** design (explicitly documenting residual cell-type annotation circularity)?
3. **Accepting Negative / `NOT_TESTABLE` Outcomes in Advance:** Please confirm that calibrated negative or `NOT_TESTABLE` L–R results (with quantified power floors) are an acceptable thesis baseline outcome, preventing post-hoc threshold/null tuning.
4. **Repository Hygiene Authorizations:** May we (a) update `FINDINGS.md` to correct/withdraw the invalid Phase B pooled hypoxia HR (`1.383`, double-counted `GSE28735 ⊂ GSE62452`, Claim `C17`), and (b) annotate `results/baseline_20261226/manifest.json` explicitly as a plumbing smoke test (`p = 0.126–0.139`, not a scientific baseline)?
5. **Compute Pairing (Optional):** If we later want local 32 GB RAM / RTX 5060 execution orchestrated directly from Orca, should we pair the Windows Ryzen 9 workstation to Orca, or rely on Mac CPU + scheduled Google Colab Pro (`235.25` compute units available)?
