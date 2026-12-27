# Milestone 2 Final Report — Phase 1 Execution (`G0 -> E1 -> E2`)

**Researcher:** Basil Ebinesar (MS in Applied Artificial Intelligence, Purdue University Northwest)
**Principal Research Coordinator:** Antigravity (Gemini 4 Neon)
**Orca Orchestration Run:** `run_118e4d098523`
**Date:** 2026-12-26
**QA Gate Status:** **PASS (`45 / 45` automated QA checks passed, `0` failed, `0` pending)**
**Compute Consumed:** Local MacBook CPU only (`0.00` Google Colab compute units consumed; `235.25` CU remaining; zero GPU training)

---

## 1. Scientific Questions Investigated (Protocol v1.1 Dual-Hypothesis Framework)

- **Hypothesis 1 (Major Thesis Claim — Measurement & Detectability):** *Does the absence of detectable ligand–receptor co-expression in spatial transcriptomics arise from measurement limitations and insufficient detection opportunities, leading to unreliable conclusions about biological communication?*
- **Hypothesis 2 (Major Thesis Claim — Spatial Phenotypes & Active Pathways):** *Conditional on passing Hypothesis 1 detectability floors, can spatially resolved transcriptomics distinguish immune-excluded from infiltrated/suppressed tumor neighborhoods (continuous geometric `E` and disjoint molecular `S` axes) and identify ligand–receptor pathways surviving abundance, zonation (`block200`), spillover, and BH FDR controls?*

---

## 2. Methods Evaluated & Implemented Across Team

- **G0 (`Codex`, `src/phase1/g0_intake_and_detectability.py` + `tests/test_phase1_g0.py`):** Verified raw 10x Xenium V1 Human Breast 2-FOV (`7,275` unfiltered cells × `280` genes, `896,421` transcripts; centroids matched `cells.zarr.zip` microns to `1.14e-13 µm`) and verified PDAC-SMI CosMx derived cohort (`16` sections / `13` tumours, `717,493` cells, `960` genes + `8,000`-cell U5-a `x_um`/`y_um` crop), strictly separate. Computed per-gene detection/sparsity, per-section and per-`65 µm`-disk cell-type/T-cell counts, explicit `NOT_TESTABLE` stratification across `561` screens (`33` Breast + `528` PDAC), and `8/8` edge-case unit tests.
- **E1 (`Claude Code`, `docs/phase1_design/PRE_REGISTERED_ANALYSIS_PLAN.md` + `src/phase1/e1_continuous_es_and_power.py`):** Locked pre-registered analysis plan (with transparent Amendments 1 & 2 from independent QA), computed spatial-compartment continuous geometric exclusion `E = log2((ρ_out+ε)/(ρ_in+ε))` (defining intratumoral vs. peritumoral T cells spatially via `k=6` non-self nearest neighbors, with zero-area guard routing undefined compartments to `NOT_TESTABLE`), disjoint 7-gene molecular suppression `S` (all 9 `S_GENES` masked before size factors), spatial block-bootstrap independence testing (`2,000` draws, `200 µm` blocks), analytical MDE + empirical v3 power/zonation curves, and PDAC `13`-tumour one-section-per-tumour sensitivity (`120` rows across all `8` donor-section selections × `5` nulls × `3` annotations).
- **E2 (`GitHub Copilot`, `src/phase1/e2_scale_ladder_lr_and_graphs.py`):** Built FOV/section-isolated spatial graphs across the full mechanism-matched scale ladder `{Delaunay <=20 µm, 20, 30, 40, 65, 100, 150 µm, capped 6-NN <=50 µm}` on Breast Xenium (`7,163` post-QC cells) and PDAC U5-a crop (`8,000` cells) with `0` cross-FOV edges; ran calibrated dyadic L–R nulls (`M_exact`, `E`, `Q = E/M_exact`, `global_label`, `within_type_expr`, `within_type_tile_expr` at `200` permutations each, BH FDR); consolidated PDAC `13`-tumour v3 & block-bootstrap verdicts; and exported `3` real-coordinate biological ROI cell-graph JSONs.
- **Publication Figures & Biological Cell-Graph Visualizations (`Antigravity`, `src/phase1/generate_publication_figures.py`):** Rendered 4 multi-panel 300-DPI PNG + vector PDF figures under `figures/phase1/` (including true Breast Xenium cell-segmentation polygons from `cell_boundaries.csv.gz` overlaid with `CXCL12+`/`CXCR4+` contact vs. mesoscale edges, and PDAC U5-a immune-excluded vs. immune-infiltrated cell graphs), visually inspected at high resolution.
- **Independent QA (`Codex` fallback + `Antigravity`, `src/phase1/qa_verify_phase1.py`):** Caught 5 real defects in E1 during execution (all fixed, documented in Amendments 1 & 2, and independently verified to `45/45` PASS).

---

## 3. Experiments Successfully Completed

1. **Repo Hygiene Fixes (Approved & Verified):** Withdrew/corrected `C17` double-counted hypoxia pooled HR (`1.383`, `GSE28735 ⊂ GSE62452`) in `FINDINGS.md`, and flagged `results/baseline_20261226/manifest.json` as `smoke_test_only: true` (`PLUMBING_SMOKE_TEST_ONLY_DO_NOT_CITE`, passing `tests/test_baseline_contracts.py` `8/8`).
2. **Stage G0 (`results/phase1_g0/`):** Bit-reproducible H1 detectability tables (`1,493` gene rows, `18` scope/cell-count rows, `561` `NOT_TESTABLE` screens, `54` SHA-256 digests) + `8/8` passing unit tests.
3. **Stage E1 (`results/phase1_e1/`):** Continuous `(E, S)` anchors (`10,974` Breast rows; `9,060` PDAC crop geometry-only rows), H1 MDE/power curves (`250` rows), PDAC one-section-per-tumour sensitivity (`120` rows), and summary JSON.
4. **Stage E2 (`results/phase1_e2/`):** Graph topology sensitivity (`16` rows), Breast Xenium scale-ladder L–R verdicts (`1,728` rows), PDAC consolidated verdicts (`102` rows), and `3` biological ROI cell graphs.
5. **Publication Figures (`figures/phase1/`):** `Fig1`–`Fig4` (PNG + PDF) + `FIGURE_CAPTIONS.md`.

---

## 4. Quantitative Results

### Headline Result 1 — Hypothesis 1 (Measurement & Detectability) **STRONGLY SUBSTANTIATED**
- **Gene Sparsity & Panel Absences (Breast Xenium V1, `280` genes, `7,275` cells, `n = 1`):**
  - `59 / 280` (`21.1%`) genes occur in `< 1%` of cells; median gene detection is `5.29%`.
  - Flagship checkpoints are unmeasurably sparse: **`PDCD1` = `5 / 7,275` cells (`0.069%`, `6` transcripts)**; **`CD274` = `53 / 7,275` (`0.73%`, `61` transcripts)**.
  - The entire TGF-β axis (**`TGFB1`, `TGFBR1`, `TGFBR2`**) plus `IDO1`, `FAP`, `SELENOP`, `SPP1`, `HLA-DRA/B1`, `CCL19/21`, `CXCL9/10` are **absent from the panel**.
- **Explicit `NOT_TESTABLE` Stratification (Primary Result 1):**
  - **Breast Xenium (`33` focal L–R axes):** `27` (`81.8%`) panel-absent, `2` (`6.1%`) `<1%` sparsity, `4` (`12.1%`) low T-cell support (`0/33` testable for population inference).
  - **PDAC CosMx (`528` section-axis screens across `16` sections / `13` tumours):** `403` (`76.3%`) fail the `2×` max negative-probe background floor, `32` (`6.1%`) fail panel absence (`PTN–SDC4`), leaving only **`93 / 528` (`17.6%`)** meeting the G0 screen floor under marker T counts and **`67 / 528` (`12.7%`)** under consensus T counts. Both `CD274–PDCD1` and `CD86–CTLA4` fail background in **`16 / 16` sections**; `CXCL12–CXCR4` passes G0 floor in `8 / 16`.
- **Spatial Scale & Local T-Cell Attrition:**
  - Verified Breast Xenium median cell area = `83.04 µm²` (equivalent diameter `10.28 µm`). A `65 µm` disk spans **`~6.3` cell diameters (~`106` cells)** — a mesoscale niche, not physical contact — yet carries a median of only `7` T-proxy cells (`expected 9.3`).
  - **`99.34%` (`3,634 / 3,658`)** of Breast Xenium `r = 65 µm` tumor–stroma interface anchors fail the `n_T >= 25` + valid-compartment floor (`100%` fail at `30 µm`; `89.9%` fail even at `100 µm`). **`100%` (`3,020 / 3,020`)** of PDAC U5-a crop anchors fail at `30`, `65`, and `100 µm` (max `n_T = 9`).
- **Analytical MDE & Empirical Power-vs-Zonation Floor:**
  - At `n_T = 10` (`65 µm` regime), analytical `MDE` (80% power) is `14.45×` for a `10%`-detected gene and `97.2×` for a `1%`-detected checkpoint gene; reaching `MDE <= 1.5×` requires `n_T >= 500` at `50%` detection or `n_T >= 1,000` at `25%` detection.
  - Across all `80` pooled PDAC v3 calibration configurations `(score × null × effect)`, **`0 / 80`** jointly meet `power >= 0.80` at `<= 1.5×` AND `zonation FPR <= 0.10`.

### Headline Result 2 — Hypothesis 2 (Spatial Phenotypes & Active L–R Pathways) **NOT_TESTABLE / NO SUPPORTED PATHWAYS**
- **Continuous `(E, S)` Independence (`Breast Xenium r = 65 µm`, `n = 1` exploratory only):** Only `24` anchors across `4` `200 µm` spatial blocks clear the detectability floor: `Spearman ρ(E, S) = +0.0287`, spatial block-bootstrap `95% CI [-0.6514, +0.3654]` (spans zero; inconclusive absence of information, not proof of independence). At `r = 100 µm` (`371` anchors), `S` exhibits a severe local-density confound (`corr(S, n_cells) = -0.826`).
- **PDAC `13`-Tumour One-Section-Per-Tumour Sensitivity (Resolves Freebuff `M2`):** Across all `8` ways of picking `1` section per donor for the `3` duplicate-section tumours, directionality stays positive (`frac z > 0 = 0.69–1.00`), but BH-significant tumour counts vary by section choice and null (`block100: 0–3`, `block200: 1–2` [`1/13` under consensus T], `block50: 1–2`, `global: 0–1`, `dist: 0/13`).
- **Calibrated Scale-Ladder L–R Verdicts (`0` `SUPPORTED` Across Every Track):**
  - **Breast Xenium Scale Ladder (`576` unique axis × pair × graph × FOV tests under primary `within_type_tile_expr`):** **`0` `SUPPORTED`**, `107` (`18.6%`) `EXPLAINED_BY_ZONATION`, `77` (`13.4%`) `EXPLAINED_BY_ABUNDANCE`, `112` (`19.4%`) `NOT_TESTABLE`, `280` (`48.6%`) `NO_SIGNAL`.
  - **PDAC Multi-Tumour v3 (`78` consolidated records, `13` tumours):** **`0` `SUPPORTED`**, `60` (`76.9%`) `EXPLAINED_BY_ABUNDANCE`, `18` (`23.1%`) `NOT_TESTABLE`.
  - **PDAC `16`-Section Block-Bootstrap (`CXCL12→CXCR4 CAF→T`):** **`0` `SUPPORTED`**, `7` (`43.8%`) `NOT_TESTABLE`, `9` (`56.2%`) `NO_SIGNAL`.

---

## 5. Statistical Evidence & Uncertainty
- **Established evidence:** Gene sparsity, panel absences, `NOT_TESTABLE` fractions (`82.4%–87.3%` in PDAC; `100%` population-level in `n=1` Breast), `0/80` power-vs-zonation adequacy, and `45/45` passing QA checks.
- **Statistical association:** Weak exploratory directional trend for PDAC `CXCL12→CXCR4 (CAF→T)` (`Q > 1` in `69–100%` of tumours), not reaching robust multi-tumour support after zonation, spillover, and power controls.
- **Computational prediction:** Deferred to Stage E3 (no ML/GNN training executed in G0–E2).
- **Biological hypothesis / Unverified interpretation:** Biological ROI cell graphs (`Fig 2`) illustrate genuine excluded vs. infiltrated geometric contrast in PDAC U5-a and `CXCL12+`/`CXCR4+` cell-polygon layout in Breast Xenium, but proximity edges **do not** prove ligand–receptor binding, pathway activation, or functional suppression.

---

## 6. Biological Interpretation (Plain-Language Takeaway for Committee)
Standard spatial cell–cell communication pipelines often report either dramatic signaling networks (inflated by cell-type abundance, regional zonation, or boundary transcript spillover) or flat "negative" results interpreted as biological absence of checkpoint signaling. Our Phase 1 study proves **why neither naive interpretation is defensible**:
1. On targeted spatial assays like 280-gene Xenium V1 and 960-gene CosMx, key immunoregulatory genes (`PDCD1`, `CD274`, `CTLA4`, `TGFB1`) either sit near/below negative-probe background or are absent from the panel, and a biologically reasonable `65 µm` tumor-interface neighborhood rarely holds enough T cells (`median 7`) to detect realistic `1.25×–1.5×` signaling shifts.
2. When abundance, zonation (`block200`), spillover, and multiple testing are properly controlled, **zero L–R axes survive as confirmed spatial communication**—establishing that **detectability calibration (`Hypothesis 1`) is a prerequisite for any credible spatial tumor-immunology claim (`Hypothesis 2`)**.

---

## 7. Negative Findings & Self-Identified Plan Defects (Reported Transparently)
1. **`0 / 80` calibrated PDAC configurations** achieve adequate power (`>= 0.80` at `<= 1.5×`) without zonation false positives (`<= 0.10`).
2. **`0` L–R axes** reach `SUPPORTED` status across all `576` Breast scale-ladder tests and all `13` PDAC tumours.
3. **`99.34%` of Breast `65 µm` anchors and `100%` of PDAC U5-a crop anchors** fall below the `n_T >= 25` detectability floor.
4. **Plan Defect A1.5 (`Immune_Desert` vs `NOT_TESTABLE` overlap):** Routing `n_T < 25` to `NOT_TESTABLE` absorbs all `n_T < 5` immune deserts (`20.3%` of `65 µm` Breast anchors). Desert status is now visualized and reported **orthogonally** to testability (`Fig 3A`).
5. **Plan Defect A1.6 (Local-density confound in `S`):** `corr(S, n_cells) = -0.826` at `r = 100 µm`, requiring local cell count adjustment in any future multi-patient `(E, S)` study.

---

## 8. Limitations & Threats to Validity
- **Mendeley Cloudflare Block (`raw_meta_data_final.h5ad`):** Direct scripted download returned `HTTP 403 cf-mitigated: challenge` (not bypassed per policy). Therefore PDAC full-cohort molecular `S` across all `16` sections remains `NOT_AVAILABLE_PENDING_H5AD` (all PDAC H1/H2 tables used verified on-disk `results/pdac/` data; zero `S` values were fabricated).
- **Single-Patient Breast Xenium (`n = 1`):** Breast Xenium 2-FOV demonstrates methods and H1 sparsity only; multi-patient breast generalization awaits acquisition of a public multi-patient Xenium cohort (e.g., 10x 12-sample FFPE Breast or Broad Metastatic Breast Xenium 5K Atlas identified in `DATA_MANIFEST.json`).
- **Residual Circularity & Proxy Compartments:** Spatial `k=6` intratumoral vs. peritumoral classification depends on expression-derived cell-type calls; `T_FLOOR = 25` is conservatively transferred from per-section v3 calibration to per-disk screening.

---

## 9. Independent Validation Results
- **Codex Fallback QA (`src/phase1/qa_verify_phase1.py` -> `docs/phase1_design/freebuff_qa/PHASE1_QA_REPORT.md`):** **`45 / 45` PASS, `0` FAIL, `0` PENDING** across repo hygiene, G0 digests & `8/8` unit tests, E1 spatial compartment reconstruction, strict 9-gene pre-transform masking (`0/10,974` discrepancies), exact `120/120` one-section-per-tumour verification, zero-area compartment guard, and E2 scale-ladder / ROI graph schema & node-edge integrity.
- **Antigravity Independent Checks:** Independently re-ran `g0_intake_and_detectability.py` (bit-identical), verified `tests/test_phase1_g0.py` (`8/8`) and `tests/test_baseline_contracts.py` (`8/8`), and visually inspected all 4 high-resolution PNG figures before finalizing.

---

## 10. Files & Reproducible Execution Commands

| Stage | Script / Key Deliverables | Exact Verification Command |
|---|---|---|
| Hygiene | `FINDINGS.md`, `results/baseline_20261226/manifest.json` | `python3 -m pytest tests/test_baseline_contracts.py -q` |
| G0 | `src/phase1/g0_intake_and_detectability.py`, `tests/test_phase1_g0.py`, `results/phase1_g0/*` | `.venv/bin/python -B src/phase1/g0_intake_and_detectability.py && .venv/bin/python -m unittest tests/test_phase1_g0.py` |
| E1 | `docs/phase1_design/PRE_REGISTERED_ANALYSIS_PLAN.md`, `src/phase1/e1_continuous_es_and_power.py`, `results/phase1_e1/*` | `.venv/bin/python -I src/phase1/e1_continuous_es_and_power.py` |
| E2 | `src/phase1/e2_scale_ladder_lr_and_graphs.py`, `results/phase1_e2/*` | `.venv/bin/python -B src/phase1/e2_scale_ladder_lr_and_graphs.py` |
| Figures | `src/phase1/generate_publication_figures.py`, `figures/phase1/Fig1..Fig4.{png,pdf}`, `figures/phase1/FIGURE_CAPTIONS.md` | `.venv/bin/python -B src/phase1/generate_publication_figures.py` |
| Full QA | `src/phase1/qa_verify_phase1.py`, `docs/phase1_design/freebuff_qa/{PHASE1_QA_REPORT.md,qa_summary.json}` | `.venv/bin/python -B src/phase1/qa_verify_phase1.py` |

---

## 11. Agent Contributions & Reassignment History
- **Codex:** Executed `G0` (`task_0b3bb5f08a66`, `8/8` tests), took over fallback QA (`task_815d6b005ae7`) after Freebuff's single-session account lock, caught 5 genuine E1 defects, and delivered `45/45` passing `qa_verify_phase1.py`.
- **Claude Code:** Locked `PRE_REGISTERED_ANALYSIS_PLAN.md`, executed `E1` (`task_71a04946de63`), transparently fixed and documented all QA catches (Amendments 1 & 2), and surfaced 2 self-identified plan defects (`A1.5`, `A1.6`).
- **GitHub Copilot:** Executed `E2` (`task_9076e723ae62`) across all 8 spatial scales, 3 null modes, PDAC v3 consolidation, and 3 biological ROI cell-graph JSON exports.
- **Freebuff:** Completed initial 9-file Milestone 1 QA audit (`publication/reviews/`); supervised `worker-start --agent freebuff` (`ctx_5687b35f2b63`) hit a single-session account lock (cleanly stopped and reassigned to Codex per fallback order); pull-only terminal `term_7897f733` remains queued with `H1_H2_EXPLANATION_AUDIT.md`.
- **Antigravity:** Orchestrated `run_118e4d098523`, prevented duplicate Claude writer (`ctx_de3ed5c34293` stopped cleanly), downloaded & verified Breast Xenium, applied approved hygiene fixes, built & visually verified all 4 publication figures (`Fig1`–`Fig4`), and authored milestone synthesis.

---

## 12. Compute Resources Consumed
- Local MacBook CPU only (all scripts run in seconds to ~2.5 min on CPU).
- Google Colab Pro: `0.00` compute units consumed (`235.25` CU balance preserved).
- Paid APIs / additional cloud credits: `$0.00`.

---

## 13. Recommended Next Step
1. **Unblock full-cohort PDAC `(E, S)` (optional 2-minute user step):** Download `raw_meta_data_final.h5ad` (`300.7 MB`, CC BY 4.0) from Mendeley (`doi:10.17632/kx6b69n3cb.1`) in your browser (or copy from your Windows machine) to `data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad` so `e1_continuous_es_and_power.py` automatically runs full 16-section continuous `(E, S)` across all 13 PDAC tumours.
2. **Acquire a Multi-Patient 10x Xenium Breast Cohort (e.g., Broad Metastatic Breast Xenium 5K Atlas or 10x 12-Sample FFPE Breast Custom Panel):** Higher gene coverage (5K vs. 280) and multi-patient replication (`n >= 12`) will directly test whether a broader panel breaks the Hypothesis 1 detectability floor observed on 280-gene V1.
3. **Proceed to Stage E3 (Traditional ML Baselines) ONLY on eligible multi-patient disjoint endpoints**—or move directly to drafting the *PLOS Computational Biology* / thesis chapters anchoring **Hypothesis 1 as Headline Result 1** using `Fig1`–`Fig4`.

---

## 14. Decisions Requiring Basil's Attention
1. Would you like to copy/download `raw_meta_data_final.h5ad` into `data/pdac/mendeley_pdac_smi/` so we immediately re-run full 16-section PDAC `(E, S)` and update `Fig3`?
2. Should we proceed next to acquiring one of the public multi-patient Xenium breast cohorts (`Broad 5K Atlas` vs. `10x 12-Sample FFPE Breast`), or move straight into **Stage E3 (Traditional ML baselines)** / thesis chapter drafting?
3. Are you satisfied with `Fig1`–`Fig4` (including the biological cell-polygon & cell-graph visuals in `Fig2`), or would you like any additional biological zoom/panel adjustments?
