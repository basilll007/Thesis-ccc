# T1 — Biostatistics & Computational Biology Research Design Proposal

**Run:** `run_118e4d098523` · **Task:** `task_28c573e36258` · **Author:** Claude (Biostatistics & Computational Biology) · **Coordinator:** Antigravity
**Date:** 2026-12-26 · **Status:** Phase 1 brainstorming milestone. No full training, no GPU allocation, no raw data modified.

---

## 0. Independent statistical audit (deliverable 1)

### 0.1 The existing baseline result is indistinguishable from chance

`results/baseline_20261226/metrics.csv` reports **mean ROC AUC 0.833**. I tested this against the actual pipeline rather than reasoning about it abstractly: I re-used `train_niche_baseline.pdac_example()` and `.evaluate()` and permuted the labels at patient level, 2000 draws, 1740 of which yielded valid stratified splits (seed 0).

| Quantity | Observed | Null (permuted labels) |
|---|---|---|
| mean ROC AUC | 0.833 | 0.509 ± 0.241 |
| **P(null ≥ observed)** | — | **0.126** |
| mean balanced accuracy | **0.472** | 0.509 |

**Conclusion: the AUC 0.833 is not evidence of signal (p = 0.126). 12.6 % of random label assignments match or beat it.** Three independent corroborations:

1. **Balanced accuracy is below the null mean** (0.472 vs 0.509) — i.e. worse than chance. A genuine classifier does not produce AUC 0.833 with sub-chance balanced accuracy. The two metrics disagree because AUC is computed on 4–5 points per fold.
2. **The per-fold pattern 1.0 / 1.0 / 0.5 is small-fold noise.** A fold with 2 positives and 2 negatives attains AUC = 1.0 with probability 1/6 under random ranking; with 2 and 3, probability 1/10. Two such folds are unremarkable.
3. **The model is over-parameterised**: 6 features fit on 8–9 training rows.

Additionally, **the target is not our research question**. The run classifies `CRT or CRTL vs Untreated` — *treatment status*, over 13 tumours. That is not immune exclusion versus immune suppression. The manifest is self-aware (`"purpose": "Provisional PDAC example, Agy export unavailable"`).

**Recommendation.** This number must not be quoted as a baseline anywhere in the thesis. It is a plumbing smoke test and should be flagged as such in the manifest. The code itself is sound — the patient-disjoint CV, the overlap assertion, the hash-pinned manifest and the schema validation are good practice and worth keeping. It is the *reporting* that is unsafe.

Reproduce: `.venv/bin/python -I /tmp/bgcheck/perm.py`

### 0.2 Verified repository and data state

- **There is no `data/` directory.** No raw Xenium or CosMx matrices on disk. Independently confirmed by Antigravity and by both peer agents.
- **Consequence: no gene-panel claim can currently be verified.** CXCL12, CXCR4, CD274, PDCD1, CD86, CTLA4, PTN, SDC4, TGFB1 must each be checked against the actual panel and detection rate before any hypothesis is written around them. This is a hard precondition, not a formality — see §5.
- The breast dataset is **Xenium V1 Human Breast 2-FOV**: two fields of view from **one sample**. n = 1 patient.
- PDAC derived results cover **13 tumours / 16 sections**.

### 0.3 The prior work already constrains this study severely

This repository is not greenfield. Prior workstreams have already run much of the analysis now being proposed, and the results were **largely negative**. Designing Phase 1 without inheriting these would repeat work that has already failed.

| Prior finding | Source | Consequence for this study |
|---|---|---|
| Edge-based CCC scores mostly mirror cell-type products | `docs/PDAC_SUMMARY_v2.md` | Abundance must be controlled, not assumed away |
| Q audit has **zero power at ~25 T cells**; 2 of 3 calibration sections are at 23–26 T cells, and 5 of 16 sections have <100 T cells | `docs/PDAC_SUMMARY_v3.md` | Most sections are below the detection floor |
| Every null except `block200` calls pure 200 µm expression zonation positive in **42–88 %** of simulations | `docs/PDAC_SUMMARY_v3.md` | Plain permutation nulls are not admissible |
| **No score/null combination is both sensitive at ≤1.5× and robust to zonation** (max pooled Q power 0.33) | `docs/PDAC_SUMMARY_v3.md` §Phase 2 | This is the central methodological obstacle |
| Macrophages touching a CAF carry **+23 % [17, 26]** excess CAF marker RNA | `model_dev/reports/MODEL_REPORT_v2.md` | Contact-scale signal is partly transcript misassignment |
| Neighbour prediction runs almost entirely through **same-type** neighbours | `docs/CHAIN_SUMMARY_v1.md`, model v1 | Cross-type "communication" is the weakest link |
| 44/44 signalling chains unsupported, with power ≤ 0.04 | `docs/CHAIN_SUMMARY_v1.md` | The chain framing is exhausted at this n |

**The single most important inherited constraint:** power and robustness are in direct opposition here. The nulls sensitive enough to detect a plausible effect are fooled by zonation; the null that is not fooled (`block200`) detects only a 2× effect, and only half the time.

---

## 1. What scientific question the proposed method answers

**Primary question.** Within a tumour, can spatially resolved transcriptomic measurements distinguish neighbourhoods that are *immune-excluded* (few T cells adjacent to tumour, T cells displaced to stroma) from neighbourhoods that are *infiltrated yet carry molecular evidence consistent with active suppression* (T cells present and adjacent, co-occurring with suppression-associated transcripts)?

**Framing decision — these are two axes, not one scale.** The prompt asks whether exclusion and suppression are independent dimensions. I propose we treat them as such and *test* the independence rather than assume it. Each neighbourhood receives two continuous scores:

- **E — exclusion score**: geometric. Derived from cell positions, the tumour boundary and cell-type calls.
- **S — suppression score**: molecular. Derived from expression of a prespecified suppression gene set.

A categorical read-out is then a *derived* quantity obtained by thresholding (E, S), reported alongside the continuous joint distribution. **I recommend the continuous representation as primary**, because: (a) the categories are not natural kinds and threshold choice silently drives the result; (b) binarising at this n discards most of the information and we have very little to spare; (c) the joint density of (E, S) directly answers the independence question, which a 2×2 table does not.

The four-way categorical read-out (excluded / infiltrated-with-evidence / infiltrated-without-evidence / desert-or-uncertain) is retained as a **secondary, descriptive** output, with a mandatory fifth outcome:

- **NOT_TESTABLE** — neighbourhoods below the detection floor. See §5.2; this is the most important category in the design.

**Secondary question.** Which ligand–receptor axes show spatial co-localisation beyond what abundance and zonation explain? Answered as a *screen that is expected to mostly return nulls*, reported with the detection floor attached to every negative.

## 2. Why this method is appropriate

**Continuous two-axis scoring with patient-level inference** is appropriate because it matches the failure modes this repo has already documented.

**On the 65 µm radius.** 65 µm is **not a contact scale**. At Xenium breast cell diameters (~8–15 µm) a 65 µm disk spans 4–6 cell diameters, area 13,273 µm², roughly 30–60 cells. It is a *niche* scale. Using it for contact-dependent interactions is a category error:

| Mechanism | Example axes | Appropriate scale |
|---|---|---|
| Contact-dependent, membrane apposition | CD274–PDCD1, CD86–CTLA4 | Delaunay adjacency, or ≤15–20 µm centroid-to-centroid |
| Matrix-sequestered, short range | TGFB1 (LAP/LTBP-bound), PTN–SDC4 (heparan-sulfate-bound) | ~20–50 µm |
| Diffusible chemokine gradient | CXCL12–CXCR4 (also HS-bound, so steep local gradients) | 65 µm plausible; bracket to 100–150 µm |

**Therefore radius is a prespecified sensitivity axis, not a tuned parameter.** We report the full curve over {Delaunay contact, 20, 40, 65, 100, 150 µm}. A result that exists at only one radius is a scale artefact and will be reported as such. 65 µm is retained as the *prespecified primary* for the secreted axes so that the primary analysis is fixed in advance, but it carries no special biological authority.

**The scale choice is bracketed by two confounders pulling in opposite directions** — this is the key design insight:

- **Short scale → maximal segmentation spillover** (+23 % excess CAF marker RNA in touching macrophages).
- **Long scale → zonation** (42–88 % false positives at 200 µm; 65 µm already sits inside this regime).

There is no safe radius. Every radius requires **both** a spillover control **and** a zonation-preserving null. This is why the sensitivity sweep is mandatory rather than optional.

**Breast vs PDAC heterogeneity.** These are not interchangeable and must not be pooled. Breast (n = 1 patient, 2 FOV) can **illustrate method only** — it cannot support any population-level claim. PDAC (13 tumours) is the only context with patient-level inference, and even there most sections fall below the detection floor. Recommendation: **PDAC is the primary context; breast is a methods demonstration**, stated as such.

## 3. Assumptions

Stated so they can be attacked:

1. **RNA co-expression is not communication.** Transcript counts are not protein, not surface protein, not ligand–receptor engagement, and not signal transduction. Every result is an *association*, and the word "communication" will not appear in a claim.
2. **No arbitrary mechanistic parameters.** On the mechanistic-modelling question: diffusion coefficients, degradation rates and receptor occupancy are **not identifiable** from a static, single-timepoint RNA snapshot. I recommend we do **not** fit a mechanistic model. Any transport/gradient model is exploratory sensitivity analysis with published, cited parameters and explicit assumptions — never a headline result. Substituting RNA counts for molecular concentration would be indefensible.
3. **Spatial dependence is the rule.** Cells are not independent; neighbourhoods overlap; adjacent neighbourhoods share cells. Inference unit is the **patient**, never the cell, edge or neighbourhood.
4. **Segmentation spillover is present and quantified** at +23 % [17, 26] for touching cells. It is not removed at segmentation level.
5. **Detection is incomplete and gene-dependent.** Low-abundance transcripts (checkpoints especially) may be unmeasurable. Prior work found T-cell states largely below CosMx background.
6. **Cell-type labels are expression-derived**, so any label built on them inherits partial circularity. This is mitigated, not solved (§5.1).
7. **Tissue boundaries and density vary**; disks near an edge sample less tissue and must be area-normalised or excluded by a prespecified rule.

## 4. Evidence required

- **Effect sizes with confidence intervals as the primary report.** Not p-values. The repo precedent (`+0.034 [0.018, 0.048] R²`) is the right format.
- **Patient-level inference**: patient-grouped CV and patient-level bootstrap. Multiple sections from one individual are dependent and must be grouped, never counted as replicates.
- **Spatial nulls**: `block200` (zonation-preserving) as the primary null, since it is the only one not fooled; the sensitive-but-fooled nulls reported alongside as an explicit sensitivity contrast. Cell-type-label-preserving randomisation so abundance is held fixed.
- **Multiplicity**: Benjamini–Hochberg across the full catalogue of axis × cell-type-pair × radius. The radius sweep **enlarges** the family — it does not come free, and will be counted in the correction.
- **A prespecified analysis plan committed before results are seen**, following existing repo practice (`model_dev/plans/v2_phase*.md`). Test selection after seeing p-values is excluded by construction.
- **Power/detection floor reported with every negative result**, so that "no effect" and "could not have seen an effect" are never conflated.

## 5. What could invalidate the conclusions

Ranked by how likely each is to actually sink the study.

### 5.1 Circularity (highest risk)
If the exclusion label is derived from the same transcripts used as features, the analysis is self-fulfilling. **There are currently no independent immune-phenotype labels in this repository** — no pathologist annotation, no IHC, no protein, no data at all. Mitigation: define **E from geometry** (positions, boundary, area) and **S from expression**, over disjoint gene sets, with held-out genes removed *before* normalisation, HVG selection, clustering and cell-typing — not merely dropped from the feature matrix. Residual leakage persists via expression-derived cell-type calls and **must be declared, not claimed solved**. The only transcript-independent label on disk is PDAC treatment status, which labels treatment, not phenotype.

### 5.2 The eligibility filter is confounded with the label (equally severe, easier to miss)
Statistical power requires a minimum T-cell count. **Excluded and desert neighbourhoods by definition contain few T cells.** Therefore any eligibility threshold preferentially deletes the positive class and biases the comparison toward infiltrated regions. With zero power at ~25 T cells and 5 of 16 sections under 100 T cells, this is not hypothetical. Mitigation: never filter-and-proceed. Low-count regions are routed to **NOT_TESTABLE** and reported; **the fraction routed there is itself a headline result.**

### 5.3 Zonation
Large-scale expression gradients mimic local interaction. Mitigated by `block200`, at the cost of detecting only ~2× effects.

### 5.4 Abundance
"Interaction" that is only cell-type frequency. Mitigated by label-preserving nulls and by the existing ratio Q = E/M construction.

### 5.5 Spillover
Especially at contact scale. Mitigated by the repo's pre-declared spillover rule and spillover-free gene sets (HLA-DRB1, HLA-DRA, SPP1, CD163, ITGAX).

### 5.6 Underpowering (the most likely actual outcome)
Prior calibration found **no null/score combination both sensitive at ≤1.5× and robust to zonation**. The honest expectation is that this study returns NOT_TESTABLE or null for most axes. **This must be acceptable in advance**, or the design will be pressured toward whichever configuration produces a p-value.

### 5.7 Panel coverage (a precondition, currently unverified)
If CD274/PDCD1/CTLA4/CD86 are absent or undetectable, the checkpoint hypotheses are not testable at all. A pathway failing detection yields **NOT_TESTABLE, not a null** — the distinction is essential for honest reporting.

## 6. Benchmarks

| Method | Role | Caution |
|---|---|---|
| **This repo's `ccc_audit`** (`framework/`) | **Primary benchmark.** Installable, 10/10 tests passing, reproduces thesis results, 5-way verdict incl. NOT_TESTABLE | Already calibrated against our own failure modes — do not reinvent |
| Squidpy `ligrec` | Baseline the repo already runs | Permutation null fooled by zonation |
| CellPhoneDB / CellChat | Standard reference | Non-spatial; mean-based; our v2 showed these mirror abundance |
| LIANA+ | Consensus scoring | Aggregates methods that share the abundance confound |
| SpatialDM | Bivariate spatial co-expression (Moran-style) | Closest competitor to our E/S construction; strongest novelty threat |
| COMMOT | Optimal-transport screened signalling, handles distance decay | Directly addresses our secreted-axis question |
| NicheNet | Ligand → downstream target prioritisation | Needs prior networks; our panel is too small |

**Novelty position, stated honestly.** Spatial LR testing is a crowded field; SpatialDM and COMMOT already do spatially-aware LR inference well. Our defensible contribution is **not** a new LR score. It is the **calibrated audit**: quantifying when these methods *cannot* detect an effect, and separating exclusion from suppression as independent axes with an explicit not-testable outcome. The negative-result calibration is the novel asset. A literature evidence matrix with verified DOIs is required before any novelty claim is made — and I will not fabricate citations to fill it.

## 7. How success and failure will be measured

**Success is a trustworthy answer, not a positive one.**

- **Primary**: the (E, S) joint distribution with patient-level bootstrap CIs, and a test of whether E and S are independent axes.
- **Pass criteria, prespecified**: effect survives the zonation-preserving null, the spillover control and BH correction; is directionally consistent across patients; and is stable across the radius sweep.
- **Explicit failure outputs, all publishable**: EXPLAINED_BY_ABUNDANCE, EXPLAINED_BY_ZONATION, EXPLAINED_BY_SPILLOVER, NOT_TESTABLE.
- **Every negative carries its detection floor.** A null without a power statement is not a result.
- **Pre-registration**: plan committed before results are seen; deviations logged.
- **Interpretation of negatives**: given prior calibration, a null is most plausibly a power statement about the assay, not evidence of biological absence — and will be worded that way.

## 8. Computational resources

Phase 1 requires **no GPU**. The repo precedent is strongly in favour of modest CPU work: a full slide audit processed 74,793 cells in 3.10 s under 220 MB RAM, and the GPU graph model was **not better** than aggregated CPU baselines (+0.0025 [−0.013, 0.015]), nor did it transfer externally.

- **Phase 1 (now)**: CPU only. Panel verification, geometry, scoring, permutation nulls. Minutes to low hours.
- **Nulls**: 500–2000 permutations × axes × radii is the dominant cost; vectorised and embarrassingly parallel. CPU multicore sufficient.
- **Storage**: the Xenium bundle is ~379 MB; PDAC CosMx larger. **Data must be downloaded first** — currently absent.
- **GPU**: not justified by current evidence. Any request should follow a demonstrated CPU bottleneck.

---

## 9. Unresolved issues and recommended next action

**Blocking:**
1. **No data on disk.** Panel coverage and detection rates for all candidate genes are unverifiable until the bundles are downloaded. No hypothesis should be finalised before this.
2. **No independent phenotype labels exist.** Residual circularity cannot be fully eliminated with what we have; it can only be minimised and declared.
3. **The power ceiling may be binding.** Prior calibration suggests the primary question may be unanswerable at available n. We should decide *in advance* that a NOT_TESTABLE verdict is an acceptable thesis outcome.

**Recommended next action, in order:**
1. Flag `results/baseline_20261226/` as a smoke test, not a result (§0.1).
2. Download the datasets; produce a per-gene detection table before any further design.
3. Reuse `ccc_audit` rather than building new scoring machinery.
4. Commit the prespecified analysis plan before results are seen.

**Scope discipline.** I did not write the other six deliverable documents (STATISTICAL_ANALYSIS_PLAN, BIOLOGICAL_HYPOTHESES, MECHANISTIC_MODELING_PLAN, SPATIAL_NULL_MODELS, LITERATURE_EVIDENCE_MATRIX, STATISTICAL_LIMITATIONS). Two reasons: my assignment grants exclusive write access to this file only, and writing a hypotheses document or a literature matrix before panel coverage is verified would mean committing to hypotheses that may be untestable and citations I have not checked. I recommend they follow step 2.
