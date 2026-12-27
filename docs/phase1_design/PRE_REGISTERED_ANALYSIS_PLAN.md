# Pre-Registered Analysis Plan — Stage E1

**Run:** `run_118e4d098523` · **Task:** `task_71a04946de63` · **Author:** Claude (Biostatistics & Computational Biology)
**Date:** 2026-12-26 · **Status:** LOCKED before results are examined. Seed 42. CPU only.

Protocol amendment accepted: **H1 (Measurement & Detectability) is Headline Result 1**, and NOT_TESTABLE / negative outcomes are formally primary thesis outcomes.

---

## 0. Panel verification (gating step, completed before locking)

The S-gene set and the pathway list could not be locked until the panel was verified. It now has been, against `data/raw/10x_xenium_breast/cell_feature_matrix.h5` (280 genes, 7,275 cells, 2 FOV, n = 1 patient).

### 0.1 Candidate pathway verdicts — these are Headline Result 1

| Pathway | Genes | Panel | Detection rate | **Verdict** |
|---|---|---|---|---|
| CXCL12–CXCR4 | CXCL12 / CXCR4 | both present | 0.184 / 0.387 | **TESTABLE** |
| PTN–SDC4 | PTN / SDC4 | both present | 0.344 / 0.419 | **TESTABLE** |
| CD86–CTLA4 | CD86 / CTLA4 | both present | 0.031 / 0.013 | **MARGINAL** |
| CD274–PDCD1 | CD274 / PDCD1 | both present | 0.0073 / **0.00069** | **NOT_TESTABLE** |
| TGF-β axis | TGFB1, TGFBR1, TGFBR2 | **ABSENT from panel** | — | **NOT_TESTABLE (not measured)** |

**PDCD1 is detected in 6 cells out of 7,275 — 6 transcripts in the entire specimen.** The flagship checkpoint axis of the original research question cannot be measured on this assay. TGF-β is not on the panel at all. Also absent: IDO1, FAP, SELENOP, SPP1, HLA-DRA, HLA-DRB1, CCL19, CCL21, CXCL9, CXCL10.

**These are measurement facts, fixed before any hypothesis is tested, and they are not null results.** A pathway that fails detection is reported as NOT_TESTABLE.

### 0.2 Geometry verification — the 65 µm scale, measured

| Quantity | Measured value |
|---|---|
| Cells / bounding area | 7,275 / 0.908 mm² = **8,008 cells/mm²** |
| Median cell area | 83.0 µm² → **equivalent diameter 10.3 µm** |
| T-cell proxy (CD3E+ or CD8A+) | **639 cells (8.8 %)**, density 703 /mm² |
| Tumour proxy (EPCAM+) | 6,059 cells (83.3 %) |

A 65 µm disk therefore spans **~6.3 cell diameters and contains ~106 cells**, confirming 65 µm is a *niche* scale, not contact. Expected T cells per disk by radius:

| r (µm) | 30 | **65** | 100 | 150 | 250 |
|---|---|---|---|---|---|
| expected T / disk | 2.0 | **9.3** | 22.1 | 49.7 | 138.1 |
| expected cells / disk | 22.6 | 106.3 | 251.6 | 566.0 | 1572.3 |

**The central H1 result, locked in advance: at r = 65 µm a neighbourhood carries ~9 T cells, roughly one third of the ~25-T-cell level at which the prior v3 calibration measured *zero* power.** Reaching 25 T cells requires r ≈ 106 µm, which pushes into the zonation regime where 4 of 5 nulls show 42–88 % false positives. The tissue is only 1228 × 746 µm, so r = 150 µm disks span a fifth of the specimen and overlap almost completely.

This is the power-versus-robustness squeeze, now quantified in real data rather than asserted.

---

## 1. Locked definitions

### 1.1 Continuous geometric Exclusion, E

E uses **only** cell positions, cell areas and cell-type calls. No expression beyond the type call enters E.

**Anchors.** Interface-tumour cells: a tumour-proxy cell with ≥ 1 non-tumour cell within 20 µm (one cell diameter ≈ 10.3 µm, so 20 µm is nearest-neighbour contact). Anchors are the tumour–stroma interface, which is where exclusion is defined.

For anchor *a* and radius *r*, over disk *D(a, r)*:

- `n_T(a)` = T-proxy cells in *D*; `n_tot(a)` = all cells in *D*.
- Compartments: tumour cells vs non-tumour cells in *D*. Compartment area is estimated as the **sum of member cell areas** (`cell_area`), which normalises for irregular boundaries and variable local density without assuming the disk is full tissue.
- Densities ρ_in = T cells in tumour compartment / area_in; ρ_out = T cells in stromal compartment / area_out.

**Primary exclusion index**

```
E(a, r) = log2( (rho_out + eps) / (rho_in + eps) ),   eps = 1e-6 cells/um^2
```

High E = T cells present in the neighbourhood but held in stroma, i.e. **excluded**. E ≤ 0 = infiltrated. E is continuous and signed.

**Secondary geometric measures** (always defined, reported alongside):
- `d_nearest_T(a)` = Euclidean distance from anchor to nearest T-proxy cell (µm). Censored at r and flagged when no T cell lies within r.
- `tissue_coverage(a)` = Σ cell_area in *D* / πr², the boundary-area normalisation. Anchors with coverage below the 5th percentile are flagged `EDGE_TRUNCATED`.

**No low-T disk is ever filtered out.** Low-T disks are the excluded/desert phenotype; removing them would delete the positive class (see §3).

### 1.2 Disjoint molecular Suppression, S

**Gene-set disjointness is enforced by construction.** Two fixed, non-overlapping sets:

- **Typing genes** (define cell identity, never enter S): EPCAM, KRT8 (tumour); CD3E, CD8A (T); ACTA2, PDGFRB (stromal); ITGAX, C1QA, CD163 (myeloid).
- **S genes** (suppression-associated, panel-verified, never used for typing): CD274, CTLA4, LAG3, HAVCR2, TIGIT, FOXP3, CD86, MRC1, PDCD1.

**Pre-transform masking.** The per-cell size factor is computed from **non-S genes only**. S genes are removed before any normalisation, so they cannot influence the size factor, and no clustering or HVG step is applied to them at any point.

```
size_factor(c) = sum of counts over all genes NOT in S
S_raw(a, g)    = sum_{c in D} count(c, g) / sum_{c in D} size_factor(c)
S(a, r)        = mean over informative g of z_g( S_raw(a, g) )
```

z-scoring is per gene across anchors within specimen. A gene is **informative** if its specimen-wide detection rate ≥ 0.01; others are reported per-gene but excluded from the composite with the exclusion recorded. On the verified panel this drops **PDCD1 (0.00069)** from the composite.

**Residual circularity — declared, not solved.** E depends on cell-type calls, which are expression-derived (EPCAM/KRT8/CD3E/CD8A). E and S therefore share the assay and the segmentation, though not a single gene. This is mitigation, not independence, and every reported E–S association carries this caveat.

### 1.3 NOT_TESTABLE routing rule (mandatory, locked)

An anchor is `NOT_TESTABLE` if **either**:

1. `n_T(a) < 25` — the v3 empirical detection floor. *Transfer assumption, declared:* the floor was established per section for the Q audit; applying it per disk is a conservative transfer and is labelled as such.
2. `informative_S_genes(a) == 0`.

Otherwise `TESTABLE`. NOT_TESTABLE anchors are **reported, never dropped**, and the testable fraction is itself a headline number. Anchors flagged `EDGE_TRUNCATED` are reported separately and excluded from the primary E–S estimate only.

### 1.4 Secondary 5-way categorisation (descriptive only)

Applied **only to TESTABLE anchors**, with within-specimen thresholds τ_E = median E, τ_S = median S (declared arbitrary; the continuous (E, S) distribution is primary):

| Category | Rule |
|---|---|
| `Immune_Desert` | n_T(a) < 5 |
| `Excluded` | E > τ_E and S ≤ τ_S |
| `Infiltrated_with_S` | E ≤ τ_E and S > τ_S |
| `Infiltrated_no_S` | E ≤ τ_E and S ≤ τ_S |
| `Intermediate_Mixed` | E > τ_E and S > τ_S |
| `NOT_TESTABLE` | per §1.3, overrides all |

---

## 2. Hypothesis 1 — Measurement & Detectability (Headline Result 1)

**H1 claim.** The detectability floor of single-cell spatial transcriptomics, not biology, governs which tumour-immune questions are answerable at achievable sample sizes.

**Locked thresholds.** A configuration (gene, radius, null) is declared *adequately powered* only if **power ≥ 0.80 at effect ≤ 1.5× while zonation FPR ≤ 0.10**. Both conditions, jointly.

**Analytical MDE.** For Poisson counts with per-cell rate λ (gene detection rate), n cells per group, two-sided α = 0.05, power 0.80, variance-stabilised:

```
MDE_fold(n, lambda) = ( 1 + (z_{0.025} + z_{0.20}) / sqrt(n * lambda) )^2
```

Evaluated across n_T ∈ {5, 10, 25, 50, 100, 250, 500, 1000} and detection rate ∈ {0.001, 0.01, 0.05, 0.10, 0.25, 0.50}.

**Effective sample size.** Overlapping disks are not independent. `n_eff = n_anchors / design_effect`, design effect declared from anchor spacing relative to r; reported explicitly so the inflation is visible.

**Empirical power** is taken from `results/pdac/v3_phase2/calibration_table.csv` and `calibration_deliverable.csv` across nulls {global, block200, block100, block50, dist} and effects 1.0–2.0×, and merged with the analytical curves into one table for publication Fig 1.

Prior values that H1 will reproduce and extend (already in the repo, not re-derived here): Q under block200 is the only null not fooled by zonation (FPR 0.02 at f = 1.5) but reaches power 0.163 at 2×; the sensitive nulls (global, block100, dist) are fooled at 0.19–0.29. **No score/null pair satisfies the locked adequacy criterion.**

## 3. Hypothesis 2 — Spatial phenotypes (conditional on H1 floors)

Tested **only** on TESTABLE anchors; if that set is empty or trivially small, H2 is reported as NOT_TESTABLE and that is the result.

- **H2.0 (independence of axes).** H0: Spearman ρ(E, S) = 0. Tested by **spatial block bootstrap** (tissue partitioned into 200 µm blocks, blocks resampled with replacement, 2000 draws) so spatial dependence is respected. In breast this is **n = 1 specimen, exploratory only** — no population inference, labelled on every output.
- **H2.1 (pathway enrichment).** Deferred to E2; not tested here. The panel verdicts in §0.1 already restrict it to CXCL12–CXCR4 and PTN–SDC4.
- **Patient-level sensitivity (resolves Freebuff M2).** 3 of 13 PDAC tumours contribute multiple sections, so Fisher-style pooling across 16 sections treats dependent sections as independent. Sensitivity: recompute the v3 headline over all `one-section-per-tumour` selections from `results/pdac/v3_phase1/headline_by_null.csv`, reporting the distribution of outcomes across choices rather than one arbitrary pick.

**Rejection criteria.** Effect must (a) survive the zonation-preserving null (block200), (b) survive BH correction across the full family of gene × radius × null, (c) be directionally consistent across the radius sweep {30, 65, 100 µm}. Failing (c) is reported as a scale artefact.

**Interpretation of negatives.** Given §2, a null is most plausibly a statement about assay detectability, not biological absence, and will be worded that way with its MDE attached.

## 4. What would invalidate this

1. **Circularity** via expression-derived type calls (§1.2) — mitigated, declared, not eliminated.
2. **The eligibility/label confound** (§1.3) — handled by routing, not filtering.
3. **Segmentation spillover** (+23 % [17, 26] measured in this repo) inflates contact-scale signal; worst at r = 30 µm.
4. **Zonation** inflates r ≥ 65 µm; only block200 resists it.
5. **n = 1 patient in breast.** No population claim is possible. PDAC U5-a supplies geometry only (61 T cells in 8,000), no expression.
6. **T-proxy by marker thresholding** is coarse; CD3E/CD8A detection is 0.045/0.053, so T-cell calls are themselves detection-limited.

## 5. Outputs (all under `results/phase1_e1/`, seed 42)

| File | Contents |
|---|---|
| `h1_power_mde_curves.csv` | Empirical (v3 calibration) + analytical MDE/n_eff curves — Fig 1 |
| `e1_breast_xenium_es_anchors.csv` | Continuous (E, S) per anchor, r ∈ {30, 65, 100} µm, with category + NOT_TESTABLE flag |
| `e1_pdac_u5a_crop_geometric_e.csv` | Geometric E only on 8,000-cell U5-a crop, r ∈ {30, 65, 100} µm, `S = NOT_AVAILABLE_PENDING_H5AD` |
| `e1_pdac_one_section_per_tumour_sensitivity.csv` | One-section-per-tumour sensitivity over 13 tumours |
| `e1_independence_and_summary.json` | E–S block-bootstrap independence test, TESTABLE vs NOT_TESTABLE counts, panel verdicts |

**No S value is ever fabricated for PDAC.** If `data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad` later appears, the script detects it and runs the full 16-section (E, S) automatically; until then PDAC is geometry-only by design.

---

**Locked 2026-12-26 before results were examined.** Deviations will be logged in the E1 completion report with reasons.

---

## Amendment 1 — QA Deviation & Bug-Fix Log (2026-12-26)

The plan text above is preserved exactly as locked. This amendment records deviations found after locking. Three bugs were caught by **independent QA from Codex** (`msg_5d263260fa8d`, `msg_ec1fafd348d9`), relayed via Antigravity; two further defects were self-identified. All fixes are in `src/phase1/e1_continuous_es_and_power.py` and the outputs were regenerated.

### A1.1 — CRITICAL: geometric compartment was determined by the focal cell's own label
`label_cells()` assigns mutually exclusive types with the T-cell call winning, so `m_T & m_tum` was **always False** and intratumoral T count was identically 0 in every anchor of both datasets. E then collapsed to `log2(rho_out/eps)`, a monotone function of peritumoral T density on a scale set by the arbitrary `eps`.

**Fix:** new `spatial_compartment()` classifies every cell by its surroundings, independent of its own label — intratumoral if ≥ 50 % of its k = 6 nearest **non-self** neighbours are tumour cells.

**Effect of the fix (this is why it mattered):**

| Diagnostic (r = 100 µm) | Before | After |
|---|---|---|
| fraction of anchors with zero intratumoral T | 1.000 | 0.018 |
| corr(E, log2 ρ_peritumoral) | **1.0000** | 0.952 |
| sd(E) | 0.38 | 5.01 |
| naive Spearman ρ(E, S) | **−0.836** | **+0.182** |

The pre-fix ρ = −0.836 (p ≈ 1e-103) was **entirely an artefact** of the bug plus a shared density confound. It was never reported as a finding.

Post-fix, both compartments are genuinely populated (breast r = 65 µm: intratumoral T nonzero in 3,613/3,658 anchors, 22,765 total; stromal 4,576).

### A1.2 — HIGH: S-gene mask leaked into the size factor
`s_set = set(informative)` masked only the 7 informative genes, leaving **CD274 and PDCD1 inside the size-factor denominator**, violating the §1.2 nine-gene pre-transform rule.

**Fix:** mask all 9 `S_GENES` before computing size factors, with a runtime assertion that no S gene survives into the denominator.

### A1.3 — MEDIUM: exact PDCD1 count
§0.1 and §1.2 describe PDCD1 as "detected in 6 cells / 6 transcripts". The exact raw figures are **5 cells of 7,275 (rate 0.0006873), 6 transcripts**. The locked text is left unaltered; this is the correction. CD274 for reference: 53 cells, 61 transcripts. The NOT_TESTABLE verdict is unchanged.

### A1.4 — QA addendum: `meets_locked_criterion` over-claimed
The flag was being set on analytical and per-section rows that never evaluate zonation FPR, and the pooled rule did not enforce effect ≤ 1.5×.

**Fix:** `meets_locked_criterion` is now reserved **strictly** for the 80 pooled rows where power *and* zonation FPR are both measured *and* effect ≤ 1.5×. Partial evidence moved to `meets_mde_le_1p5` and `meets_power_ge_0p8`; the joint flag is left blank elsewhere. `n_eff` and `design_effect_r65` columns added, using the overlap multiplicity measured from the real anchor geometry.

### A1.5 — SELF-IDENTIFIED: the `Immune_Desert` category is unreachable by construction
§1.4 assigns `Immune_Desert` when `n_T < 5`, but §1.3 routes `n_T < 25` to `NOT_TESTABLE` first. Since 5 < 25, **the category can never be assigned** — confirmed, 0 assignments at every radius.

This is not a coding slip but **the eligibility/label confound reproducing itself inside the plan**: the neighbourhoods the category is meant to name are exactly the ones the power floor removes. 20.3 % of r = 65 µm anchors have n_T < 5 and all are absorbed into `NOT_TESTABLE`. The definitions are left as locked; the defect is recorded in `e1_independence_and_summary.json` under `PLAN_DEFECTS_FOUND` and must be resolved in E2 by reporting desert status **orthogonally** to testability rather than as a competing category.

### A1.6 — SELF-IDENTIFIED: S retains a density confound
`corr(S, n_cells) = −0.826` at r = 100 µm. S is a per-size-factor ratio and therefore falls as neighbourhood size grows. Any E–S association must be adjusted for local cell count before it can be interpreted; unadjusted correlations are `EXPLAINED_BY_ABUNDANCE` in the repo's own framework terms. Carried to E2 as a required covariate.

---

## Amendment 2 — Zero-Area Compartment Guard (2026-12-26)

Caught by Codex QA (`msg_622aec8ac61f`) after Amendment 1 passed verification.

**Defect.** When a disk contained **no** intratumoral cells or **no** stromal cells, the corresponding compartment area was 0 and the density was forced to `0.0`. An undefined density was thereby silently treated as a measured zero, making E an artefact of `eps` — the same failure class as A1.1.

**Scope (measured).** 6,235 of 10,974 breast anchor-rows and 1,808 of 9,060 PDAC rows. Critically, this included rows that were otherwise *eligible*: 1 of 25 TESTABLE anchors at r = 65 µm and 21 at r = 100 µm.

**Fix.** Densities are `NaN` when their compartment is empty; `E_exclusion` is `NaN`; a new boolean column `no_compartment_support` flags the row; and the row is routed to `NOT_TESTABLE` with reason `no_compartment_support`. **All rows are retained** — nothing is dropped. `not_testable_reason` now reports every applicable reason, `&`-joined.

**Effect on results.**

| | Before A2 | After A2 |
|---|---|---|
| TESTABLE at r = 65 µm | 25 | **24** |
| TESTABLE at r = 100 µm | 392 | **371** |
| H2.0 Spearman ρ(E, S), r = 65 | +0.0146 [−0.627, +0.365] | **+0.0287 [−0.651, +0.365]** |

The primary block bootstrap was recomputed (1,834 valid draws of 2,000). **The conclusion is unchanged: the CI still spans nearly the full range of ρ and does not exclude zero.** H2 remains NOT_TESTABLE at this sample size.

Not-testable reasons at r ∈ {30, 65, 100} µm combined: `n_T<25 & no_compartment_support` 6,213; `n_T<25` 4,344; `no_compartment_support` alone 22.
