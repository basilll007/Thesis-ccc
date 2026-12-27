# Statistical Audit (Independent)

**Agent:** Research Agent 04
**Date:** 2026-12-26
**Target:** Claude Code's proposed biostatistical methodology (spatial CCC audit, PDAC cohort, survival).

## 1. Pseudoreplication

- **Breast Xenium:** 7,163 cells from 2 FOVs of one sample are spatially autocorrelated. Treating cells as independent replicates is invalid. The project correctly labels breast as a single-sample diagnostic and anchors inference on 13 tumors. (G9, C01)
- **PDAC:** 16 sections from 13 tumors; three tumors contribute two sections. Tumor is the unit of inference; sections are not independent. Fisher combination assumes independence (M2).
- **Verdict:** Pseudoreplication risk is acknowledged in the documentation but must be enforced in every sentence of the manuscript. A one-section-per-tumor sensitivity analysis (R3) is needed.

## 2. Spatial autocorrelation

- Library-size vs local density is significantly coupled in a cell-type-specific way (epithelial rho=-0.203, p=5.3e-51; endothelial rho=-0.360; immune rho=-0.126). (E26)
- Moran's I is used to adjust effective block counts in the evidence ledger (n_eff). This is appropriate but depends on tile size.
- Radius-sweep z-score inflation (z_E grows with radius due to edge-count growth, not stronger signaling) was identified and repaired (G5). Any reuse of radius-sweep z-scores without the caveat is a defect.

## 3. Invalid independence assumptions

- Fisher combination of section-level p-values assumes independent sections; three tumors have two sections each. Violation inflates combined evidence. Sensitivity analysis (one section per tumor) required (M2, R3).
- Block bootstrap intervals from 13 tumors are coarse; report as approximate (S8).

## 4. Multiple hypothesis testing

- Corrections are applied within analyses, not across the many axes, annotations, nulls, and graphs explored. The study is exploratory; no single family-wise error rate is controlled. (S6)
- `results/benchmark_summary.csv` reports three uncorrected counts beside one BH-corrected count. Claim C03 recomputes all four after BH (29, 22, 10, 5). Raw summary numbers must not be quoted. (S2)
- Add-one p-values have a floor of 1/501 = 0.002 with 500 permutations; a z of 67 cannot be converted to a small p. Report z and permutation count together. (S3)

## 5. Selection bias

- Null model chosen after seeing data: 0, 1, 2 BH-significant sections under global, 200um block, 50um block nulls. (M1, C10)
- Graph choice (6-NN) is conventional, not derived; sweeps exist and belong in Supporting Information. (M7)
- Annotation dependence: headline varies across five annotations; protein rule failed (precision 0.077). (M5)

## 6. Statistical power

- Planted two-fold effect: 0% detection in two sections with few T cells; 49-100% in largest section. (C11)
- MDE_z = 0.218 for focal CXCL12 axis, underpowered for z_ref ~0.066. (C04)
- Survival: minimum detectable HR per SD ~1.37-1.40 at 80% power (75-81 events); effects of observed size (hypoxia HR 1.32) are below reliable detection. (model_dev report)
- Decoy audit: 30 replicates per class give wide intervals (3.3% pass rate has 95% CI 0.1%-17.2%). Report intervals with every rate. (S4)

## 7. Misleading confidence intervals

- Percentile bootstrap on 13 units is coarse; report as approximate. (S8)
- Q = E/M_exact is unstable when M_exact is small; block bootstrap addresses this for the headline; mention instability for sparse axes. (S7)

## 8. Inappropriate null models

- Global label permutation conflates expression compatibility and spatial layout; repaired by four separated nulls. (G3)
- Zonation control tested at one spatial scale (200um block null matched to planted gradient); apparent success may be scale-matched artifact. (M4, R2)
- Block nulls do not fully control all zonation scales.

## 9. Patient-level heterogeneity and confounding

- Treatment (chemoradiotherapy) not modeled; 13 tumors mix treated/untreated. (B4)
- T-cell identity rests on RNA; protein triangulation weak (median CD3 AUC 0.598). (B5)
- Bulk signatures mix cell types (C1Q signature tracks immune infiltration, rho=0.72). (model_dev report)
- Purity measures differ between cohorts (TCGA ABSOLUTE vs CPTAC pathology cellularity).

## 10. Post-hoc threshold selection

- Thresholds (e.g., 12um touching, 30um signaling radius) are partly conventional. Sensitivity sweeps exist (k, radius) and must be reported.
- Half-ligand retention (56.7%) and decoy rejection (3.3%) at FC=2.0 are upper-bound construct validity, not expected real-tissue power.

## 11. Can the analysis distinguish genuine evidence from artifacts?

Partially. The four-null ladder, distance rings, spillover control, and decoy audit substantially improve artifact rejection. However:
- Spillover is estimated, not measured (no protein channel).
- Zonation control at one scale.
- No independent replication cohort.
- Underpowered for small effects.

## 12. Statistically significant but biologically unimportant

- Q > 1 can be denominator-driven when M_exact is small, even when z_E < 0. (G3)
- High z-scores from radius inflation are not stronger signaling. (G5)
- scGPT link-prediction AUC comparisons may reflect feature dimensionality, not biology.

## 13. Non-significant but scientifically inconclusive

- With 23-26 T cells, power for a planted two-fold effect is zero; non-significance cannot be read as absence. (S1)
- 0/9 survival signatures at adjusted BH q<0.05; minimum detectable HR ~1.4; effects of observed size are below detection. (model_dev report)
- "Untestable" (panel lacks target) must be distinguished from "not supported." (B6)

## 14. Recommendations

1. Report all five nulls as primary result; state none was pre-registered.
2. Run one-section-per-tumor sensitivity (R3).
3. Report z and permutation count together; never extrapolate p.
4. Report intervals with every rate (decoy audit).
5. State the study is exploratory; no single FWER controlled.
6. Distinguish "untestable" from "not supported" everywhere.