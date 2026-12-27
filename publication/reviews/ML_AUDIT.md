# Machine Learning Audit (Independent)

**Agent:** Research Agent 04
**Date:** 2026-12-26
**Target:** Codex's proposed ML methodology (model_dev v1/v2, neighbourhood prediction, survival).

## 1. Target leakage

- Neighbourhood features can encode the target's own signal via segmentation spillover: macrophages touching CAFs carry 23% excess CAF-marker RNA. Cross-type "CAF contribution" is confined to touching cells and fails spillover checks. (C12, model_dev report Phase 1)
- The CAF-expression contribution Q follows the contamination gradient (touching +0.008, near +0.004, separated -0.004), consistent with spillover, not signaling.

## 2. Patient leakage

- Grouped CV by tumor is used (13 tumors). This is correct. Risk: any cell-level split would leak patient identity. Must be verified in all CV code paths.
- Survival cohorts: TCGA/CPTAC patient-level; no patient appears in both (distinct cohorts). OK.

## 3. Tissue leakage

- Breast Xenium is a single sample; no cross-tissue generalization claimed. Correctly labeled diagnostic.
- GSE310352 external set was not used in v2 (avoids leakage but also no external validation).

## 4. Feature leakage

- Adding a per-cell contamination covariate and removing CAF-shared genes (SELENOP, CD9, LGALS3) is the correct spillover control. The adjusted model still shows near-zero cross-type share on XGBoost.
- Library-size/density features must be checked for collinearity with the target (sender count collinearity addressed by Adjusted Level 4 in evidence ledger).

## 5. Global preprocessing leakage

- Scaling/normalization must be fit within CV folds. The report does not explicitly state this; verify. (Risk: global standardization leaks test distribution.)
- PCA-50 embeddings used as features; PCA must be fit on training folds only.

## 6. Circular phenotype classification

- "Immune exclusion vs infiltration" labels may be derived from the same expression features used for prediction, risking circularity. Need explicit label provenance independent of model features.
- Consensus T labels vary across five annotation strategies; no single "validated" label exists. (M5)

## 7. Artificial class separation

- Synthetic decoy audit (6 classes) tests construct validity; unadjusted tests accept 100% of count-only decoys. Conditioning reduces to 3.3%. This demonstrates that apparent performance can be artifact-driven. (C06)
- Base-rate law: even after conditioning, PR+ = 0.487 at prevalence 0.035. High pass rates do not imply true signaling.

## 8. Label imbalance

- Rare cell types: endothelial n=49, immune n=361. Self-loop bias peaks at 2.04% for rare types. (C02)
- Imbalance across tumor sizes and T-cell counts (23-26 in small sections) drives power variation.

## 9. Hyperparameter overfitting

- XGBoost configuration tuned in v1; Phase 2 used full grid. Phase 1 used v1-selected config. Inconsistent tuning across phases complicates comparison.
- GraphSAGE vs XGBoost comparison: +0.0025 R2 [-0.013, 0.015], within noise; no statistically significant advantage.

## 10. Unfair model comparisons

- scGPT GraphSAGE link-prediction framing compared undirected cosine similarity to directed LR-specific edge scores — unfair. (G11)
- Graph model estimate (+0.019) vs aggregated models (XGBoost -0.005, ridge +0.009) disagree; none agrees; all aggregated are smaller. Report as model-dependent range. (model_dev report)
- Deep learning must be compared on identical splits with identical features.

## 11. Test-set contamination

- No explicit statement that test sets are never used for feature selection or threshold tuning. Verify.
- Decoy audit thresholds (FC=2.0) are fixed by design, not data-driven; good.

## 12. Misleading evaluation metrics

- R2 pooled held-out over grouped CV; with 13 tumors, intervals are coarse.
- AUC for link prediction (scGPT 0.7011 vs PCA 0.9786) reflects feature quality for edge existence, not communication biology.
- Survival HRs in underpowered cohorts (75-81 events) with wide CIs.

## 13. Unsupported SHAP interpretation

- SHAP values are not reported in the reviewed artifacts; if used, they must not be interpreted as causal feature importance or biological mechanism. Tree SHAP reflects predictive contribution under the model, not causal effect. (Not currently a primary claim; flag for any future use.)

## 14. Hypothetical failure cases (apparently excellent performance from bad design)

1. **Count-only decoy passes unadjusted tests 100% of the time.** A model that merely counts nearby senders would look like a communicator. Mitigation: sender-count conditioning (Adjusted Level 4).
2. **Carry-over decoy (spillover) passes 96.7% unadjusted.** A model that reads bled transcripts would look like signaling. Mitigation: spillover-free gene set S, distance bins, contamination covariate.
3. **Regional field decoy passes 70% unadjusted.** Zonation alone can produce apparent coupling. Mitigation: within-type-tile null.
4. **Radius inflation.** z_E grows monotonically with radius due to edge count; a larger radius looks like stronger signal. Mitigation: track Q and wtt100 z alongside z_E.
5. **Patient leakage.** Cell-level CV would inflate R2 dramatically. Mitigation: tumor-grouped CV.
6. **Self-loop bias.** Including i==j pairs inflates same-type baselines up to 2.04% for rare types. Mitigation: M_exact.
7. **Sparse-gene ratio artifact.** PDCD1 (5/7163 cells) yields dQ=+0.221 from dM~1e-6. Mitigation: detection-rate gating and evidence ceiling.

## 15. Tests to detect these failure cases

- Decoy audit (6 classes, 30 reps each) with pass rates and binomial CIs. (Implemented)
- Spillover control checks (a) distance bins, (c) contamination covariate, (d) negative controls. (Implemented)
- Grouped CV by tumor; verify no cell from a tumor appears in both train and test.
- Reproduction check: re-run breast 6-NN and 15um 4-axis; compare <1e-8.
- Nearest-neighbour defect probe: 500 random points.
- Evidence ledger: 0/8 axes reach E4; base-rate PR+ reported.

## 16. Recommendations

1. Enforce tumor-grouped CV in all code paths; add an assertion.
2. Add a leakage test: neighbor features must not encode target via spillover (use gene set S).
3. Report cross-type share as a model-dependent range.
4. Do not use scGPT/CellGemma/Arc claims until they pass patient-grouped CV ablation.
5. Do not interpret SHAP as causal.
6. Pre-register CV splits and hyperparameter grids.