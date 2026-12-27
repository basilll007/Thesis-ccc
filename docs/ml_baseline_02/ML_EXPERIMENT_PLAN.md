# What can a neighbourhood predict?

**Current recommendation — audit and describe.** No eligible supervised Xenium endpoint exists locally. The first prospective question is whether an unseen patient's independently assessed excluded regions can be distinguished from infiltrated regions with separate molecular evidence consistent with suppression. This is a conditional contrast. It cannot by itself show the model distinguishes suppression among infiltrated regions.

## Freeze the endpoint first

1. Two blinded readers classify a registered interface using independent histology and immune staining with a locked rubric. Exclusion requires immune presence outside with limited entry. Infiltration requires entry into tumour. Record desert (scarce on both sides), mixed/intermediate, disagreement and unassessable separately. Preserve both readings, report agreement and adjudicate blinded. Define intensity, geometry and uncertainty thresholds externally before scoring.
2. Independently assess a prespecified compartment-specific molecular or protein program using separate measurements, registered regions, positive and negative controls and a fixed threshold. Distinguish evidence present, adequate assay without evidence, and NOT_TESTABLE. Sparse cells, panel gaps, background and failed power checks receive reason codes. No minimum T count for inclusion. Report the full spatial-by-evidence table and NOT_TESTABLE fraction by patient, batch and class before metrics. No inference of functional suppression from transcript abundance.
3. For the binary benchmark code excluded as 0 regardless of molecular testability, infiltrated with evidence as 1. Keep all other states visible outside that estimand. Report coverage and imbalance from asymmetric evidence requirements. If differential testability dominates, withhold the combined claim. Separately test infiltration vs exclusion regardless of evidence, then evidence vs adequate no-evidence within infiltrated regions matched or stratified by T abundance. If the latter fails, limit interpretation to spatial discrimination. Never report binary scores as population screening accuracy.
4. For the independent contrast first use molecular predictors disjoint from the adjudication assays. Compare spatial-only and combined views. With expression-derived masks or marker calls downgrade to a surrogate. For a geometric rule predict a continuous inside-minus-outside T density from disjoint nonimmune lineage molecular summaries only. Ban T markers, proportions, geometry, graph and their descendants. Conversely predict a held-out lineage program from architecture alone, without expression-derived labels using those genes. Score continuous outcomes by patient-macro MAE against training median and secondary R². Do not dichotomize to improve scores.
5. Without adequate measurements stop at maps, marginal distributions, per-patient contrasts and testability. If full unlabeled matrices arrive, explore standardized PCA and hierarchical clustering. Consider Gaussian mixtures only with plausible component structure. Repeat with patient subsampling and consensus co-assignment, compare adjusted Rand agreement on common anchors and check batch dependence. No cluster validation by embedding appearance or relabelling clusters as truth.

Use the existing framework interaction verdicts as a separate diagnostic where applicable (framework/tests/test_unit.py). Check abundance, zonation and spillover explanations and calibrate nulls locally. A SUPPORTED interaction is not a phenotype. The low-power simulations in docs/PDAC_SUMMARY_v3.md motivate local checks, never a universal T-cell cutoff.

## Ranked implementation after approval

|Rank|Candidate|Reason to proceed or stop|
|---|---|---|
|1|Training patient-weighted prevalence, then technical-only ridge logistic|Establish a constant probability and detect assay shortcuts.|
|2|L2 logistic, C in 0.1, 1, 10|Default. Standardized signed effects and modest tuning burden with correlated features.|
|3|Elastic-net logistic, same C, L1 share 0.25 or 0.75|Use for grouped molecular redundancy. Inspect sign and selection stability.|
|4|Penalized additive model, then linear or RBF SVM only if justified|Check smooth depth effects first. Margin models need grouped calibration and a compelling nonlinear rationale.|
|5|Random forest with large leaves|Interaction check if independent groups support it. Audit donor concentration and calibration.|
|6|Shallow XGBoost with inner early stopping|Benchmark residual interactions. Consider LightGBM for measured CPU bottlenecks or CatBoost for justified categorical biology only.|

Run a prespecified small search with equal ceilings across learned methods. Skip redundant models. Select within inner CV using the simplest model within one patient-based standard error of best AP, subject to adequate calibration. Treat the entire selection procedure as the outer benchmark.

## Evidence and interpretation

Require clean provenance, independent groups, acceptable blinded agreement and testability, and paired patient-bootstrap improvement over prevalence and technical controls (lower 95% bound above zero for AP gain, improved Brier vs prevalence). Predeclare minimum useful effect and calibration tolerances with the coordinator before fitting. If intervals are wide report inconclusive. If the effect vanishes with batch, edge, annotation or spillover controls, withhold biological attribution. Require independent replication before transport claims.

Report standardized odds ratios, patient-resampled signs and intervals, held-out grouped permutation loss within patients and spatial blocks, and refitted group ablations. Preserve correlated pathways together and compare individual rankings with group rankings. Optional tree SHAP uses training backgrounds only. Report patient heterogeneity and sensitivity to mask shifts, radius, ambiguous labels and technical removal. These are predictive associations. Do not feed exploratory findings back into the same evaluation.
