# Experimental Risk Register (Independent Audit)

**Agent:** Research Agent 04
**Date:** 2026-12-26
**Format:** Every issue classified CRITICAL/HIGH/MEDIUM/LOW with unique ID, evidence location, consequence, correction, responsible agent, verification status, and resolution.

## Issued definitions

- **CRITICAL:** Invalidates the main scientific conclusion.
- **HIGH:** Materially threatens reproducibility or generalization.
- **MEDIUM:** Requires correction or additional evidence.
- **LOW:** Minor engineering, documentation, or presentation issue.

---

## CRITICAL RISKS

| ID | Evidence & Artifact Location | Detailed Explanation | Scientific Consequence | Recommended Correction | Responsible Agent | Verification |
|---|---|---|---|---|---|---|
| **CR-1** | research/research_audit.md (audit overview); FINDINGS.md | FINDINGS.md states invalid pooled hypoxia survival HR 1.383 based on 107 patients where GSE28735 ⊂ GSE62452, so 41 patients are counted twice. Commit d62f3a9 flags this. | Main conclusion about hypoxia survival is unfounded; counts as data fabrication if cited. | Correct FINDINGS.md; remove or rewrite invalid figures and pooled estimate. Do NOT cite the pooled HR 1.383. | Antigravity (coordinator) to authorize edit; author to rewrite. | Pending author approval. |
| **CR-2** | publication/audit/claims_evidence_matrix.csv C17; FINDINGS.md | WITHDRAWN: C17 flags that the pooled hypoxia survival result counts same tumours twice (GSE28735 subset of GSE62452). | If cited, results are irreproducible; breach of publication ethics. | Already withdrawn from manuscript use. Ensure no other text cites C17 or equivalent figures without correction. | Antigravity; author | Resolved: C17 excluded from draft. |
| **CR-3** | publication/reviews/methodological_critique.md M1; research_inventory.md | No pre-registered primary null. Five nulls (global, within_type_expr, block, within_type_tile, legacy) used; conclusion depends on post-hoc choice. | The conclusion for a given tumor is a researcher degree of freedom; no single result generalizes beyond the choice made after seeing data. | Report all five nulls as primary result in Discussion; state none was pre-registered. | Claude Code (biostatistics) | Pending: run one-section-per-tumor sensitivity. |
| **CR-4** | publication/reviews/methodological_critique.md M2; claims matrix C10 | Fisher combination of section-level p-values assumes independence; 3 of 13 tumors contribute two sections. | Combined evidence appears stronger than justified; p-values are dependent. | State assumption; run sensitivity with one section per tumour. | Claude Code | Pending. |

## HIGH RISKS

| ID | Evidence & Artifact Location | Detailed Explanation | Scientific Consequence | Recommended Correction | Responsible Agent | Verification |
|---|---|---|---|---|---|---|
| **HR-1** | publication/reviews/statistical_critique.md S1; C11 | With 23-26 T cells, power for a planted two-fold effect is zero. Non-significance cannot be read as absence. | Unsupported claim of "no proximity-specific signal"; false negative interpretation. | State: "an effect of this size would not have been detectable." Never assert absence. | Claude Code (statistical) | Pending language fix. |
| **HR-2** | publication/reviews/statistical_critique.md S2; C03 | Raw benchmark_summary.csv counts uncorrected scores alongside BH-corrected. C03 recomputes after BH but raw numbers must not be quoted. | Misleading reporting; raw counts imply significance that BH correction removes. | Quote only BH-corrected numbers; if raw quoted, accompany with BH-corrected equivalent. | Claude Code | Pending code/model check. |
| **HR-3** | publication/reviews/methodological_critique.md M1; C10 | No pre-registered primary null; choice of null depends on data. | Conclusion varies with arbitrary analyst choice. | Report all nulls; discuss choice explicitly. | Claude Code | Pending. |
| **HR-4** | publication/reviews/biological_critique.md B7; C12 | Segmentation spillover: macrophages touching CAFs carry 23% [17%,26%] excess CAF-marker RNA. Confounds proximity Q. | Apparent proximity signal may be transcript bleed, not communication. | Always present spillover check beside proximity result; use distance rings; contamination covariate. | Antigravity (biology) | Pending wording discipline. |
| **HR-5** | publication/audit/claims_evidence_matrix.csv C08; model_dev report | CAF→T CXCL12-CXCR4 Q BH-sig in 0/13 tumours, but Q significant at edge and non-spatial product level. | Conflicting evidence; headline may overstate. | State: edge and non-spatial product significant, but proximity-specific Q not. Avoid claiming CAF→T proximity signal. | Antigravity | Pending text update. |
| **HR-6** | publication/reviews/ml_audit.md sec 10; C13 | scGPT GraphSAGE link-prediction framing: undirected cosine similarity vs directed LR edge_score. Unfair comparison. | Model comparison may appear misleading; reviewer will penalize. | Report with same splits, same features; add note about framing difference. | Codex (ML) | Pending re-report. |
| **HR-7** | publication/reviews/ml_audit.md sec 9; C07-E08 | Foundation model claims: scGPT underperforms PCA; CellGemma incompatible with 280-gene panel; CellGemma smoke runs show 100% valid HGNC tokens but zero-shot IFNG/TGFB1 fails to induce CD274/CXCL9. | Overclaimed model value; risk if manuscript claims model advantage. | State: foundation models tested and underperformed relative to baselines on available data; no model claims in manuscript. | Codex | Pending. |
| **HR-8** | publication/reviews/ml_audit.md sec 8; model_dev report | Neighbourhood features improve prediction but are model-dependent (ridge vs XGBoost cross-type share). | Overgeneralizing model-dependent result as universal. | Report cross-type share as model-dependent range; do not claim single number. | Codex | Pending. |

## MEDIUM RISKS

| ID | Evidence & Artifact Location | Detailed Explanation | Scientific Consequence | Recommended Correction | Responsible Agent | Verification |
|---|---|---|---|---|---|---|
| **MR-1** | publication/reviews/statistical_critique.md S7; C07 | Q = E/M_exact unstable when M_exact small; block bootstrap addresses headline; mention instability for sparse axes. | Q may be inflated for rare cell types; reviewer may flag. | Report M_exact magnitude alongside Q; flag instability in Discussion. | Claude Code | Pending. |
| **MR-2** | publication/reviews/methodological_critique.md M4; R2 | Zonation control tested at one spatial scale (200um block null matched to planted gradient). | Apparent success may be scale-matched artifact; not general. | State limitation; plant gradients at 50, 100, 400um (R2). | Claude Code | Pending. |
| **MR-3** | publication/reviews/biological_critique.md B6; C06 | Breast panel measures 960 genes; absence of downstream response may reflect panel, not tissue. | Unclear generalizability to other panels. | Distinguish "untestable" from "not supported" everywhere; note panel limits. | Antigravity | Pending wording. |
| **MR-4** | publication/reviews/statistical_critique.md S5; C09 | Wilcoxon test in C09 one-sided, not pre-registered. p=0.016 across 13 tumours suggestive, not confirmatory. | Overconfident claim from underpowered test. | Keep qualification in every reuse; do not present as confirmatory. | Claude Code | Pending. |
| **MR-5** | publication/reviews/statistical_critique.md S6; C11 | Multiplicity across whole study; corrections applied within analyses, not across many axes, annotations, nulls, graphs. | Study exploratory; no FWER controlled. | State explicitly; avoid claiming single FWER. | Claude Code | Pending. |
| **MR-6** | publication/reviews/methodological_critique.md M5; C13 | Annotation dependence: headline varies across five annotations; protein rule failed (precision 0.077). | No "validated" consensus label exists. | Keep all five in supplementary table; avoid "validated" word. | Antigravity | Pending. |
| **MR-7** | publication/reviews/ml_audit.md sec 4; C11 | Hyperparameter overfitting: XGBoost tuned in v1; Phase 2 used full grid. Inconsistent tuning. | Unfair comparison; reviewer may penalize. | State tuning differences; re-run with consistent grid. | Codex | Pending. |
| **MR-8** | publication/reviews/statistical_critique.md S3; C04 | Add-one p-values have floor 1/501 = 0.002; z-score 67 cannot be converted to small p. Report z and permutation count together. | Misleading p-value reporting. | Never extrapolate p from z; always report both. | Claude Code | Pending. |
| **MR-9** | publication/reviews/biological_critique.md B6; C06 | Panel limits 960 genes; absence of downstream response may reflect panel. | Overgeneralizing. | Note panel limits; do not claim general tissue effects. | Antigravity | Pending. |

## LOW RISKS

| ID | Evidence & Artifact Location | Detailed Explanation | Scientific Consequence | Recommended Correction | Responsible Agent | Verification |
|---|---|---|---|---|---|---|
| **LR-1** | publication/reviews/statistical_critique.md M7; research_inventory.md | Graph choice: 6-NN conventional, not derived. Sweeps in neighbourhood_knn_sweep.csv belong in Supporting Information. | Minor documentation issue if omitted from SI. | Add k/NN sweeps to Supporting Information if text references k. | Antigravity | Pending SI addition. |
| **LR-2** | publication/reviews/methodological_critique.md M7; C06 | Legacy p-value `mean(null >= obs) = 0` entered BH as 0, causing BH flips; legacy retained only for reproduction checks. | Not a substantive issue; code fixed. | Already fixed; mention fix in methods if relevant. | Claude Code | Resolved. |
| **LR-3** | publication/reviews/biological_critique.md B6; C13 | T-cell identity rests on RNA; protein triangulation weak (median CD3 AUC 0.598). | Minor if acknowledged; already worded with "consensus". | Keep word "consensus" defined; no change needed. | Antigravity | Resolved. |
| **LR-4** | publication/reviews/plos_editorial_readiness.md | Figures carry baked-in titles and are PNG. PLOS needs TIFF/EPS 300-600dpi 789-2250px wide. | Editorial formatting issue; does not affect science. | Re-render figures per PLOS spec before submission. | Antigravity | Pending. |
| **LR-5** | publication/reviews/statistical_critique.md S8; C11 | Bootstrap intervals from 13 tumours are coarse; report as approximate. | Minor if stated. | State: "intervals are approximate." | Claude Code | Pending. |
| **LR-6** | publication/reviews/methodological_critique.md M6; C06 | Breast panel limits which axes exist: 8/16 marker genes in pipeline. | Minor documentation issue. | Note marker-gene coverage gap; no substantive change. | Antigravity | Pending. |
| **LR-7** | publication/reviews/biological_critique.md B6; C13 | 960 genes measured; absence of downstream response may reflect panel. | Minor if noted. | Note panel limits; distinguish untestable from not supported. | Antigravity | Pending. |