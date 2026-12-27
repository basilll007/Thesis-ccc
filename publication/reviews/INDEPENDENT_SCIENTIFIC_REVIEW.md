# Independent Scientific Review

**Agent:** Research Agent 04 — Independent Scientific Auditor
**Date:** 2026-12-26
**Scope:** Master's thesis "Disentangling Expression Compatibility and Spatial Opportunity in Cell-Cell Communication Inference" (repository `Thesis-ccc`, branch `main`, consolidated 2026-12-25)
**Basis:** Approved non-sensitive artifacts only (published datasets, code, synthetic fixtures, sanitized summaries, existing reviews). No restricted patient data accessed.

---

## 1. Executive summary

The thesis asks whether spatial transcriptomic information can distinguish tumor immune exclusion from infiltrated neighborhoods with evidence consistent with immune suppression, and which spatially supported ligand-receptor (LR) pathways associate with these phenotypes. The work is a measurement and calibration study, not a causal or clinical claim. The evidence base is unusually well documented: 31 experiments (E01-E31), a claims-evidence matrix (C01-C18), reproducibility checks, and multiple internal audits.

**Milestone recommendation: Proceed subject to specified corrections.** The measurement framework and negative calibration findings are sound. The principal risks are (a) over-interpretation of transcriptomic proximity as communication, (b) cohort-overlap invalidation of one survival estimate, and (c) an unlicensed, unarchived code release. No finding in the reviewed material invalidates the core measurement contribution, but several statements exceed the available evidence and must be constrained before submission.

## 2. Hypothesis assessment

### 2.1 Scientific meaningfulness
The central question is meaningful. Tumor immune exclusion vs infiltration is a recognized phenotype, and spatial transcriptomics is a plausible modality. The project's contribution is not a new signaling claim but a decomposition: separating expression compatibility, physical opportunity, and spatial coupling, plus quantifying how large an effect would have to be to be detectable. That is a legitimate, useful contribution.

### 2.2 Falsifiability
The hypothesis is falsifiable in principle, and the project has in fact falsified several sub-claims (CAF->macrophage cross-type lead explained by spillover; scGPT underperformance; CellGemma incompatibility; 0/8 focal axes reaching supported receiver-response status). This is a strength. However, the main positive framing ("immune exclusion vs infiltration") is not yet tested against an independent multi-patient cohort, so the phenotype distinction remains unvalidated.

### 2.3 Measurability of endpoints
Endpoints are measurable and well operationalized: Q = E/M_exact, z-scores, add-one p-values, BH q, MDE_z, PR+. The evidence ledger (E1-E4, lambda ceiling) gives an explicit reporting bound. The endpoints do not, however, measure protein, binding, activation, or function. They measure RNA co-occurrence in space.

## 3. Evidence-level ladder (challenge)

The thesis must not cross these levels without justification. The reviewed artifacts repeatedly risk such crossings:

| Level | What the data support | Status in this project |
|---|---|---|
| Spatial proximity | Cell-type layout, contact opportunity OR | Supported (E1, C01) |
| RNA co-expression | Co-occurrence of ligand/receptor transcripts | Supported (C03, C04) |
| Protein availability | Not measured | Not supported |
| Molecular binding | Not measured | Not supported |
| Pathway activation | Not measured | Not supported |
| Functional suppression | Not measured | Not supported |
| Clinical response | Bulk survival associations, underpowered | Not supported (0/9 BH) |

**Unjustified transitions to challenge:**
- "Q > 1" or "local enrichment" must not be called signaling. The biological critique (B1) and the evidence ledger (C07: 0/8 axes supported) already enforce this; wording must be audited in every reuse.
- Receiver-response ledger results are model-based counterfactuals (CellGemma) propagated onto fixed geometry, labeled `MODEL_BASED_COUNTERFACTUAL_HYPOTHESIS`. They must never be presented as measured perturbation outcomes.
- Hypoxia survival (HR 1.32, q=0.078) is a bulk association in an underpowered cohort; it must not be called prognostic or predictive.

## 4. Ten most serious threats to scientific validity

1. **Pseudoreplication in the breast sample (CRITICAL).** 7,163 cells from 2 FOVs of one sample are spatially autocorrelated, not independent replicates. Any population claim from breast alone is invalid. (G9, C01)
2. **Segmentation spillover confounds proximity signals (CRITICAL).** Macrophages touching CAFs carry 23% [17%,26%] excess CAF-marker RNA. Apparent co-expression at contact distances may be a boundary artifact. (G7, C12)
3. **Cohort overlap invalidates a survival estimate (CRITICAL).** GSE28735 is contained in GSE62452; the pooled hypoxia HR (1.383, 107 patients) double-counts 41 patients. FINDINGS.md still states the invalid figures. (G12, C17)
4. **No pre-registered primary null (HIGH).** The conclusion for a given tumor depends on a null chosen after seeing data (0, 1, 2 BH-significant sections under global/200um/50um nulls). (M1, C10)
5. **Fisher combination assumes independent sections (HIGH).** Three tumors contribute two sections each; dependent p-values inflate combined evidence. (M2)
6. **Power is near zero in small sections (HIGH).** Planted two-fold effect detected in 0% of simulations in two sections; MDE_z = 0.218 for the focal CXCL12 axis (underpowered for z_ref ~0.066). (C11, C04)
7. **Target leakage / circular classification risk in ML (HIGH).** Neighbourhood features can encode the target's own signal via spillover; cross-type share is model-dependent (XGBoost ~0 vs ridge +0.009). (model_dev report)
8. **Foundation model claims unsupported (HIGH).** scGPT underperforms PCA; CellGemma incompatible with the 280-gene panel; Arc State/Stack untested. (H2, E08-E10)
9. **Unlicensed, unarchived code (HIGH, editorial).** No OSI license at root, no Zenodo DOI. PLOS requires public licensed code. (plos_editorial_readiness)
10. **Uncommitted/withdrawn verdicts (MEDIUM).** framework v0.1.0 verdicts rest on a nearest-neighbour defect (drops each cell's nearest neighbour); fixed on main but verdicts remain withdrawn. (C18)

## 5. Questions the other agents must answer before model implementation

For Antigravity (coordinator):
- Q1. Is the manuscript scope limited to workstreams 1,2,3,5,6-negative as stated in research_inventory.md, or will workstreams 4/7/9/10 be included? Scope must be frozen before drafting.
- Q2. Who owns author approval of the 14 PENDING claims (C01-C14)? No agent may call validate_evidence --approve.
- Q3. Is an OSI license and Zenodo archive achievable before submission? (Blocking for PLOS.)

For Claude Code (biostatistics):
- Q4. Can a one-section-per-tumor sensitivity analysis (R3) be run without new data to settle the Fisher independence assumption?
- Q5. Will the Discussion state that no primary null was pre-registered, and report all five nulls as the primary result?
- Q6. Can z-scores and permutation counts be reported together, never extrapolated p-values (S3)?

For Codex (ML/data engineering):
- Q7. Can the cross-type share be reported as a model-dependent range (ridge, XGBoost, graph) rather than a single number?
- Q8. Is there a leakage test ensuring neighbour features do not encode the target via spillover (e.g., spillover-free gene set S)?
- Q9. Can patient/tumor identity be enforced as the CV group in all grouped CV, with no cell-level splits?

For GitHub Copilot (deep learning/spatial):
- Q10. Can GraphSAGE be compared against XGBoost on identical splits, and is the +0.0025 R2 difference within noise?
- Q11. Are graph construction and splits free of shared nodes between partitions?
- Q12. What ablation shows deep learning adds value beyond simpler models?

## 6. Reproducibility checklist

See REPRODUCIBILITY_CHECKLIST.md. Summary: environments and seeds pinned; reproduction check passed for breast 6-NN and 15um 4-axis; no end-to-end script or CI; code unlicensed/unarchived. 22+ unit tests pass in matched_ccc_baseline; framework_v4 7 tests pass; nearest-neighbour defect verified fixed on main.

## 7. Unsupported statements exceeding evidence (selected)

- FINDINGS.md states invalid pooled hypoxia survival figures (must be corrected).
- Any sentence of the form "there is no proximity-specific signal" is unsupported; the supported form is "an effect of this size would not have been detectable" (S1).
- "Validated consensus labels" must not be used; protein triangulation is weak (median CD3 AUC 0.598) (B5, M5).
- C15 (precision v4 score) is PRELIMINARY and must not enter the manuscript (manuscript_use=exclude).
- C16/C17/C18 are excluded/withdrawn and must not be cited.

## 8. Milestone recommendation

**Proceed subject to specified corrections.** The measurement framework, decomposition, calibration, and negative findings are sound and well documented. Required corrections before submission: (i) correct FINDINGS.md hypoxia figures, (ii) add OSI license + Zenodo archive, (iii) constrain wording per evidence levels, (iv) run one-section-per-tumor sensitivity, (v) freeze scope and obtain author approval of 14 PENDING claims. No critical scientific invalidation of the core measurement contribution was found.