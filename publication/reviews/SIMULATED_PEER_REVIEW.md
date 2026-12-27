# Simulated Peer Review (Independent)

**Agent:** Research Agent 04
**Date:** 2026-12-26
**Note:** These are explicitly simulated reviewer perspectives, not reviews received from real individuals.

---

## Reviewer 1 — Cancer biologist

- **Strongest contribution:** The spillover quantification (23% [17%,26%] excess CAF-marker RNA in touching macrophages) is a concrete, well-controlled negative finding with pre-declared checks. It directly challenges a common assumption in spatial CCC literature.
- **Most serious methodological weakness:** The study never measures protein, binding, or function. "Immune exclusion" and "infiltration" are inferred from RNA and cell-type layout only. The phenotype distinction is not validated against histology or clinical outcome.
- **Missing experiment:** Protein confirmation (immunofluorescence for CD68/CD163) or a transwell vs contact co-culture of macrophages with PDAC CAFs (WETLAB_BRIEF_v1.md).
- **Unsupported conclusion:** Any sentence equating Q>1 with signaling. Also, the hypoxia survival lead (HR 1.32, q=0.078) must not be called prognostic.
- **Required revision:** State explicitly that all findings are transcriptomic and that protein/functional confirmation is future work. Remove or correct the pooled hypoxia figure.
- **Evidence that could change assessment:** A protein-validated macrophage channel showing that the 23% spillover estimate is too high, or a wet-lab co-culture showing genuine CAF→macrophage signaling.

## Reviewer 2 — Biostatistician

- **Strongest contribution:** The four-null ladder (global, within-type expression, block label, within-type-tile expression) with M_exact strictly invariant under within-type expression is a clean, verifiable separation of confounds. The add-one p-value convention and BH correction are correctly applied.
- **Most serious methodological weakness:** No pre-registered primary null; the conclusion depends on a post-hoc choice among nulls (0, 1, 2 BH-significant sections). Fisher combination assumes independent sections but three tumors contribute two sections each.
- **Missing experiment:** One-section-per-tumor sensitivity analysis (R3) and planted gradients at multiple scales (R2).
- **Unsupported conclusion:** "There is no proximity-specific signal" (with 23-26 T cells, power is zero). Also, reporting raw benchmark counts as if significant.
- **Required revision:** Report all five nulls as primary; state no primary null was pre-registered; run sensitivity analyses; report z and permutation counts together.
- **Evidence that could change assessment:** A pre-registered primary null with a pre-specified scale, or a larger cohort (200+ events) showing hypoxia HR ~1.3 with q<0.05.

## Reviewer 3 — Machine learning researcher

- **Strongest contribution:** The decoy audit (six classes, 30 reps) showing unadjusted tests accept 100% of count-only decoys, and conditioning reduces this to 3.3% while retaining 96.7% of ligand plants. This is a strong construct-validity demonstration with a clear base-rate law.
- **Most serious methodological weakness:** Foundation model claims are unsupported (scGPT underperforms PCA; CellGemma incompatible with 280-gene panel; Arc untested). GraphSAGE does not outperform XGBoost (+0.0025 R2, not significant). The unfair scGPT GraphSAGE framing (undirected cosine vs directed edge score) is a red flag.
- **Missing experiment:** Patient-grouped CV ablation for foundation models; harmonized tool comparison (Squidpy, LIANA+, SpatialDM, COMMOT) on identical inputs.
- **Unsupported conclusion:** Any claim that foundation models or deep learning improve CCC inference. Also, reporting cross-type share as a single number when it is model-dependent.
- **Required revision:** Remove foundation model claims from the manuscript scope; report cross-type share as a model-dependent range; frame GraphSAGE as "no meaningful difference."
- **Evidence that could change assessment:** A foundation model passing patient-grouped CV ablation against PCA/XGBoost, or a harmonized comparison showing the project's method outperforms existing tools.

## Reviewer 4 — Spatial transcriptomics specialist

- **Strongest contribution:** The self-loop repair (M_exact) with closed-form O(N) evaluation and quantified bias up to 2.04% for rare types. This is a concrete, verifiable correction that prior implementations likely share. The distance-ring analysis (touching vs near vs distal) is physically interpretable.
- **Most serious methodological weakness:** Segmentation spillover is a competing explanation that the project quantifies but cannot fully exclude (estimated, not measured; no protein channel; out-of-plane overlap). Also, zonation control at one scale.
- **Missing experiment:** Re-segmentation with a membrane stain and nucleus-shrunk mask; a spillover-aware receiver-contrast model integrated into the package.
- **Unsupported conclusion:** Any claim that the method "controls for spillover" rather than "estimates and reports spillover." Also, claims about GSE310352 patient independence without verified metadata.
- **Required revision:** State spillover is estimated, not measured; report the ~10% contamination floor even in isolated macrophages; flag GSE310352 as exploratory.
- **Evidence that could change assessment:** A re-segmentation experiment showing Q falls with tighter masks, or a spillover-free model showing a residual cross-type signal.