# Novelty Assessment (Independent)

**Agent:** Research Agent 04
**Date:** 2026-12-26

## 1. Honest framing

The project is a measurement and calibration study, not a new method. The PLOS editorial assessment states: "No new method is offered; no new capability beyond what PLOS Methods requires." Article type: Research Article. The contribution is showing how large an effect would have to be to be visible, and what spatial transcriptomic proximity scores can and cannot support.

## 2. Closest published methods

The project's method family: matched dyadic CCC scoring with spatial nulls. Closest existing tools: Squidpy, LIANA+, SpatialDM, COMMOT, CellChat, CellPhoneDB. The project explicitly does not claim superiority over these tools; the harmonized comparison is incomplete (R1).

## 3. What already exists

- Spatial CCC inference methods (Squidpy, LIANA+, SpatialDM, COMMOT, CellChat) already compute ligand-receptor co-expression in spatial data.
- Spatial autocorrelation methods (Moran's I) and null-model permutation frameworks are established.
- Spillover / segmentation contamination in spatial transcriptomics is a known issue.
- Foundation-model embeddings (scGPT, CellGemma) are published and benchmarked elsewhere.

## 4. Potentially duplicated contributions

- The "decomposition" (C/M/E/Q scores) overlaps conceptually with existing spatial CCC tools that separate expression compatibility from spatial enrichment. The project's contribution is the explicit matched baseline and self-loop repair, not the concept.
- The decoy audit and evidence ledger methods are adapted from the project's own AAAI 2027 submissions (Phantom Claims, Passing the Null Is Not Enough, AAAI Bridge 2027). These are related manuscripts that must be declared at submission.

## 5. Distinct contributions (what the project would need to demonstrate)

1. **Self-loop repair (M_exact):** Closed-form O(N) exact matched baseline excluding i==j, with quantified bias up to 2.04% for rare cell types. This is a concrete, verifiable correction to prior implementations.
2. **Four separated nulls:** Global, within-type expression, block label, within-type-tile expression, with M_exact strictly invariant under within-type expression. This cleanly separates expression compatibility, spatial layout, and regional zonation.
3. **Evidence ladder with binding ceiling:** E1-E4 status and lambda(c) reporting bound, with abstention (untestable) rather than false rejection. This is a reporting discipline, not a new statistic.
4. **Base-rate law for claim lists:** PR+ as a function of prevalence, true-pass, and false-pass rates. Useful for calibrating reviewer expectations.
5. **Decoy audit on real tissue:** Six-class planted controls with 30 replicates each, showing unadjusted tests accept 100% of count-only decoys. Strong construct-validity demonstration.
6. **Spillover quantification:** 23% [17%,26%] excess CAF-marker RNA in touching macrophages, with three pre-declared checks (distance bins, contamination covariate, negative controls). This is a strong, specific negative finding.

## 6. Negative findings (valuable)

- CAF->macrophage cross-type lead is EXPLAINED_BY_SPILLOVER. (C12, model_dev)
- scGPT underperforms PCA on breast Xenium; CellGemma incompatible with 280-gene panel. (E08-E10)
- 0/8 focal breast axes reach supported receiver-response status. (C07)
- 0/9 survival signatures pass adjusted BH q<0.05. (model_dev report)
- 44/44 three-cell-type relays unsupported. (C14)
- 0/13 tumors show BH-significant proximity-specific Q for CAF->T. (C08)

These negative findings are the paper's positive contribution: they quantify how large an effect would have to be to be visible.

## 7. Novelty verdict

**The contribution is incremental and honest, not revolutionary.** The project does not invent a new method or dataset. Its value is: (a) a rigorous decomposition with a verifiable self-loop repair, (b) an explicit evidence ladder with abstention, (c) quantified negative findings with power analysis, and (d) a reproducibility discipline (claims-evidence matrix, validation pipeline). These are sufficient for a Research Article in PLOS Computational Biology if the scope is frozen and the limitations stated plainly. They are not sufficient for a "new method" claim.

## 8. Required distinction to demonstrate (if novelty is challenged)

If a reviewer argues the contribution already exists, the precise distinction to demonstrate is:
- Prior tools conflate expression compatibility and spatial opportunity; this project separates them with a matched baseline that is algebraically identical on the complete graph.
- Prior tools do not report a binding evidence ceiling or abstention for underpowered axes.
- Prior tools do not quantify segmentation spillover as a competing explanation with pre-declared checks.

These distinctions are supported by the artifacts. The manuscript must make them explicitly and must not claim more.