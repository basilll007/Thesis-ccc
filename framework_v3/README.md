# CCC v3 | Measurement error and receptor modification

**Decision.** Keep v2 as the reference. Use v3 as an exploratory test of receptor dependence and sensitivity to measurement error. The primary 0.25 SD benchmark did not show a reproducible sensitivity gain under the specified false-positive constraints. The more conservative analysis traded weaker signal detection for fewer false positives. Its main gain for strong ligand effects came from changing the statistical test.

## Study and evidence

The active PDAC-SMI file supplied 717,493 cells in 16 sections grouped into 13 tumours. Original source [Mendeley Data, PDAC-SMI](https://doi.org/10.17632/kx6b69n3cb.1). The v2 0.18 µm per pixel conversion, author annotations, section boundaries, ten-count QC, repeated-donor grouping, and exact matched receiver sets were retained. Donor labels are strings. Inference uses tumours. The study reuses an explored cohort, with fresh simulations on that same tissue.

| Observed axis | Receivers | Tumours | Tumours passing coverage | Median ligand score | Median interaction score | Positive interaction scores |
|---|---:|---:|---:|---:|---:|---:|
| CAF CXCL12 / CXCR4 → macrophage C1Q | 22,864 | 13 | 13 | 0.00354 | −0.00173 | 6/13 |
| T-cell IFNG / IFNGR1 and IFNGR2 → macrophage CXCL9 and CXCL10 | 18,479 | 11 | 4 | 0.01082 | 0.00006 | 6/11 |
| CAF CXCL12 / CXCR4 → T-cell cytotoxicity | 607 | 3 | 3 | −0.01340 | 0.09186 | 3/3 |

All six empirical Bayes (EB) comparisons gave Holm-adjusted P = 1 with each test. Three positive T-cell scores have a minimum exact two-sided P of 0.25. Probe coverage requires the ligand, every receptor subunit and at least two program genes to reach twice average negative-probe detection in the appropriate cell type in all evaluable sections per tumour. C1Q and cytotoxicity are state proxies. An RNA interaction cannot identify receptor protein activity or causal transmission. A weak result can reflect insufficient measurement or a poor choice of downstream program.

## Paired stress tests

The primary comparison retains the two-sided tumour sign test at 0.05 in both arms. It contrasts v2 ligand exposure with EB exposure, and a new unsmoothed receptor interaction with its EB counterpart. V2 itself had no interaction test. Initial work used 30 binomial allocations × 100 noise draws per setting. At 0.25 SD, the CAF–macrophage primary ligand sensitivity changed from 50.33% to 49.67% and separate-half receptor sensitivity from 9.70% to 9.30%. With EB the distal-by-receptor decoy reached 6.10% false positives. The secondary scaled test at 0.02 reached 6.83% for that decoy.

After inspecting those results, we fixed a 0.01 scaled test for a follow-up with 50 fresh splits × 100 draws. Figures 1–2 compare this combined change with each unshrunk reference under the sign test. The paired differences below use those 5,000 draws per scenario on the CAF–macrophage geometry. The estimates describe simulations, with unknown sensitivity in native tissue.

| Simulated driver | Reference | EB + scaled test | Change in percentage points, 95% split bootstrap |
|---|---:|---:|---:|
| Ligand, 0.25 SD (primary size) | 50.38% | 48.76% | −1.62 [−3.52, 0.22] |
| Ligand, 0.50 SD | 87.32% | 94.16% | +6.84 [5.28, 8.46] |
| Ligand × shared receptor, 0.25 SD | 68.82% | 73.94% | +5.12 [2.72, 7.50] |
| Ligand × separate receptor half, 0.25 SD | 10.56% | 6.30% | −4.26 [−5.52, −2.94] |

The worst false-positive rates across decoys fell from 2.96% to 1.72% for ligand association and from 6.84% to 4.00% for receptor dependence. These are maxima over scenarios, not pooled error rates. Changing the test alone recovered 94.06% of strong ligand responses. At the same scaled threshold, EB added 0.10 percentage points [−0.90, 1.14]. The shared-receptor gain shrank to 1.88 points [−0.20, 4.06]. The apparent gains cannot be confidently attributed to measurement correction. Under identical sign tests the fresh primary ligand result was 50.38% vs 49.22%, and separate-half receptor sensitivity was 10.56% vs 9.52%. No primary endpoint passed.

For the IFNG example, the combined comparison reduced ligand sensitivity from 17.36% to 9.56% and separate-half interaction sensitivity from 1.62% to 0.46%. Split-specific eligible tumours varied from 8–11 and 5–10 respectively. With only three tumours the T-cell endpoint is incapable of rejection in these tests. Zero simulated false positives in that setting provide no evidence for specificity.

## Estimation

1. Process one section at a time. Retain receivers with a sender at 12.1–40 µm and none closer than or equal to 12.1 µm. Compare receivers with identical sender count, receiver subtype, and 120 µm square. Groups must contain at least two receivers. V2 eligibility also requires 40 matched receivers, 25 residual degrees of freedom, 20 with exposure variation, and nonconstant fitted vectors. Selection is fixed from full-data QC. The inference population excludes very close contacts.
2. For a ligand or receptor, let C be the count available to the model and D the cell's library size excluding the ligand or receptor gene set, multiplied by the available fraction. Assume C follows Poisson(D λ). Compute the section mean μ = ΣC/ΣD and rate variance v = max(0, Σ[(C − Dμ)² − C]/ΣD²). Set prior depth b = μ/max(v, 10⁻¹⁵) and use (C + bμ)/(D + b). This gamma-prior estimator shrinks low-depth cells more. Zero mean returns zero. Sparse data can drive v to zero. Such nearly constant exposures are weakly identified. The method approximates measurement error and does not reverse segmentation errors.
3. Sum sender rates weighted by exp(−distance/20 µm). Include competing exposures at 40–60, 60–80 and 80–120 µm, depth, negative probes, sender marker spillover, other sources of the ligand, an alternative sender gene, density and neighbour counts. See design.py and model.py for the exact columns. The EB design includes both measured and shrunken distal exposures. The unsmoothed simulation reference uses the v2 blind-half design. The observed v2 reference uses the original full-count design.
4. For a receptor rate q, use the bounded proxy q/(q + 1/300). The scale is a modelling choice, not a binding constant. Use the geometric mean of both subunit proxies for IFNGR. A product of centered and standardized exposure and receptor proxy estimates modification. Residualize it against measured main effects, receptor curvature, the nuisance design and receptor interactions with sender count, weighted mass, depth, spillover and distal exposures. EB adds the shrunken main effects and corresponding interaction controls. The main and interaction scores answer separate questions. Covariate adjustment could remove relevant biology.
5. Subtract matched-group means and project out nuisance columns by singular-value decomposition. A new contrast requires ≥10 residual degrees of freedom and nondegenerate variation. The score is the mean product of the standardized residual contrast and standardized original receiver program. The latter averages log(1 + 10,000 × count / total) across the v2 target genes. Scores are dimensionless associations. Average section scores within each tumour. Use a two-sided sign test or enumerate sign flips of the tumour means after dividing section scores by their expected standard errors under the working spatial noise model. Sign flips assume independent symmetric null scores. The scaling is model-dependent. Real-data P values are Holm-adjusted over the six EB tests separately for each inference method.
6. To simulate missing molecules, allocate ligand and receptor counts separately to complementary halves A and B. Fit from A. For ligand effects plant from B. Receptor-modified drivers multiply the withheld ligand dose by the raw A receptor proxy (optimistic) or B proxy (harder). Standardize each driver and add 0.10, 0.25 or 0.50 SD to a continuous synthetic response per driver SD. Complementary halves share the tissue, QC, library offsets and observed finite count pool. They are not independent assays. Negative controls include ligand-only effects for the interaction test. Decoys have 0.25 SD amplitude except pure noise and the three ligand-only sizes. Full-data exposure is used to construct some decoys.
7. Gaussian response noise combines 75% cell-specific variance and 25% shared within shifted 65 µm tiles. For efficiency, project its joint covariance onto all score vectors, preserving paired noise. Use the same eligible sections within each pair. Degenerate comparisons abstain. The false-positive and sensitivity rates use per-endpoint nominal cutoffs before multiple testing. The simulation does not measure end-to-end discovery FDR.
8. Resample whole molecule splits 5,000 times, retaining paired methods and scenarios. The practical criterion requires a positive lower 95% sensitivity-change bound, an upper bootstrap bound on the maximum false-positive increase below one percentage point, and all candidate false-positive rates below 5%. This is a development screen. Split intervals condition on tissue and omit patient sampling uncertainty. A small bound is not proof of equal error rates.

## Reproduction

Use the existing thesis-spatial-ccc environment. Run from framework_v3 with a dedicated cache and empty trial directories. The commands regenerate all tables and figures. Versions used were Python 3.11, NumPy 1.26, SciPy 1.14, pandas 2.2, h5py 3.12 and Matplotlib 3.9 with Pillow. The original H5AD is required for the first command. No network or GPU is required.

```powershell
python -B simulate.py --raw ..\data\pdac\mendeley_pdac_smi\raw_meta_data_final.h5ad --cache cache --work trials
python -B evaluate.py trials results
python -B repeat.py cache new_trials
python -B evaluate.py new_trials fresh --fresh
$env:PDAC_SECTION = 'cache\U5-a.npz'
python -B test_model.py
python -B figures.py
```

The original plan is in analysis_plan.md and the exploratory follow-up in followup_plan.md. Both rounds include sections, estimates, tumours, observed tests, benchmarks, per-split rates and the decision table. The observed results repeat because the tissue did not change. In fresh/benchmark.csv the column named v3 is the comparison arm. In test_only it represents the unshrunk model with scaled testing. The combined rows are used in Figures 1 and 2. Figures and their legends are in the sibling figs directory. Test inputs and patient-level tables should preserve leading zeros in group IDs.

**Next experiment.** Prioritize independent receptor measurement or a matched protein panel and count-level perturbation simulations. Keep an unseen cohort for validation. The observed sensitivity gap between shared and withheld receptor measurements makes selecting a more permissive P threshold a poor substitute for improving receptor information.
