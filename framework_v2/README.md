# Local ligand exposure and receiver state in PDAC

**Research prototype · version 2 · development cohort**

The method asks whether two receivers of the same class in the same tissue region, with the same number of nearby sender cells, differ in their RNA state as local ligand exposure varies. It estimates the component of local exposure that remains after accounting for other sources, including senders farther away. It then measures how reliably this contrast distinguishes a planted local effect from rival explanations on the observed tissue. This is a narrow question about distance and source attribution. A broad or contact-dependent response can be removed by design.

![Observed effects and calibration](CXCL12.png)

## What the run found

The raw [PDAC-SMI CosMx dataset](https://doi.org/10.17632/kx6b69n3cb.1) supplied 717,493 cells from 16 sections. Donor suffixes were collapsed according to the thesis grouping, yielding 13 tumours. Each section was processed separately. No external cohort was used in development or validation of this prototype.

| Sender gene and receiver readout | Matched receivers in analysed sections | Tumours | Median unadjusted r | Median partial r | Holm P |
|---|---:|---:|---:|---:|---:|
| CAF CXCL12 to macrophage C1Q program | 22,864 | 13 | 0.0531 | 0.0115 | 0.801 |
| CAF CXCL12 to T-cell cytotoxicity | 607 | 3 | −0.0119 | −0.0132 | 1.000 |
| T-cell IFNG to macrophage CXCL9 and CXCL10 | 18,479 | 11 | −0.0147 | 0.0122 | 1.000 |

**All three results are inconclusive.** Nine of 13 tumours had a positive adjusted macrophage C1Q correlation. The two-sided sign test gave P = 0.267 before multiplicity adjustment. Moving the tile origin gave median r = 0.0411, reducing the radius to 30 µm gave 0.0026, and excluding senders within 24.2 µm left 4,013 receivers across ten tumours with r = 0.0048 and near-zero split agreement. The T-cell comparison cannot reach two-sided P < 0.05 with three tumours. Only four of the eleven evaluable IFNG tumours met the probe coverage screen in all analysed sections.

The two CXCL12 comparisons revisit earlier thesis leads. C1Q and cytotoxicity are phenotype proxies. Evidence of receptor dependence would require additional tests. The interferon example was chosen during panel inspection. CXCL9 and CXCL10 can respond to multiple interferons, including [type I interferon](https://pmc.ncbi.nlm.nih.gov/articles/PMC10963587/). See also [human macrophage experiments with IFN-γ and TNF](https://pmc.ncbi.nlm.nih.gov/articles/PMC8057009/). The three programs were exploratory choices. The analysis does not identify a causal signalling mechanism.

## Candidate contribution

[Spacia](https://www.nature.com/articles/s41592-024-02408-1) already models many senders per receiver. [SPIDER](https://www.nature.com/articles/s41467-025-62988-0) incorporates downstream transcriptional support. [COMMOT](https://www.nature.com/articles/s41592-022-01728-4) models spatial transport. The thesis manuscripts already explore verification, sender counts and decoys. The proposed extension combines **exact local sender-count matching, explicit competition between distances and a separate detection limit for partially observed exposure**. Its output includes the circumstances in which an interaction cannot be resolved. Priority and superiority to published methods remain open. The comparison here is with internal baselines.

## Algorithm

1. Read each contiguous section from the original sparse matrix. Keep cells with at least ten Base probe counts. Retain negative probes separately as a technical background proxy. Convert global coordinates to µm using the thesis factor 0.18. Use the author's CAF and Macrophage labels and CD4+ T, CD8+ T and Treg labels. All T subclasses remain distinct for receiver matching. The three receiver gene sets, receptors, sender markers and alternative genes are in pdac.py.
2. Use receiver-to-sender distances up to 40 µm. Require at least one sender and exclude receivers with any sender at or below 12.1 µm. This conservative choice derives from the earlier CAF analysis and is a sensitivity assumption for T cells. Centroid distance cannot guarantee accurate segmentation. See [Impact and correction of segmentation errors](https://www.nature.com/articles/s41588-025-02497-4).
3. Match by section, 120 µm square, exact receiver class and exact sender count. Keep groups of at least two. The comparison is a within-group contrast. This restricts the population and removes every deterministic function of the matched count. It does not estimate the total effect of sender abundance.
4. Let c be the observed ligand count and D the Base library depth. For each receiver compute X = sum over senders of exp(−distance/20) × 100c/max(D−c,1). Compute Y as the mean log(1 + 10,000 × count/D) across the readout genes. The gene sets exclude the ligand and receptor. CXCR4 and IFNGR1/2 are coverage checks only. A receptor-positive cell is not required.
5. Subtract group means from X, Y and each control. Residualize by singular-value decomposition on distance-weighted sender mass, nearest distance, receiver depth and sender-marker score with quadratic terms, weighted sender depth, the same ligand from other cell types, an alternative sender gene, local receiver, total and malignant counts, negative-probe detection, and ligand exposures from 40–60, 60–80 and 80–120 µm. Residual correlation is the reported partial r. Adjustment for transcripts may remove genuine biology. Exposure from nearby cells of the same type, unmeasured cell states and imperfect annotations can still confound the result.
6. Require at least 40 matched receivers, 25 residual degrees of freedom, 20 receivers with within-group exposure variation and nonconstant residuals. Score each section by the mean product of standardized residual X and standardized original Y. This is a standardized covariance. Its sign matches the section partial r. Average scores within each tumour and test the signs across independent tumours using a two-sided exact binomial test. Summarize correlations separately by averaging sections, then taking the median across tumours. The exploratory sign-flip test uses effect magnitudes and assumes independent, sign-symmetric tumour scores under the null. Apply Holm separately to the three hypotheses per setting and test. Sensitivities are descriptive.
7. Split observed ligand counts by binomial thinning with probability 0.5. Report residual exposure agreement for the first split using a common full design. For the stress test use ten splits, plant from half B and score half A. The A model recomputes distal exposures with A and excludes the ligand from sender depth controls. Cell selection, geometry, labels and full-count QC remain fixed. Complementary splits describe measurement stress on this tissue. They do not supply independent biological replicates.

## Stress tests and interpretation

Each scenario uses 1,000 response simulations on the same geometry, 100 per split. Gaussian noise has variance 0.75 at cell level and 0.25 shared within shifted 65 µm tiles. The code samples the exact projected Gaussian statistics to avoid storing a large responses matrix. Each decoy adds 0.25 SD of a standardized competing variable or a regional random shock. Signal simulations add 0.05–1.0 response noise SD per exposure SD. These are synthetic continuous response scores. They do not reproduce transcript generation or segmentation errors at the molecule level.

| Macrophage C1Q challenge | Unadjusted | Matched and adjusted without distant rings | Full adjustment |
|---|---:|---:|---:|
| Sender count only | 99.9% | 1.7% | 1.6% |
| Distant ligand only, 40–80 µm | 97.6% | 60.0% | 1.6% |
| Shifted distance kernel, 48–96 µm | 97.3% | 39.2% | 2.0% |
| Nonlinear distant exposure | 98.3% | 55.2% | 1.6% |
| Local ligand, 0.15 SD, fully observed | 100% | 98.8% | 97.8% |

Entries give nominal two-sided sign-test rejections at 0.05. For an exclusively distant driver a rejection is a false attribution to local ligand. The simple control is evaluated in the same matched cells. Several decoys are exactly removed by the projection, so success on those is expected. The offset and nonlinear challenges probe mismatch. The outer-ring correction was developed after observing the original failure. These are development results. Final runs use the same seed schedule with and without rings. No comparison provides independent validation.

**Measurement limits.** For the CAF–macrophage analysis the primary test detected 100% of fully observed 0.25 SD signals but only 51.2% of opposite-half signals at that size. Individual split batches ranged from 32% to 63%. At 0.50 SD the latter reached 86.1%. The first tested effect with a nominal lower 95% bound above 80% was 0.15 SD with full observation and 0.50 SD across halves. The exploratory magnitude test reached that criterion at 0.35 SD across halves. The grid is coarse. Conditional binomial intervals summarize Monte Carlo variation and ignore dependence from reusing tissue and molecule splits. Rates describe a single nominal test before Holm correction and before the final reporting rules. They do not estimate clinical accuracy or population power.

**Reporting rules.** These developmental choices require at least eight evaluable tumours, eight with coverage, median first-split correlation ≥0.10, complete decoy results with upper 95% rejection bounds ≤0.10 in full and split models and a lower detection bound ≥0.80 for a 0.25 SD opposite-half effect. Coverage requires type-wide detection at least twice the average negative-probe detection for the ligand, each receptor and at least two response genes. Coverage does not imply pathway activation. Failures yield an inconclusive result. The guardrails are provisional, chosen during development. A passing result would still be an exploratory association.

## Reproduce the analysis

Run from the framework_v2 folder in the thesis-spatial-ccc environment. The first command accepts a path to the original raw file, including from a different installation. Use a fresh dedicated cache. The optional second run reuses the extracted data. The included results are already computed.

```powershell
python -B run.py --raw ..\data\pdac\mendeley_pdac_smi\raw_meta_data_final.h5ad --cache .\cache --reps 1000 --out .\results
python -B run.py --cache .\cache --baseline --reps 1000 --out .\without_rings
$env:PDAC_SECTION = '.\cache\U5-a.npz'
python -B test_contrast.py
python -B figure.py
```

Python 3.11.10, NumPy 1.26.4, SciPy 1.14.1, pandas 2.2.3 and h5py 3.12.1 were used. Matplotlib is needed only for the figure. The raw file and cache are excluded from the distribution. Existing v1 code is separate. This loader targets the particular 16-section H5AD layout. Do not use its scale, mapping or tumour grouping unmodified for another study.

- results/summary.csv contains real-data results and reasons for abstention.
- results/sections.csv and results/tumours.csv contain sample counts, expression coverage and effects. Empty results indicate an ineligible section. Read group IDs as text to preserve leading zeros.
- results/calibration.csv gives each simulation rejection rate, nominal interval and split range. For the opposite-half scenario read local_half. The full-exposure reference is local_adjusted in ligand scenarios.
- results/sensitivity.csv lists first passing effect sizes across the grid. results/run.json records versions and computational source hashes.
- without_rings/ is the corresponding ablation. The figure can be regenerated from the two sets of CSVs.

## Evidence needed next

Freeze the distance model and readouts before a new cohort. Verify sample independence, coordinate scale and target coverage before applying this to GSE310352. Compare against published response models on the same hard decoys, including hidden cell states and correlated ligands. Validate with count-level simulations and orthogonal perturbation or protein measurements where available. For PDAC prioritize measurement reliability and a pathway-specific receiver panel before inferring chains or optimizing a network.

