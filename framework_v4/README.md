# Joint latent ligand–receptor analysis | v4

## Decision

Keep v3 as the reference and use v4.2 for exploratory ligand analysis. Precision weighting improved detection of moderate CXCL12 signals over v3. **The strict goal of higher sensitivity without any increase in false positives was not met.** The joint prior itself showed no clear advantage. There is little power to detect a receptor interaction when an independent count split supplies the receptor readout.

## What changed

The model estimates local ligand exposure and receptor availability together from noisy transcript counts. It integrates over their joint distribution, retaining uncertainty and covariance when estimating the receptor-dependent response. It fits separate ligand and interaction scores with spatial and technical controls. Receiver response values are excluded from the latent fit.

The first pooled model (v4.0) detected 25.30% of moderate ligand signals against 47.58% for v3. Accounting for variation between individual senders and local receptor context (v4.1) recovered 46.14% against 46.04% for v3 in a new run. In v4.2 we weighted section evidence using its estimated precision. Each round used fresh simulations on the same tumours. Only within-round contrasts are paired. These were exploratory development steps.

## Primary benchmark

The PDAC-SMI dataset contained 717,493 cells across 16 sections from 13 tumours. For the primary analysis, 22,864 matched macrophages were exposed to nearby cancer-associated fibroblasts (CAFs). We used real tissue geometry and transcript counts with simulated responses of known strength. Each scenario comprised 50 molecular splits and 100 paired response draws per split. The table reports detection rates or the highest false-positive rate across the relevant negative controls in the final round.

| CAF CXCL12 → macrophage C1Q | v2 or raw interaction | v3 | v4.2 |
|---|---:|---:|---:|
| Ligand, 0.10 SD | 10.60% | 7.06% | 8.06% |
| Ligand, 0.25 SD | 49.80% | 47.74% | **51.38%** |
| Ligand, 0.50 SD | 87.82% | 94.14% | 96.00% |
| Highest ligand false-positive rate | 3.30% | 1.86% | 1.76% |
| Split CXCR4 interaction, 0.25 SD | 9.86% | 5.34% | 5.82% |
| Highest interaction false-positive rate | 5.72% | 3.64% | 3.78% |

V2 only tests ligand effects. The first column uses the raw v3 comparator for interactions. Both first-column tests use a 5% sign test. V3 and v4.2 use scaled tumour sign flips at 1%. With the same scaled test, v2 ligand sensitivity was 48.12% at 0.25 SD.

- **Moderate ligand sensitivity.** The v4.2 gain was 3.64 percentage points over v3 (paired 95% interval 2.20 to 5.06), 1.58 over historical v2 (−0.56 to 3.66) and 3.26 over scaled v2 (1.24 to 5.26).
- **False positives.** The maximum across controls fell for ligand detection, yet the distant ligand control (40–80 µm) rose from 1.24% to 1.60% versus v3. The increase was 0.36 points (0.14 to 0.60). The upper bootstrap bound on the largest increase was 0.62 points. This met the one-point tolerance chosen for development, which allows some increase. All ligand control rates were lower than historical v2.
- **Mechanism.** On identical draws, removing section weights lowered moderate ligand sensitivity to 47.46%, a paired gain from weighting of 3.92 points (3.14 to 4.66). Using independent marginal priors with weights gave 51.74%. The joint-minus-independent contrast was −0.36 points (−0.90 to 0.14).
- **Receptor measurement.** Reusing the measured receptor counts to generate the response gave 73.30% sensitivity for v4.2 at 0.25 SD. Using the held-out receptor counts gave 5.82%. The split-receptor gain over v3 was 0.48 points (−0.38 to 1.42). A shared noisy measurement can make the task look much easier.
- **Generality.** For T-cell IFNG → macrophage CXCL9/CXCL10, moderate ligand sensitivity was 20.28% for v2, 10.64% for v3 and 10.54% for v4.2. The primary gain did not generalize to this axis.

## Measured tissue responses

All six v4.2 tests had Holm-adjusted p = 1.00. For CAF CXCL12 → macrophages, 10 of 13 tumours had positive ligand scores and 6 of 13 had positive interaction scores. The corresponding unadjusted scaled p-values were 0.340 and 0.483. For T-cell IFNG → macrophages, 18,479 receivers were available in 11 tumours and only four tumours met the probe coverage criterion. CAF CXCL12 → cytotoxic T cells had 607 matched receivers in three tumours, too few to resolve either cutoff.

The simulations estimate conditional performance on these tissue layouts. The intervals quantify split variability and exclude between-cohort uncertainty. No measured association established receptor-mediated signalling. Independent tissue with a more reliable receptor measurement would be the most useful next validation.

## Reproduction

The framework_v4 folder contains the analysis and three result directories. Use results for v4.0, revision for v4.1 and precision for v4.2. In each, summary.csv contains paired decision metrics, benchmark.csv has all scenario rates, paired_splits.csv retains split-level rates, and observed.csv contains tissue tests. Sections, estimates and tumours have their own tables. Rates are proportions. The method label v4 refers to the variant for that directory. The passed flag uses the practical tolerance. Use strict_point_nonpositive and strict_upper_nonpositive to check the stricter false-positive criteria.

Run from framework_v4 in the thesis-spatial-ccc environment with Python 3.11, NumPy 1.26.4, SciPy 1.14.1, pandas 2.2.3, h5py 3.12.1, Matplotlib 3.9.2 and Pillow. Raw H5AD and scratch caches are excluded from the archive. The v3 estimates used for verification are included. Figures can be regenerated directly from the included tables with the last command.

```
python -B pdac.py ../data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad work/cache
python -B run.py
python -B compare.py work/sim results
python -B revision.py
python -B compare.py work/revision revision
python -B precision.py
python -B compare.py work/precision precision --weighted
python -B test_v4.py
python -B figures.py
```

Seven verification tests passed on the local run, including agreement with 132 prior section scores and a replay of the primary weighted sensitivity calculation.
