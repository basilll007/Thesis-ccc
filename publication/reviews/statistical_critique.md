# Statistical critique

## S1 (HIGH) Non-significance is not absence
With 23-26 T cells, power for a planted two-fold effect is zero (C11). Any sentence of the form "there is no proximity-specific signal" is unsupported; the supported form is "an effect of this size would not have been detectable". Enforced by a forbidden-wording check.

## S2 (HIGH) Comparisons between scores must use the same correction
`results/benchmark_summary.csv` reports three uncorrected counts beside one BH-corrected count. Claim C03 recomputes all four after BH correction (29, 22, 10, 5). The raw summary numbers must not be quoted.

## S3 (MEDIUM) Add-one p-values have a floor
With 500 permutations the smallest p is 1/501 = 0.002, so a z-score of 67 (C04) cannot be converted into a small p-value. Report z and the permutation count together, never an extrapolated p.

## S4 (MEDIUM) Thirty replicates per decoy class give wide intervals
A pass rate of 3.3% has a 95% interval of 0.1% to 17.2% (`aaai_decoy_audit_summary.csv`). Report intervals with every rate, as C06's uncertainty field requires.

## S5 (MEDIUM) The Wilcoxon test in C09 is one-sided and not pre-registered
p=0.016 across 13 tumours is suggestive, not confirmatory, and the claim text already says the audit cannot attribute the shift to contact. Keep that qualification in every reuse.

## S6 (MEDIUM) Multiplicity across the whole study
Corrections are applied within analyses, not across the many axes, annotations, nulls and graphs explored. State that the study is exploratory and that no single family-wise error rate is controlled.

## S7 (LOW) Ratio of two noisy estimates
Q = E / M_exact is unstable when M_exact is small. The block bootstrap in `results/pdac/v3_phase3/` addresses this for the headline; mention the instability where sparse axes appear.

## S8 (LOW) Bootstrap intervals from 13 tumours
Percentile intervals on 13 units are coarse. Report them as approximate.
