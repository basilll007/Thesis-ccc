# Phase 1 fallback QA

**PASS** · 45 passed, 0 failed, 0 pending.

Codex reviewed Claude’s E1 and reran its own G0 tests. This is a fallback review, not an independent second author for G0.

Run `.venv/bin/python -B src/phase1/qa_verify_phase1.py` from the repository root. Exit 1 signals failed checks. Pending evidence does not constitute clearance.

## Original E1 findings before amendment

Exclusive labels forced zero intratumour T counts in 10,974 breast and 9,060 PDAC rows. Omitting CD274 and PDCD1 from the exclusion set changed the expected normalization in 4,235 breast rows. The plan confused five PDCD1-positive cells with six transcripts. Nine nonpooled flags lacked joint evidence. These findings were sent to Claude and Antigravity.

## Current checks

|Status|Check|Evidence|
|---|---|---|
|PASS|C17 withdrawal|3 C17 lines|
|PASS|Smoke test and manifest schema|PLUMBING SMOKE TEST ONLY — Provisional PDAC treatment-status example; DO NOT CITE as a scientific baseline|
|PASS|G0 provenance|54 digests, differences []|
|PASS|G0 measurement schema|1493 gene rows|
|PASS|G0 population and axis keys|18 scopes, 561 screens|
|PASS|G0 unittest rerun|........ ---------------------------------------------------------------------- Ran 8 tests in 0.037s  OK|
|PASS|Matrix alignment|(7275, 280)|
|PASS|PDCD1 cells versus transcripts|Raw matrix 5 positive cells, 6 transcripts. Plan statements [('6', '6'), ('6', '6'), ('5', '6')]|
|PASS|Preregistered marker sets|Nine S genes distinct from typing genes|
|PASS|S inclusion|['CTLA4', 'LAG3', 'HAVCR2', 'TIGIT', 'FOXP3', 'CD86', 'MRC1']|
|PASS|Breast anchor schema|10974 anchor-radius rows|
|PASS|Breast compartment identifiability|10249 rows with intratumour T, 2427 with peritumour T. Cell identity alone cannot define compartment.|
|PASS|Breast undefined density guard|6235 rows must be flagged with missing E|
|PASS|Breast routing|395 eligible, 10579 retained as NOT_TESTABLE|
|PASS|Primary 65 um supported estimate|Both areas positive in 24 non-edge eligible anchors, rho 0.0287. Summary reports 24 and 0.0287.|
|PASS|S composite 30 um|3658 anchors|
|PASS|S composite 65 um|3658 anchors|
|PASS|S composite 100 um|3658 anchors|
|PASS|Nine-gene pre-transform mask|0/10974 rows differ from independently excluding all nine S genes including CD274 and PDCD1|
|PASS|PDAC anchor schema|9060 anchor-radius rows|
|PASS|PDAC compartment identifiability|2406 rows with intratumour T, 841 with peritumour T. Cell identity alone cannot define compartment.|
|PASS|PDAC undefined density guard|1808 rows must be flagged with missing E|
|PASS|PDAC routing|0 eligible, 9060 retained as NOT_TESTABLE|
|PASS|No fabricated PDAC S|Crop S placeholder retained. Full status checked against both full-cohort outputs.|
|PASS|Breast independent 6-neighbour reconstruction|3658 interface anchors, 0 count discrepancies|
|PASS|Breast positive area for primary analysis|6235 rows lack one compartment, 0 eligible non-edge rows affected. An absent compartment has undefined density.|
|PASS|PDAC independent 6-neighbour reconstruction|3020 interface anchors, 0 count discrepancies|
|PASS|PDAC positive area for primary analysis|1808 rows lack one compartment, 0 eligible non-edge rows affected. An absent compartment has undefined density.|
|PASS|Pooled power and zonation|0 of 80 joint passes, 60 within effect ceiling|
|PASS|No unsupported joint flags|0 nonpooled positive adequacy flags|
|PASS|analytical fields|48 rows|
|PASS|empirical_v3_by_section fields|100 rows|
|PASS|empirical_v3_pooled fields|80 rows|
|PASS|observed_breast_panel fields|22 rows|
|PASS|One section per tumour|120 rows, 0 mismatches across 8 selections × 15 strata|
|PASS|E2 topology|16 cohort-graph rows|
|PASS|E2 complete null families|1728 null rows and 576 distinct comparisons|
|PASS|E2 BH global_label|Recalculated four families independently|
|PASS|E2 BH within_type_expr|Recalculated four families independently|
|PASS|E2 BH within_type_tile_expr|Recalculated four families independently|
|PASS|E2 PDAC provenance|78 matched tumour rows. Fisher aggregation inherits repeated-section dependence.|
|PASS|pdac_immune_excluded_geometry_candidate|335 node expression maps, 904 distance and endpoint checks|
|PASS|pdac_tumor_infiltrated_geometry_candidate|322 node expression maps, 2353 distance and endpoint checks|
|PASS|breast_tumor_fibroblast_immune_interface|406 node expression maps, 3192 distance and endpoint checks|
|PASS|Stable input snapshot|Changed during QA []|

## Interpretation limits

The initial corrected geometry still assigned a density of zero when a compartment had no area. This affected 20 eligible non-edge rows, one at 65 µm. Retain the rows in the ledger and exclude undefined contrasts from estimation.

Desert status should be reported independently of the 25-cell floor. Audit density confounding before interpreting S. Overlap multiplicity is a sensitivity assumption, not a validated effective sample size. The locked formula describes anchor counts, while the analytical table scales T-cell counts. Separate those estimands before publication.

The six-neighbour compartment is a spatial proxy. It remains sensitive to marker calls and tissue edges. Single-specimen anchor counts do not supply patient replication. Treat transferred T-cell floors as screening rules. Panel detectability, anchor eligibility and calibrated joint power answer different questions.

Input hashes are in qa_summary.json.
