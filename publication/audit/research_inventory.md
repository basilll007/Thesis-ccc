# Research inventory

Repository `F:\Thesis`, branch `plos-research-v1`, HEAD `6806601`; remote `github.com/basilll007/Thesis-ccc.git`. 139 commits, 2026-09-08 to 2026-12-25. Compiled 2026-12-25 by reading the artifacts, not the summary documents. Where a summary and an artifact disagreed, the artifact won.

## Workstreams

| # | Workstream | Where | Unit of inference | State |
|---|---|---|---|---|
| 1 | Matched dyadic scores and null ladder | `experiments/matched_ccc_baseline/`, `docs/mathematical_framework.md` | one breast sample | Verified; 22 unit tests pass |
| 2 | Pancreatic cohort audit (v2, v3, phase D) | `src/pdac/`, `results/pdac/` | 13 tumours | Verified |
| 3 | Calibration by planting on real geometry | `src/pdac/v3_phase2_calibration.py` | 3 sections | Verified |
| 4 | Decoy audit and E1-E4 ledger | `experiments/matched_ccc_baseline/run_aaai_audit.py` | 30 replicates per class | Verified; overlaps a manuscript under review elsewhere |
| 5 | Spillover control and predictive models | `model_dev/` | 13 tumours | Verified |
| 6 | Three-cell-type relays | `src/chain/`, `results/chain/` | 11-13 tumours | Verified negative, underpowered |
| 7 | Consistency set GSE310352 | `results/pdac/v3_phase4/` | 8 slides | Exploratory; patient independence unverified |
| 8 | framework v0.1.0 package | `framework/` | - | Not reproducible: nearest-neighbour defect |
| 9 | cellalibi v0.2.x | branch `framework-v2` | 3 sections | Phase 4b partial pass; Phase 5 paused |
| 10 | framework_v3 / v4 precision scores | `framework_v3/`, `framework_v4/` | 13 tumours | Preliminary, uncommitted |
| 11 | Hypoxia and survival | `src/translational/`, branch `framework-v2` | cohorts | One result withdrawn; remainder out of scope |
| 12 | Foundation models (scGPT, CellGemma) | `results/embedding_baseline/`, `experiments/cellgemma/` | one sample | Verified negative / incompatible |

## Independent checks run in this session
- `experiments/matched_ccc_baseline`: 22 tests pass (3.2 s).
- `framework_v4/test_v4.py`: 7 tests pass.
- Nearest-neighbour defect in `framework/src/ccc_audit/graphs.py` reproduced: of 500 random points, 0 kept their true nearest neighbour. Every other graph builder in the repository passes query points explicitly and is unaffected.
- `results/benchmark_summary.csv` counts compare uncorrected scores against a BH-corrected one; claim C03 recomputes all four after BH.
- 22 of 22 curated references verified against Crossref and Europe PMC.

## Scope decision
The manuscript covers workstreams 1, 2, 3, 5 and the negative result of 6. Workstreams 4, 7, 9, 10, 11 and 12 are excluded: either out of scope, not verified, or overlapping a submission elsewhere.
