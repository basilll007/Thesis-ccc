# Project context

Scientific context for agents. The author's original prototype context is `../docs/PROJECT_CONTEXT.md`. Numbers live in `evidence/claims_evidence_matrix.csv`; this file deliberately repeats none.

## Question
How much of an inferred spatial cell-cell communication (CCC) signal is specific to proximity, once cell-type composition, score form, tissue zonation and segmentation spillover are accounted for, and could the audit have detected a real effect?

## Design
| Step | Data | Unit of inference | Claims |
|---|---|---|---|
| Matched dyadic decomposition: M_exact (non-spatial), E (edge), Q = E/M_exact | Breast Xenium, one sample | none (diagnostic) | C01-C05 |
| Decoy audit and receiver-response ledger | Breast Xenium | replicate / axis | C06, C07 |
| Tumour-level cohort test under several nulls | PDAC CosMx | tumour (13) | C08-C10 |
| Calibration by planting effects on real geometry | PDAC CosMx, three sections | simulation | C11 |
| Spillover and neighbour-prediction controls | PDAC CosMx | tumour (13) | C12, C13 |
| Three-cell-type relays | PDAC CosMx | tumour | C14 (supplement) |

## What the results support
The edge score mostly mirrors cell-type products. Proximity-specific enrichment is not established at tumour level, and the calibration shows the test had little or no power in small sections. The contribution is a **measurement and calibration study**, not a new method and not a biological discovery of absent signalling.

## Traps
- `../FINDINGS.md` still calls the hypoxia survival result "independently validated". It is **withdrawn** (C17): GSE28735 is contained in GSE62452, so patients are counted twice.
- Verdicts from `framework` v0.1.0 are withdrawn (C18): its neighbour graph dropped the true nearest neighbour.
- Three submissions under review elsewhere overlap claims C06 and C07. The author must declare them.
- No primary null was pre-registered.
- `raw_materials/` and `Papers/` are git-ignored and absent from this machine. The manuscript writers cannot run until the author restores `raw_materials/`.

## Target
PLOS Computational Biology, Research Article. Profile: `config/journals/plos_comp_biol.yaml`. Readiness: `reviews/plos_editorial_readiness.md`.
