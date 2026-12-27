# Reproducibility Checklist (Independent Audit)

**Agent:** Research Agent 04
**Date:** 2026-12-26
**Scope:** All workstreams reachable from `main` (consolidated 2026-12-25).

Legend: PASS = verified present; PARTIAL = present but incomplete; FAIL = missing; N/A = not applicable.

## 1. Dataset provenance

| Item | Status | Evidence |
|---|---|---|
| Dataset names and accessions documented | PASS | research_audit.md, claims matrix (dataset_id column) |
| Licenses stated (CC BY 4.0) | PASS | plos_editorial_readiness, README |
| Checksums recorded | PARTIAL | Not consistently present; data availability statement pending |
| Immutable raw data preserved | PASS | data/raw/ referenced; raw integer counts aligned to h5ad (E26) |
| Dataset versions recorded | PARTIAL | Versions named (e.g., Mendeley kx6b69n3cb v1) but no hash for all |

## 2. Environment definitions

| Item | Status | Evidence |
|---|---|---|
| Primary env (thesis-model) pinned | PASS | Python 3.11.18, PyTorch 2.11.0+cu128, Scanpy 1.11.5, etc. |
| Legacy env (thesis-spatial-ccc) pinned | PASS | Python 3.11.10, Squidpy 1.6.5, LIANA 1.5.1 |
| GPU/CPU hardware documented | PASS | Ryzen 9 8940HX, RTX 5060 8GB, 31GB RAM |
| Dependency lock file | PASS | publication/requirements-lock.txt |
| Environment rebuild documented | PASS | model_dev report: env rebuilt on F: after D: volume loss |

## 3. Configuration and random seeds

| Item | Status | Evidence |
|---|---|---|
| Fixed seeds (42) | PASS | default_rng(42), RandomState(42) throughout |
| Seed documented per experiment | PASS | experiment_inventory.csv seed column |
| Config files | PARTIAL | framework configs exist; no single top-level config |

## 4. Reproducible commands

| Item | Status | Evidence |
|---|---|---|
| Per-experiment scripts named | PASS | experiment_inventory.csv script_or_module |
| Non-destructive reproduction check | PASS | results/provenance/reproduction_check.json (breast 6-NN PASS <1e-8; 15um 4-axis EXACT) |
| Single end-to-end script | FAIL | No single command reproduces all; noted as AMBER in editorial readiness |
| CI / automated tests | FAIL | No continuous integration; tests run manually |

## 5. Experiment identifiers and outputs

| Item | Status | Evidence |
|---|---|---|
| Experiment IDs (E01-E31) | PASS | experiment_inventory.csv |
| Run IDs and timestamps | PASS | model_dev run folders timestamped |
| Complete output records | PASS | Artifacts listed per experiment |
| Claims-evidence matrix | PASS | publication/audit/claims_evidence_matrix.csv (C01-C18) with git_commit and hashes |

## 6. Error handling and recovery

| Item | Status | Evidence |
|---|---|---|
| Failed checkpoint recovery documented | PARTIAL | Model dev reports OOM attempts and rebuild; no automated recovery |
| Memory pressure handling | PARTIAL | Phase 5 paused due to memory; documented |
| Tests for edge cases | PARTIAL | Unit tests for core math; edge-case tests listed in section 7 not yet implemented |

## 7. Independent edge-case test designs (to be implemented by responsible agents)

These tests must be added by the owning agents; this auditor did not modify production code.

- Empty dataset: dyadic_ccc on zero cells must return NaN/empty, not crash.
- Missing genes: LR pair with ligand or receptor absent must be skipped with a logged reason, not zero-imputed.
- Missing cell types: type set empty must yield NaN, not division by zero.
- Duplicate cell identifiers: graph builder must reject or de-duplicate.
- Isolated graph nodes: radius graph with no neighbors must yield NaN E, not 0.
- Incorrect units: coordinates in pixels vs micrometres must be flagged (GSE310352 scale unverified).
- Invalid coordinates: NaN/inf coordinates must raise, not propagate.
- Missing patient identifiers: tumor-level aggregation must require patient id.
- Single-class validation partition: grouped CV with one class in a fold must be detected.
- Overlapping spatial regions: tile-based tests must handle boundary cells consistently.
- Invalid statistical inputs: zero variance null must yield z=0, p=1, not NaN.
- Failed checkpoint recovery: re-running after partial output must not duplicate or corrupt results.

## 8. Verification procedures

- Reproduction check: re-run breast 6-NN and 15um 4-axis; compare to stored CSVs with tolerance <1e-8 (PASS verified).
- Unit tests: `experiments/matched_ccc_baseline` (22 tests), `framework_v4` (7 tests), `model_dev` (20 tests). All passing at last report.
- Nearest-neighbour defect probe: 500 random points, 0/500 kept true NN in old code; 500/500 in fixed code (verified on main).
- Manuscript pipeline: `validate_evidence.py` re-derives every claim; fails if any usable claim rests on untracked/modified artifact.

## 9. Outstanding reproducibility gaps

1. No single end-to-end reproduction script.
2. No CI; tests run manually.
3. No OSI license at repository root.
4. No Zenodo archive/DOI.
5. Figures are PNG with baked-in titles; PLOS needs TIFF/EPS 300-600 dpi.
6. GSE310352 patient identity, pixel scale, author labels unverified.
7. CellGemma/Arc models untested on valid whole-transcriptome data (pending GPU).