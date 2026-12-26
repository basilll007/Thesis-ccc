# Branch Archive Manifest — Single-Branch `main` Consolidation

**Consolidation Date:** 2026-12-25  
**Retained Branch:** `main` (local consolidation merge `43f32e1` + local workspace updates commit)  
**Pre-Consolidation Full Backup Bundle (local, gitignored):** `model_cache/git_backup_pre_single_branch_20261225.bundle` (25 refs verified via `git bundle verify`)  
**External Worktree Preserved Log:** `framework/results/v2_phase2/pytest_gpu.txt` (copied from `F:\Thesis-framework-v2` before detaching HEAD; backup copy also in `model_cache/archived_worktree_untracked/pytest_gpu.txt`)

> Every historical branch below is **100% merged into `main`** (verified by `git merge-base --is-ancestor` and safe `git branch -d`) **and** permanently pinned by an annotated Git tag.

---

## Archived Branch & Milestone Tags

| Tag | Original Branch / Tag | Short SHA | Full SHA | Date | Subject |
|---|---|---|---|---|---|
| `archive/chain-v1` | `chain-v1` | `cfb111c` | `cfb111c30093063f98aaccd46d42322c31ed340c` | 2026-11-16 | chain: run logs (package versions, commit hash, parameters) |
| `archive/pdac-v2` | `pdac-v2` | `1173e52` | `1173e52aa175bd2b0ed4c7881aace45b7bf1a90d` | 2026-10-25 | Phase D2 (v2): tumour-level CAF->T view (0/13 tumours Q after BH; exploratory directional trend); summary restructured around the lead question |
| `archive/thesis-v3` | `thesis-v3` | `8021098` | `8021098a818687eafea8288775367f74acb9fcb3` | 2026-11-15 | v3 Phases 4-5 resumed: GSE310352 consistency audit (8 slides; marker Q>1 in 8/8, 0-1 BH-significant; independence unverified) and GSE277783 Visium programs (13 paired patients; hypoxia program q=0.012); validation, synthesis, summary and claims register |
| `archive/translational-v1` | `translational-v1` | `ecfcf84` | `ecfcf8415273b2194552d6b425b56ec2de08d561` | 2026-11-15 | translational: preserve vetted cohorts and document partial draft PR hand-off |
| `archive/model-v1` | `model-v1` | `8ae8bab` | `8ae8babef7508d8013d424d9e5775137b9ac44ee` | 2026-11-16 | Dashboard: new 'Neighbour Models' page (figures, explanations, biology background, interpretation, outcome); nav link on all pages; index card; README sections |
| `archive/model-v2` | `model-v2` | `48bc213` | `48bc213cc0fba0a5b65c718a5dab06caa84d0d75` | 2026-11-17 | model-v2: SHA-256 checksums for all large v2 artefacts (per-fold predictions, archived old-env files) |
| `archive/framework-v1` | `framework-v1` | `8a9d8ea` | `8a9d8eac46339978504963a71baeeab53da3f185` | 2026-11-17 | Phase B & Phase C: independent hypoxia validation deliverables, framework report, and findings claims register |
| `archive/framework-v2` | `framework-v2` | `71fb5aa` | `71fb5aa22b83f7ff9da8b8746a6ddf18507a7a3b` | 2026-11-18 | v2 Phase 5 partial: T2-b tool chunks (squidpy 11, LIANA+ 10, SpatialDM 8 settings); run stopped by system memory pressure |
| `archive/plos-research-v1` | `plos-research-v1` | `a75c7ea` | `a75c7ea64c4e2d11ab7564f8efca0f1c78da7229` | 2026-12-25 | Cycle 3: Local RTX 5060 CellGemma E4B (NF4+CPU PLE), Exp A/B/C counterfactual CCC |
| `aaai27-submitted` *(pre-existing milestone)* | tag | `3cde438` | `3cde438ec565bae3055dc9181d70bd689a1894c8` | 2026-09-24 | feat: S-PCST signaling backbone optimization, cross-FOV spatial replication, and multi-axis panel expansion |

---

## How to Inspect or Restore an Archived Branch

```bash
# Inspect commit log / files at an archived branch tip
git show archive/framework-v2
git ls-tree -r --name-only archive/thesis-v3

# Temporarily browse or recreate a branch from an archive tag
git checkout -b restore-framework-v2 archive/framework-v2

# Full disaster recovery from the local bundle backup
git clone model_cache/git_backup_pre_single_branch_20261225.bundle thesis-restored
```

---

## Double-Blind / Local-Only Paths Excluded via `.gitignore`

- `/Papers/` — 3 under-review AAAI 2027 PDFs (kept locally on disk; excluded from public GitHub repo).
- `/publication/raw_materials/` — unpublished manuscript source text & figures (kept locally on disk; `publication/tests/fixtures/raw_materials/` remains tracked because the ignore rule is anchored to repo root).

---

## External Linked Worktrees

- `F:\Thesis-ccc-translational` — detached at `ecfcf84` (folder preserved on disk).
- `F:\Thesis-framework-v2` — detached at `71fb5aa` (folder preserved on disk; untracked `pytest_gpu.txt` copied into `main`).
- `C:\Users\basil\orca\workspaces\.orca-preparing\30780-e625a24a-1f3e-47d5-8224-a930f30695b0` — untouched (already detached, locked).
