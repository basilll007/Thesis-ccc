# Reproducibility Status & Verification Guide

**Audit Date:** 2026-12-25  
**Active Branch:** `plos-research-v1` (branched from `framework-v1` @ `8a9d8ea`)

---

## 1. Environment Inventory

| Environment | Python | Key Packages | Role |
|---|---|---|---|
| `D:\Anaconda\envs\thesis-model` | `3.11.18` | `torch 2.11.0+cu128`, `scanpy 1.11.5`, `anndata 0.12.19`, `scipy 1.17.1`, `sklearn 1.9.1`, `xgboost 3.2.0`, `pytest 9.2.0` | **Primary Cycle 1 execution & testing** (GPU-enabled) |
| `D:\Anaconda\envs\thesis-spatial-ccc` | `3.11.10` | `scanpy 1.10.3`, `squidpy 1.6.5`, `anndata 0.10.9`, `liana 1.5.1`, `scipy 1.14.1`, `sklearn 1.5.2` | Legacy prototype & Squidpy/LIANA (`pytest` not installed) |
| `D:\Anaconda\envs\pdac-bench` | — | Clone of `thesis-spatial-ccc` + `commot 0.0.3`, `SpatialDM 0.3.1` | External CCC tool comparison |
| `D:\Anaconda\envs\scgpt-zeroshot` | — | `scgpt`, `torch` (CPU), `torch_geometric` | Historical scGPT & GraphSAGE runs |
| `.venv_eda` | `3.12.13` | `torch 2.12.0.dev+cu128`, `anndata 0.13.4`, `scipy 1.18.1` | Exploratory scripts |

---

## 2. Automated Test Suite Status

| Suite | Command | Result |
|---|---|---|
| Matched dyadic CCC math & nulls | `D:\Anaconda\envs\thesis-model\python.exe -m pytest experiments/matched_ccc_baseline/test_dyadic_ccc.py -v` | **12/12 PASSED** |
| `ccc_audit` package & thesis reproduction | `$env:PYTHONPATH="F:\Thesis\framework\src"; D:\Anaconda\envs\thesis-model\python.exe -m pytest framework/tests -v` | **10/10 PASSED** |
| `model_dev` leakage, splits, metrics, GPU | `D:\Anaconda\envs\thesis-model\python.exe -m pytest model_dev/tests -v` | **20/20 PASSED** |

*(Note: `pytest` is absent from `thesis-spatial-ccc`; `framework/tests` requires `PYTHONPATH=F:\Thesis\framework\src` unless installed editable via `pip install -e framework`.)*

---

## 3. Historical Result Reproduction Verification

- **Artifact:** [`results/provenance/reproduction_check.json`](../results/provenance/reproduction_check.json)
- Independently re-derived Breast Xenium 6-NN (`C`, `M_legacy`, `E`, `Q`, 500 perms, `default_rng(42)`) and 15 µm 4-axis (`RandomState(42)`, 200 perms) directly from `data/processed/xenium_breast_baseline.h5ad` without modifying any historical file.
- Prior `framework/tests/test_reproduction.py` also independently verified PDAC v3 tumour `CAF->T` `z_Q`, model-v2 spillover `Q`, model-v2 XGBoost cross-type share, and model-v1 ridge neighbour gain.

---

## 4. Data Provenance & Checksums

- **Breast Xenium 2-FOV:** 10x Genomics public bundle (`CC BY 4.0`, 379,018,013 bytes, SHA-256 `cc1e987b06aa748a6b24d3d6f51fc0d6765daa4836c483f14ec4f1bd18b1779b`), processed to `data/processed/xenium_breast_baseline.h5ad` (7,163 × 280).
- **Mendeley PDAC-SMI CosMx:** Shiau, Cao et al. (`CC BY 4.0`, doi `10.17632/kx6b69n3cb.1`), 16 sections / 13 tumours.
- **GSE310352:** GEO archive (8 slides, 632,260 post-QC cells; patient independence and µm/px scale **unverified**).
- **GSE277783:** GEO Visium (54 included slides, 13 paired patients).
- **TCGA / CPTAC PDAC:** Bulk expression cohorts (`model-v2` survival track).
- **Caveat (from `framework-v2` git log `d62f3a9`):** `GSE28735` is a subset of `GSE62452`. Any citation of the `framework-v1` Phase B hypoxia survival pooled HR **must** first audit and resolve that overlap.

---

## 5. Exact Cycle 1 Reproduction Commands

```powershell
# 1. Unit tests
D:\Anaconda\envs\thesis-model\python.exe -m pytest experiments/matched_ccc_baseline/test_dyadic_ccc.py -v
$env:PYTHONPATH="F:\Thesis\framework\src"
D:\Anaconda\envs\thesis-model\python.exe -m pytest framework/tests -v
D:\Anaconda\envs\thesis-model\python.exe -m pytest model_dev/tests -v

# 2. Controlled matched dyadic comparison, sweeps, and figures
D:\Anaconda\envs\thesis-model\python.exe experiments/matched_ccc_baseline/run_matched_comparison.py

# 3. Foundation-model panel compatibility audit (CPU-only, no zero-imputation)
D:\Anaconda\envs\thesis-model\python.exe experiments/cellgemma/check_panel_overlap.py
```

---

## 6. Known Reproducibility Gaps

1. **No root `pyproject.toml` / OSI license file** (`framework/pyproject.toml` exists separately).
2. **Multiple overlapping Python envs** without a single unified lockfile.
3. **No GitHub Actions CI** running synthetic tests automatically.
4. **Tracked dirty file outside our scope:** `.serena/project.yml`, plus untracked `Papers/` and `framework_v2/` left untouched.
