# PLOS Computational Biology Submission Readiness Assessment

**Date:** 2026-12-25  
**Target Journal:** *PLOS Computational Biology* ([Submission Guidelines](https://journals.plos.org/ploscompbiol/s/submission-guidelines))  
**Working Manuscript Direction:** *"Disentangling Expression Compatibility and Spatial Opportunity in Cell–Cell Communication Inference"*

---

## 1. Editorial & Policy Checklist

| Requirement | Current Repository Status | Gap / Action Required | Priority |
|---|---|---|---|
| **Original computational / biological insight** | Strong diagnostic & methodological thesis: (1) score-form vs spatial-restriction vs self-loop confounding, (2) global vs within-type vs tile-constrained nulls, (3) empirical power floor & zonation FPR in PDAC (13 tumours), (4) optical segmentation spillover (23% excess CAF RNA in touching macrophages), (5) matched dyadic framework with 12/12 unit tests. | Synthesize Breast Xenium + PDAC CosMx + GSE310352 into one cohesive narrative (avoid sounding like "we combined CellGemma + Arc"). | **HIGH** |
| **Statistical rigor & no pseudoreplication** | PDAC v2/v3/model-v1/v2 properly use patient/tumour (n=13) as unit of inference + block-bootstrap + grouped CV. Breast Xenium is explicitly flagged as 1 sample (2 FOVs; within-sample diagnostic only). | Acquire/run ≥ 1 independent **multi-patient breast** spatial dataset (e.g., public Xenium breast cohort) if framing breast as primary biological claim. | **HIGH** |
| **Mandatory public code sharing & license** | Code is on GitHub (`framework-v1` / `plos-research-v1`), installable `framework/` (`ccc_audit` v0.1.0), and `experiments/matched_ccc_baseline/`. | Add explicit OSI license file (MIT/Apache 2.0) at repo root, archive release via Zenodo DOI, ensure clean `pyproject.toml` installation for `spatialccc` / `ccc_audit`. | **HIGH** |
| **Data Availability Statement (DAS)** | All core datasets are public: 10x Xenium Human Breast 2-FOV (CC BY 4.0), Mendeley PDAC-SMI CosMx (CC BY 4.0, doi:10.17632/kx6b69n3cb.1), GSE310352, GSE277783, TCGA/CPTAC. | Write exact DAS listing URLs, accessions, licenses, SHA-256 checksums, and downloader scripts; note GSE310352 patient-independence caveat. | **MEDIUM** |
| **Reproducibility & dependencies** | `environment.yml`, `requirements.txt`, `model_dev/environment.yml`, `pytest` suites passing (12/12 dyadic + 10/10 framework + 20/20 model_dev). Exact reproduction verified (`reproduction_check.json`). | Add pinned lockfile (`uv.lock` / conda export), single end-to-end reproduction script/CI workflow (GitHub Actions on synthetic test data < 100 MB). | **MEDIUM** |
| **Benchmarking against established CCC tools** | Partial: `pdac` phase4 ran Squidpy, COMMOT, SpatialDM (env `pdac-bench`); `framework-v2` started LIANA+/Squidpy/SpatialDM on semi-synthetic replicates (stopped by memory pressure). | Complete matched LR-resource benchmark comparing `dyadic_ccc` / `ccc_audit` vs Squidpy, LIANA+, SpatialDM, COMMOT, and (if R available) CellChat on identical semi-synthetic + real inputs. | **HIGH** |
| **Biological validation / experimental grounding** | Literature-grounded candidates (`CXCL12–CXCR4`, `CD86–CTLA4`, `PTN–SDC4`, `CD274–PDCD1`); spillover control completed in PDAC (`model-v2`); hypoxia prognostic validation completed (GSE62452/GSE28735, note `framework-v2` flag on GSE28735⊂GSE62452 overlap!). | Verify and propagate the `framework-v2` overlap warning (`GSE28735` subset of `GSE62452`, check `GSE57495` confirmation) before citing any hypoxia survival claim! Never claim direct signaling activation from RNA alone. | **CRITICAL** |
| **Foundation-model contribution (if included)** | `scGPT` tested locally (negative result: PCA beat scGPT in silhouette and GraphSAGE link prediction). `CellGemma` & `Arc State/Stack` audited (direct Xenium incompatible). | Only include foundation models if Stage 2B/3 whole-transcriptome experiments show **genuine incremental value** or rigorous negative/incompatibility insight. | **MEDIUM** |

---

## 2. Biggest Reviewer Risks to Pre-empt

1. **"One tissue section (7,163 cells) is underpowered and cannot generalize."** → Lead with the **16-section / 13-tumour PDAC CosMx cohort** + **8-slide GSE310352** for multi-sample claims; use Breast Xenium 2-FOV as the motivating diagnostic case study demonstrating exact math & failure modes.
2. **"Why didn't you test CellChat / CellPhoneDB / LIANA+ on identical LR resources?"** → Complete a harmonized LR-resource comparison on the real & semi-synthetic benchmark.
3. **"Does your framework merely rediscover that global nulls are flawed?"** → Emphasize the **quantitative decomposition** (`M_exact` self-loop repair, `C` vs `M_exact` score-form vs `M_exact` vs `E` proximity vs `within_type_tile_expr` local coupling, plus **23% spillover** falsification and **empirical power floor** calibration).
4. **"Hypoxia survival validation cohort overlap."** → The `framework-v2` git log explicitly records: `d62f3a9 v2 Phase 1: GSE28735 is a subset of GSE62452; hypoxia correction note; pre-registered GSE57495 confirmation`. **Do NOT cite the `framework-v1` pooled Phase B p-value without explicitly auditing and resolving that overlap.**

---

## 3. Verdict: Current Readiness

**PRE-SUBMISSION / NOT YET READY** (strong methodological core, solid engineering & unit tests, verified negative/diagnostic results, but requires: (a) completing harmonized multi-tool benchmark, (b) resolving the `GSE28735`/`GSE62452` overlap note in any translational claim, (c) adding root OSI license + CI + Zenodo-ready package structure, and (d) manuscript drafting around verified artifacts).
