# Arc Foundation Models Compatibility Matrix

**Audit Date:** 2026-12-25  
**Resources Audited:**
- [Arc State](https://arcinstitute.org/tools/state) (`ArcInstitute/state`, `arcinstitute/SE-600M`, `ST-*`)
- [Arc Stack](https://arcinstitute.org/tools/stack) (`ArcInstitute/stack`, `arcinstitute/Stack-Large`)
- [Arc Virtual Cell Atlas](https://arcinstitute.org/tools/virtualcellatlas) (`scBaseCount`, `Tahoe-100M`)

---

## 1. Side-by-Side Architecture & Task Comparison

Models are **not interchangeable**: they solve distinct biological tasks with different input contracts, training corpora, and licenses.

| Dimension | `scGPT` (Existing Local Baseline) | `Arc State` (`SE-600M` + `ST`) | `Arc Stack` (`Stack-Large`) | `CellGemma` (`google/cellgemma-e4b`) |
|---|---|---|---|---|
| Developer | Bowang Lab | Arc Institute | Arc Institute | Google DeepMind |
| Primary Task | Cell-state embedding (zero-shot) | **SE:** cell-state embedding; **ST:** set-level perturbation transition | In-context learning across cell sets (zero-shot perturbation/condition) | Perturbation-response prediction (ranked residual DEGs + MLP decoder) |
| Architecture | Gene-token transformer (`512-d` emb) | **SE:** 16-layer transformer (`~700M` params, `2048-d` hidden); **ST:** set-transformer | 2D tabular attention (within-cell genes & between-cell context; `~217M` params) + gene modules | Gemma 4 E4B decoder-only LLM (`8B` total / `4.5B` effective) + `ExpressionDecoder` |
| Training Corpus | Whole-human scRNA-seq (`60,697` gene vocab) | Hundreds of millions of human single cells + perturbation screens (Tahoe, Parse, Replogle) | `149M` uniformly processed human cells (`scBaseCount`) | CZ CELLxGENE, HCA, scBaseCount + perturbation fine-tuning |
| Input Contract | AnnData `.h5ad` (subset of vocab; local Xenium: 274/280 genes) | AnnData `.h5ad`; `state emb` CLI for SE; `state tx` (default 2,000 HVGs in `obsm['X_hvg']`) for ST | Cell-by-gene matrix chunks / AnnData `.h5ad` with query + context cells | Strict cell-sentence prompt (top 1,000 expressed genes) + `mean_delta_global` |
| Spatial Info Used? | **No** (expression only) | **No** (set-based, no coordinates) | **No** (context set, no coordinates) | **No** (single-cell / perturbation context) |
| Code / Weight License | MIT (code) | Code: **CC BY-NC-SA 4.0**; Weights: Arc `MODEL_LICENSE.md` / non-commercial terms | **Non-commercial license** (`MODEL_LICENSE.md` & acceptable-use policy) | **Apache 2.0** |
| Inference VRAM | CPU feasible (local: 71.5s for 7,163 cells) | **SE:** 16–24 GB VRAM recommended (GPU required for practical speed); **ST training:** A100/H100 80 GB | **~24 GB VRAM** recommended for inference; developed on H100 80 GB | **14.4–16 GiB** (`bfloat16`); 16–48 GB GPU recommended |
| Local RTX 5060 (8 GB) | Already cached locally (`models/scgpt_whole_human`) | Tight/OOM for large batches; small-batch fp16/bf16 smoke test possible only after install | Likely tight/OOM for full context tables; cloud ≥ 24 GB recommended | **Insufficient VRAM** in `bfloat16` |
| Install Command | Existing `scgpt-zeroshot` conda env | `arc-state` (via `uv`) | `pip install arc-stack` / `uv` | `transformers` / `vLLM` / `SGLang` |

---

## 2. Role of Arc Virtual Cell Atlas

The **Arc Virtual Cell Atlas** (>600M standardized single cells in Parquet/`.h5ad` formats, uniting `scBaseCount` and `Tahoe-100M`) is a **data resource**, not a model. It provides the cleanest source of valid whole-transcriptome control/perturbation `.h5ad` inputs for:
1. Validating **CellGemma** (Experiment A/B) without forcing incompatible 280-gene Xenium inputs into its prompt.
2. Fairly benchmarking **Arc State (`ST`)**, **Arc Stack**, and **CellGemma** on a shared perturbation-response task (matching cell line, perturbation, gene intersection, and `Cell-Eval` DEG metrics).

---

## 3. Compatibility with Existing Spatial Datasets

| Dataset | Panel Genes | Median Detected / Cell | `scGPT` Vocab Overlap | `Arc State SE-600M` Readiness | `Arc Stack` Readiness |
|---|---|---|---|---|---|
| Breast Xenium 2-FOV | 280 | 46 | **274/280 (97.86%)** | **PRELIMINARY / OOD RISK** (`280 / 2,000 = 14%` of default ST HVG count; targeted panel shift) | **PRELIMINARY / OOD RISK** (gene module tokens expect broad scRNA-seq matrix) |
| PDAC CosMx U5-a (contract crop) | 960 | 247 | **958/960 (99.79%)** | **MODERATE** (`960 / 2,000 = 48%` of default ST HVGs; worth testing on ≥ 24 GB GPU) | **MODERATE** (small-scale zero-shot test feasible on ≥ 24 GB GPU) |

---

## 4. Planned Fair Benchmark Protocol (Phase 3)

### Track A — Representation Learning (Fixed Train/Test Partitions & Evaluators)
Compare on identical patient-grouped CV splits (PDAC CosMx 13 tumours) and consistent linear/XGBoost probes:
1. Raw normalized expression (panel genes)
2. PCA (50 PCs, fit on train fold only)
3. Existing `scGPT` zero-shot embeddings (`512-d`; already computed on Breast Xenium — note: existing Breast scGPT baseline had silhouette `0.1359` vs PCA `0.1476`, and GraphSAGE with scGPT failed the link-prediction gate: AUC `0.701` vs PCA `0.979`)
4. Existing GraphSAGE spatial-graph representations (evaluated **separately** as *spatially informed* vs expression-only embeddings!)
5. `Arc State SE-600M` embeddings (if ≥ 24 GB GPU approved)
6. `Arc Stack-Large` embeddings (if ≥ 24 GB GPU approved)

### Track B — Perturbation-Response Prediction (Whole-Transcriptome Only)
Evaluate **CellGemma**, **Arc State (`ST`)**, and **Arc Stack** (in-context mode) **only** on matched whole-transcriptome perturbation datasets (e.g., Tahoe-100M / Replogle subset) using shared metrics (Pearson/Spearman $\Delta$-expression, top-K DEG recovery, ligand/receptor gene accuracy). Do **not** conflate representation quality with perturbation-response accuracy or intercellular signaling proof.
