# CellGemma Compatibility Matrix

**Audit Date:** 2026-12-25  
**Model:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (Google DeepMind; based on Gemma 4 E4B)  
**Authoritative References:** [Hugging Face Model Card](https://huggingface.co/google/cellgemma-e4b), [Gemma AI Model Card Hub](https://gemma.ai/models/cellgemma/model-card/)  
**Panel Audit Output:** [`experiments/cellgemma/panel_compatibility_audit.json`](panel_compatibility_audit.json)

---

## 1. Model Specifications & Contract

| Dimension | Specification | Source |
|---|---|---|
| Base Architecture | Gemma 4 E4B (decoder-only LLM; 8B total params incl. Per-Layer Embeddings, 4.5B effective) | Model card |
| License | Apache 2.0 (open weights; research & commercial use permitted) | Hugging Face |
| Tokenizer / Vocabulary | 282,240 tokens total, extended with **19,881 dedicated human protein-coding gene tokens** (`+GENE` / `-GENE`) | Model card |
| Core Task | Perturbation-response prediction (small molecules, cytokines, CRISPR knockdowns) → ranked residual DEGs | Model card |
| Stage 1 Input Format | **Strict, non-conversational prompt:** fixed instruction preamble + perturbation metadata (SMILES/concentration or `kg_sentences.json`) + **top 1,000 positively expressed control genes** (descending) + **top 1,000 genes of `max(0, control_expr + mean_delta_global)`** | Model card / GitHub |
| Stage 2 Output Decoder | Dataset-specific MLP `ExpressionDecoder` mapping ranked `+GENE`/`-GENE` tokens + `mean_delta_global.json` → continuous post-perturbation expression & LFC | Model card |
| Pretraining / Fine-tuning | Pretrained on scRNA-seq (CZ CELLxGENE Discover, Human Cell Atlas, scBaseCount); fine-tuned on public perturbation screens (e.g., Tahoe-100M, K562 CRISPR) | Model card |
| VRAM Footprint (`bfloat16`) | ~14.4–16 GiB weights (inference fits on 16–48 GB VRAM GPU; e.g., RTX 4090 / A100) | Model card |
| Local GPU Compatibility | **INSUFFICIENT VRAM** on local RTX 5060 (8 GB total, ~6.2 GB free under desktop load) without aggressive quantization or cloud GPU | Measured via `nvidia-smi` |
| Inference Interfaces | Hugging Face `transformers`, vLLM, SGLang (OpenAI-compatible endpoint) | Model card |

---

## 2. Dataset Compatibility Evaluation (Zero Silent Imputation)

> **Policy:** Unmeasured genes are **never** silently zero-padded or imputed.

| Criterion | Breast Xenium 2-FOV (`xenium_breast_baseline.h5ad`) | PDAC CosMx U5-a (`mendeley_u5a_contract.h5ad`) | Verdict |
|---|---|---|---|
| Cells × Panel Genes | 7,163 × **280** | 8,000 × **960** | Targeted panels |
| Theoretical Vocab Coverage (`n_panel / 19,881`) | **1.41%** | **4.83%** | **Incompatible** with whole-transcriptome cell sentences |
| Prompt Slot Fillability (`min(n_panel, 1000) / 1,000`) | **28.0%** max | **96.0%** max | Breast cannot fill 1,000 slots |
| Detected Genes / Cell — Median (IQR) | **46** (31–59; min 6, max 112) | **247** (182–313; min 36, max 641) | **Severe sparsity** |
| Actual Prompt Slot Fill (`median_detected / 1,000`) | **4.6%** | **24.7%** | **Severe distribution shift** |
| `mean_delta_global.json` & `ExpressionDecoder` | **Unavailable** for Xenium Breast | **Unavailable** for CosMx PDAC | Stage 2 blocked |
| Target LR Axes Present | 8/8 (`CXCL12`, `CXCR4`, `CD274`, `PDCD1`, `CD86`, `CTLA4`, `PTN`, `SDC4`); `PDCD1` detected in 5/7,163 (0.07%) | 6/8 (`PTN`, `SDC4` missing) | Partial |

### Specific Compatibility Verdict

1. **Direct Xenium → CellGemma Inference: `INCOMPATIBLE / SCIENTIFICALLY INVALID`.**
   Feeding 46 detected genes (median) from a 280-gene targeted in situ panel into a model trained on whole-transcriptome scRNA-seq cell sentences of 1,000 ranked protein-coding genes creates extreme out-of-distribution shift and omits the required `mean_delta_global` baseline and dataset-specific `ExpressionDecoder`.
2. **Valid Integration Strategy (Phase 2, Stage 2/3 — Pending Compute Approval):**
   - **Experiment A (Feasibility):** Run `google/cellgemma-e4b` on a **compatible public whole-transcriptome perturbation dataset** (e.g., documented Tahoe-100M breast-cancer cell-line examples or Replogle K562 control/perturbation pairs with official `ExpressionDecoder`) on an approved ≥ 24 GB VRAM GPU (see [`docs/gpu_cost_plan.md`](../../docs/gpu_cost_plan.md)).
   - **Experiment B (Biological Relevance):** Check whether predicted residual DEGs include ligands/receptors from the curated panel (`CXCL12`, `CXCR4`, `CD274`, `PDCD1`, `CD86`, `CTLA4`, `PTN`, `SDC4`) and downstream pathway targets.
   - **Experiment C (Counterfactual CCC Link):** Propagate predicted ligand/receptor *relative fold-changes* ($\Delta L_s, \Delta R_r$) as **model-based counterfactual hypotheses** into the matched dyadic CCC scorer `S(i, j, L, R)` on the fixed Breast Xenium geometry, explicitly distinguishing *predicted expression shift* from *measured signaling*.

---

## 3. Conceptual Distinctions Enforced

- CellGemma predicts **intracellular transcriptional responses to perturbations**, **not** physical cell adjacency and **not** experimentally verified intercellular receptor activation.
- Absence of a gene from a targeted panel is **missingness (`NA`)**, never biological zero expression.
