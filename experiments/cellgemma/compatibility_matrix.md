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
| Local GPU Compatibility | **OPERATIONAL via 4-bit NF4 + CPU PLE lookup (`nf4_ple_cpu`)** on local RTX 5060 Laptop GPU (8,151 MiB VRAM, `sm_120`, CUDA 12.8): **19.2 s load, 4.20–4.34 GB peak VRAM, 7.27–7.64 tok/s, 100.0% valid HGNC tokens** across all 21 Experiment B runs | Measured (`exp_a_smoke_summary.json`, `exp_b_perturbation_runs.json`) |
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

---

## 4. Cycle 3 Verified Local RTX 5060 Results (Experiments A, B, C)

- **Tensor-level placement discovery:** `google/cellgemma-e4b` (`15,461 MB` bf16) comprises `model.embed_tokens_per_layer.weight` (`6,069 MB`), tied `model.embed_tokens.weight`/`lm_head` (`1,445 MB`), and 42 transformer layers (`7,892 MB` bf16 → `~2,150 MB` 4-bit NF4). Keeping the 6.07 GB PLE lookup table in real CPU RAM (`_materialize_cpu_ple()`, pure CPU index lookup — avoiding `accelerate`'s per-token PCIe streaming hook) while running `embed_tokens`/`lm_head` and all 42 NF4 layers on `cuda:0` yields **19.2 s load, 4.20–4.34 GB peak VRAM, 7.27–7.64 tok/s**.
- **Official `controls_sample.json` contents:** Ships only **2** control datasets: `tahoe` (100 cells, 19,720 genes, `273/280 = 97.5%` Breast Xenium overlap, `8/8` target LR genes; no explicit cell-line name field) and `k562` (100 cells, 18,238 genes, `259/280 = 92.5%` overlap, `7/8` LR genes — `PDCD1` absent). Does **not** ship `parse` or `tisch` cytokine/TME control profiles. `kg_sentences.json` includes all 19,881 entries.
- **Experiment A (Smoke & Reproducibility):** `256/256 (100.0%)` valid HGNC tokens on both Panobinostat (`tahoe` cell 0) and `MYC` KD (`k562` cell 0); greedy determinism `exact_text = True`, `max_abs_lfc_diff = 0.0`; stochastic seeds 42 vs 43 (`temp=0.7`) `lfc_pearson_r = 0.8817`, `jaccard_up@50 = 0.429`, `jaccard_dn@50 = 0.613`. `K562 MYC` KD recovers canonical MYC target downregulation (`C1QBP -0.68`, `PAICS -0.68`, `NOLC1 -0.68`, `SRM -0.65`, `PHB1 -0.59`, `HSPD1 -0.53`, `NCL -0.53`, `VIM -0.47`, `MYC -0.1382` mean-global) and erythroid differentiation upregulation (`TXNIP +0.42`, `BTG1 +0.35`, `ALAS2 +0.33`, `HBZ +0.32`, `GYPB +0.31`).
- **Experiment B (7 Perturbations × 3 Seeds × 512 Tokens = 21 Runs):** `100.0%` valid HGNC tokens on all 21/21 runs. **70** `(perturbation, Breast Xenium panel gene)` pairs entered the top-256 residual DEG list (e.g., Panobinostat `MDM2 -0.381` 3/3, `KRT7 -0.178` 3/3, `CENPF +0.116` 3/3, `MKI67 +0.094` 3/3, `TOP2A +0.081` 3/3, **`SDC4 +0.073` 2/3**; Trametinib `SRPK1 -0.170` 3/3, `MAP3K8 +0.078` 3/3; K562 `MYC` KD `EIF4EBP1 -0.273` 2/3, `HMGA1 -0.216` 3/3; K562 `CXCR4` KD `KRT8 +0.249` 3/3, 17 panel hits). **Honest negative finding:** 7/8 target LR genes (`CXCL12`, `CXCR4`, `CD274`, `PDCD1`, `CD86`, `CTLA4`, `PTN`) showed zero residual DEG entry within 512 tokens (dataset mean-global delta only), and zero-shot `IFNG`/`TGFB1` on `tahoe` cell 80 did not recover canonical `CD274`/`CXCL9`/`CXCL10`/`FN1` responses.
- **Experiment C (Counterfactual CCC + AAAI Evidence Gate):** **2,240** rows + **84** E1–E4 ledger comparisons (all explicitly tagged `MODEL_BASED_COUNTERFACTUAL_HYPOTHESIS`). **0/84** AAAI evidence-ceiling changes (`λ_base = λ_cf = 1` under conservative `e3_status="fail"`). Panobinostat `PTN→SDC4 (epi→epi)` shifted `M_exact` by **`+0.1396` (+3.22%)** while leaving `Q` nearly unchanged (`1.0534 → 1.0517`, `ΔQ = -0.0016`, `Δz_wtt100 = +0.0069`). **Sparse-gene artifact exposed:** `CD274→PDCD1` (`PDCD1` detected in 5/7,163 = 0.07% cells) showed `ΔQ = +0.221` / `Δz_wtt100 = +2.85` from a `ΔM_exact ≈ 1e-6` mean-global additive shift — motivating strict detection-rate gating before propagating counterfactual shifts.
- **Caveats:** (1) 4-bit NF4 weights are not yet benchmarked against unquantized `bfloat16`; (2) `max_new_tokens=512` truncated 20/21 runs (only `k562_cxcr4_kd` seed 43 hit EOS at 421 tokens); (3) direct Xenium 280-gene input remains **strictly incompatible**.
