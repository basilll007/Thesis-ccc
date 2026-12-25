# GPU & Cloud Compute Cost Plan

**Date:** 2026-12-25  
**Policy:** No paid cloud instance or chargeable job may be launched without **explicit user approval**.

---

## 1. Audited Local Hardware

| Resource | Measured Value | Notes |
|---|---|---|
| CPU | AMD Ryzen 9 8940HX (16 cores / 32 threads) | Fast CPU baseline & sparse null sweeps |
| System RAM | 31.1 GB total (~12.7 GB free) | Sufficient for Breast Xenium & PDAC crops; tight for multi-slide dense matrices |
| GPU | NVIDIA GeForce RTX 5060 Laptop GPU | **8,151 MiB VRAM** (~6,339 MiB free under desktop load) |
| CUDA / PyTorch | PyTorch `2.11.0+cu128` (`thesis-model`) | CUDA operational |
| Disk (`F:`) | 301.3 GB free | Adequate for caches & single perturbation dataset |

---

## 2. Staged Execution Strategy

| Stage | Description | Target Hardware | Estimated Time | Estimated Cost | Approval Needed? |
|---|---|---|---|---|---|
| **Stage 1 (Done in Cycle 1)** | Repository audit, reproduction check, matched dyadic CCC math/tests, sensitivity sweeps, panel overlap audit | Local CPU | ~2 min | \$0.00 | No |
| **Stage 2A (Optional Local Smoke Test)** | Install `arc-state` in isolated env; test `SE-600M` embedding inference on 256-cell micro-batch (fp16/bf16, check VRAM < 6 GB) | Local RTX 5060 (8 GB) | 0.5 h | \$0.00 | No (optional) |
| **Stage 2B (CellGemma Inference Smoke Test)** | Run `google/cellgemma-e4b` (`bfloat16`, ~15–16 GB VRAM) + official `ExpressionDecoder` on documented public perturbation example (Tahoe-100M breast cell line / K562) | **Cloud 1× RTX 4090 (24 GB)** or **A100 (40/80 GB)** | 1–2 GPU-hours | **~\$0.70–\$3.00** (on-demand ~\$0.35–\$1.50/hr) | **Yes — required** |
| **Stage 3 (Controlled Foundation-Model Benchmark)** | Extract `Arc State SE-600M` + `Arc Stack-Large` embeddings on PDAC CosMx (16 sections) & Breast Xenium; run CellGemma + State ST + Stack perturbation benchmark on shared Tahoe-100M breast subset | **Cloud 1× A100-40GB/80GB** (or L40S-48GB) | 4–8 GPU-hours | **~\$4.00–\$16.00** | **Yes — required** |
| **Stage 4 (Full Benchmark & External Validation)** | Only execute if Stage 2B/3 pass predefined gates (foundation model improves held-out prediction beyond PCA/XGBoost by meaningful CI-bounded margin) | Cloud 1× A100-80GB | TBD after Stage 3 | TBD after Stage 3 | **Yes — required** |

---

## 3. Lower-Cost Alternatives Evaluated

1. **Free-tier Google Colab / Kaggle (T4 16 GB or L4 24 GB):**
   - `Arc State SE-600M` (~700M params) and `Arc Stack-Large` (~217M params) run comfortably on a free/low-cost T4/L4.
   - `google/cellgemma-e4b` (`bfloat16` ~15–16 GB weights) is borderline/OOM on T4 16 GB (needs KV cache + activations) → **requires ≥ 24 GB VRAM (L4/RTX 4090/A100)** or verified 4-bit/8-bit quantization (unvalidated for gene-token accuracy).
2. **Quantization check:** Only test INT8/INT4 CellGemma after benchmarking exact `bfloat16` output fidelity on reference examples; do not treat quantized outputs as equivalent without verification.
3. **Avoid fine-tuning:** Zero-shot inference and matched perturbation evaluation answer H2/H3 at <1% of fine-tuning cost.

---

## 4. Approval Request Summary (Not Executed)

Before allocating any paid cloud GPU:
- **Recommended first paid run:** Stage 2B — 1× RTX 4090 (24 GB) or L40S (48 GB), ~2 GPU-hours, **est. \$0.80–\$2.50**, to run CellGemma Experiment A/B/C on a valid whole-transcriptome breast-cancer perturbation subset (Tahoe-100M) with official `ExpressionDecoder`.
- **Fallback if budget is \$0:** Proceed with CPU/local-GPU `Arc State`/`Stack` compatibility check, external spatial validation on public multi-patient breast Xenium/CosMx datasets, and `CellPhoneDB`/`CellChat`/`LIANA+`/`COMMOT` matched-resource benchmarking.
