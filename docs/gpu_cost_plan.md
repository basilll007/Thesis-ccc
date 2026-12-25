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
| **Stage 2B (DONE locally in Cycle 3!)** | Ran `google/cellgemma-e4b` (**4-bit NF4 + CPU PLE lookup**, `nf4_ple_cpu`) + official `ExpressionDecoder` on `tahoe`/`k562` `controls_sample.json` (Exp A smoke/determinism + Exp B 7×3=21 runs + Exp C counterfactual CCC) | **Local RTX 5060 Laptop (8 GB)** (`4.20–4.34 GB` peak VRAM, `7.27–7.64 tok/s`) | ~40 min wall (incl. 12 min download) | **\$0.00** | No (completed locally) |
| **Stage 3 (Controlled Foundation-Model Benchmark)** | Extract `Arc State SE-600M` + `Arc Stack-Large` embeddings on PDAC CosMx (16 sections) & Breast Xenium; run CellGemma + State ST + Stack perturbation benchmark on shared Tahoe-100M breast subset | **Cloud 1× A100-40GB/80GB** (or L40S-48GB) | 4–8 GPU-hours | **~\$4.00–\$16.00** | **Yes — required** |
| **Stage 4 (Full Benchmark & External Validation)** | Only execute if Stage 2B/3 pass predefined gates (foundation model improves held-out prediction beyond PCA/XGBoost by meaningful CI-bounded margin) | Cloud 1× A100-80GB | TBD after Stage 3 | TBD after Stage 3 | **Yes — required** |

---

## 3. Lower-Cost Alternatives Evaluated

1. **Free-tier Google Colab / Kaggle (T4 16 GB or L4 24 GB):**
   - `Arc State SE-600M` (~700M params) and `Arc Stack-Large` (~217M params) run comfortably on a free/low-cost T4/L4.
   - `google/cellgemma-e4b` (`bfloat16` ~15–16 GB weights) is borderline/OOM on T4 16 GB (needs KV cache + activations) → **requires ≥ 24 GB VRAM (L4/RTX 4090/A100)** or verified 4-bit/8-bit quantization (unvalidated for gene-token accuracy).
2. **Quantization caveat (Cycle 3 update):** Local 4-bit NF4 (`nf4_ple_cpu`) achieved 100.0% valid HGNC tokens, bit-exact greedy determinism, and biologically coherent `K562 MYC` KD signatures at \$0.00 cloud cost (`4.20–4.34 GB` peak VRAM). However, exact numeric parity vs unquantized `bfloat16` (and full `max_new_tokens=2048–8192` vs 512) has **not** yet been benchmarked on a ≥ 24 GB GPU; keep that as an explicit optional validation before claiming quantitative LFC equivalence.
3. **Avoid fine-tuning:** Zero-shot inference and matched perturbation evaluation answer H2/H3 at <1% of fine-tuning cost.

---

## 4. Next Compute Decision (No Paid Jobs Launched)

- **Stage 2B is COMPLETE locally (\$0.00).** The next highest-value \$0.00 GPU step is **Stage 2A**: run `Arc State SE-600M` (~700M params) and `Arc Stack-Large` (~217M params) locally on the RTX 5060 (both ungated and fit comfortably in fp16/bf16 inside 8 GB VRAM) to evaluate H2 on identical patient-grouped CV splits.
- **Optional future paid check (only if needed for final PLOS revision):** 1× RTX 4090 / L40S (~1 GPU-hour, **est. \$0.40–\$1.50**) to verify 4-bit NF4 vs unquantized `bfloat16` CellGemma fidelity at `max_new_tokens=2048`.
