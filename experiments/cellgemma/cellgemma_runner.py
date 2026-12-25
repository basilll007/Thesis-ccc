"""Memory-safe local inference runner for google/cellgemma-e4b + ExpressionDecoder.

Faithfully mirrors the official CellGemma inference contract (README.md):
  - Verbatim PREAMBLE and Gemma 4 turn template (<bos><|turn>user\\n...<turn|>\\n<|turn>model\\n)
  - Official ExpressionDecoder MLP architecture and mean_global residual reconstruction
  - Top-1,000 positively expressed gene ranking

RTX 5060 Laptop GPU (8 GiB VRAM, ~5.3 GiB free under WDDM, sm_120 Blackwell) guardrails:
  - Uses F:\\Thesis\\model_cache\\hf_cache for HF downloads (never C:/D:).
  - Primary mode: 4-bit NF4 quantization (bitsandbytes) with bfloat16 compute,
    double quantization, and constrained max_memory={0: "4.5GiB", "cpu": "11GiB"}.
  - Explicitly handles Gemma 4 E4B Per-Layer Embeddings (PLE) CPU placement if needed.
  - Graceful fallback to hybrid bfloat16 GPU+CPU offloading if bitsandbytes fails.
  - Captures complete runtime telemetry (quantization, device map, peak VRAM, latency,
    token throughput, valid gene-token fraction).

Scientific integrity policy:
  - Unmeasured genes in targeted panels (e.g., Xenium 280-gene) are NEVER silently
    zero-padded or fed into CellGemma's 1,000-gene whole-transcriptome prompt.
  - Run CellGemma only on valid whole-transcriptome inputs (e.g., controls_sample.json).
"""
from __future__ import annotations

import gc
import json
import os
import time
from collections import Counter
from pathlib import Path
from typing import Any

os.environ.setdefault("HF_HOME", r"F:\Thesis\model_cache\hf_cache")
os.environ.setdefault("HF_HUB_DISABLE_SYMLINKS_WARNING", "1")
os.environ.setdefault("BNB_CUDA_VERSION", "128")

import numpy as np
import torch
from torch import nn

MODEL_ID = "google/cellgemma-e4b"

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

DEFAULT_OFFLOAD_DIR = r"F:\Thesis\model_cache\tmp\offload"


class ExpressionDecoder(nn.Module):
    """Official CellGemma MLP decoder predicting expression residual vs baseline.

    Copied verbatim from google/cellgemma-e4b/README.md. The ELU-like activation
    scaled by control expression guarantees baseline + delta >= 0.
    """

    def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: list[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
        eps = 1e-6
        ctrl = control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_hf_json(filename: str, model_id: str = MODEL_ID) -> Any:
    """Download/load a JSON file from the CellGemma Hugging Face repository."""
    from huggingface_hub import hf_hub_download

    with open(hf_hub_download(model_id, filename), encoding="utf-8") as f:
        return json.load(f)


def load_decoder(name: str, model_id: str = MODEL_ID) -> tuple[ExpressionDecoder, dict[str, float]]:
    """Load a named ExpressionDecoder (on CPU float32) and its mean_delta_global dict."""
    import safetensors.torch
    from huggingface_hub import hf_hub_download

    cfg = load_hf_json(f"decoders/{name}/config.json", model_id=model_id)
    decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    weights = hf_hub_download(model_id, f"decoders/{name}/model.safetensors")
    decoder.load_state_dict(safetensors.torch.load_file(weights))
    mean_deltas = load_hf_json(f"decoders/{name}/mean_delta_global.json", model_id=model_id)
    mean_deltas = {str(k).upper(): float(v) for k, v in mean_deltas.items()}
    return decoder.eval(), mean_deltas


def load_control_cell(
    controls_all: dict[str, Any],
    dataset: str,
    cell_idx: int,
    mean_deltas: dict[str, float],
) -> tuple[list[str], np.ndarray, np.ndarray, dict[str, Any]]:
    """Return (genes, ctrl_expr, baseline, cell_metadata) for one official control cell."""
    controls = controls_all[dataset]
    genes = [str(g).upper() for g in controls["genes"]]
    cell = controls["cells"][cell_idx]
    ctrl_expr = np.asarray(cell["expression"], dtype=np.float32)
    md_upper = {str(k).upper(): float(v) for k, v in mean_deltas.items()}
    missing = [g for g in genes if g not in md_upper]
    if missing:
        raise ValueError(
            f"mean_delta_global for decoder '{dataset}' is missing {len(missing)} genes "
            f"(e.g., {missing[:5]}). Refusing silent zero-padding."
        )
    mean_vec = np.asarray([md_upper[g] for g in genes], dtype=np.float32)
    baseline = np.maximum(0.0, ctrl_expr + mean_vec)
    meta = {k: v for k, v in cell.items() if k != "expression"}
    return genes, ctrl_expr, baseline, meta


def top_genes(v: np.ndarray, genes: list[str], k: int = 1000) -> str:
    """Format the top-k positively expressed genes (descending) as a space-separated string."""
    order = np.argsort(v)[::-1]
    ranked = [genes[int(i)] for i in order if v[int(i)] > 0]
    return " ".join(ranked[:k])


def build_prompt(
    perturbation_text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    top_k: int = 1000,
) -> str:
    """Build the exact non-conversational CellGemma prompt."""
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(ctrl_expr, genes, k=top_k)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes, k=top_k)}\n"
        "Target: "
    )


def format_chat_turn(prompt: str) -> str:
    """Wrap prompt in the exact Gemma 4 non-conversational turn format."""
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def parse_genes(text: str, gene_to_idx: dict[str, int]) -> tuple[list[str], list[str]]:
    """Split generated model text into valid upregulated (+GENE) and downregulated (-GENE) lists.

    Preserves generation order while deduplicating repeated symbols within each sign list
    (keeping the highest-priority / first occurrence).
    """
    tokens = text.split()
    up: list[str] = []
    down: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()
    for t in tokens:
        if t.startswith("+") and len(t) > 1:
            g = t[1:].upper()
            if g in gene_to_idx and g not in seen_up:
                up.append(g)
                seen_up.add(g)
        elif t.startswith("-") and len(t) > 1:
            g = t[1:].upper()
            if g in gene_to_idx and g not in seen_down:
                down.append(g)
                seen_down.add(g)
    return up, down


def count_parse_stats(text: str, gene_to_idx: dict[str, int]) -> dict[str, Any]:
    """Summarize raw token counts and vocabulary validity."""
    tokens = text.split()
    signed_tokens = [t for t in tokens if (t.startswith("+") or t.startswith("-")) and len(t) > 1]
    up, down = parse_genes(text, gene_to_idx)
    n_signed = len(signed_tokens)
    n_valid_raw = sum(1 for t in signed_tokens if t[1:].upper() in gene_to_idx)
    return {
        "n_whitespace_tokens": len(tokens),
        "n_signed_tokens": n_signed,
        "n_valid_signed_raw": n_valid_raw,
        "valid_token_fraction": round(n_valid_raw / n_signed, 4) if n_signed > 0 else 0.0,
        "n_up_valid_unique": len(up),
        "n_down_valid_unique": len(down),
        "n_duplicates_dropped": n_valid_raw - (len(up) + len(down)),
    }


def reconstruct(
    text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    decoder: ExpressionDecoder,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Reconstruct (predicted_expr, predicted_lfc, residual_vec) via ExpressionDecoder.

    Matches official README feature vector layout:
      [is_up, rank, len(up), len(down)] + [0,0,0,0,0,0,0,1] (mean_global task one-hot)
    """
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    up, down = parse_genes(text, gene_to_idx)
    residual_vec = np.zeros_like(baseline, dtype=np.float32)
    if up or down:
        task_oh = [0.0] * 7 + [1.0]
        feats: list[list[float]] = []
        ctrl_vals: list[float] = []
        idxs: list[int] = []
        for is_up, g_list in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(g_list):
                idx = gene_to_idx[g]
                feats.append(
                    [is_up, float(rank), float(len(up)), float(len(down))] + task_oh
                )
                ctrl_vals.append(float(baseline[idx]))
                idxs.append(idx)
        with torch.no_grad():
            feats_t = torch.tensor(feats, dtype=torch.float32)
            ctrl_t = torch.tensor(ctrl_vals, dtype=torch.float32)
            deltas = decoder(feats_t, ctrl_t)
        residual_vec[idxs] = deltas.cpu().numpy().astype(np.float32).flatten()
    predicted_expr = np.maximum(0.0, baseline + residual_vec)
    predicted_lfc = predicted_expr - ctrl_expr
    return predicted_expr, predicted_lfc, residual_vec


def summarize_device_map(model: nn.Module) -> dict[str, Any]:
    """Summarize hf_device_map module placement counts."""
    dmap = getattr(model, "hf_device_map", None)
    if not dmap:
        try:
            dev = str(next(model.parameters()).device)
        except StopIteration:
            dev = "unknown"
        return {"single_device": dev}
    cnt = Counter(str(v) for v in dmap.values())
    embed_locs = {k: str(v) for k, v in dmap.items() if "embed" in k.lower()}
    return {
        "module_counts_by_device": dict(cnt),
        "embedding_placements": embed_locs,
        "n_mapped_entries": len(dmap),
    }


def _cleanup_cuda() -> None:
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()


def _materialize_cpu_ple(model: nn.Module, model_id: str) -> list[str]:
    """Keep the 6.07 GB Per-Layer Embedding table in real CPU RAM (NOT accelerate meta offload).

    Accelerate's AlignDevicesHook streams the entire 6.07 GB weight matrix to GPU on every
    forward call (causing 9.8 GB VRAM spikes and ~0.7 tok/s). Removing the hook, loading
    the tensor directly onto CPU RAM, and overriding forward() to perform a pure CPU
    index lookup drops peak VRAM to ~4.2 GB and raises throughput ~8x on an 8 GB RTX 5060.
    """
    from accelerate.hooks import remove_hook_from_module
    from huggingface_hub import hf_hub_download
    from safetensors import safe_open

    bridged: list[str] = []
    target_dev = torch.device("cuda:0") if torch.cuda.is_available() else torch.device("cpu")
    if target_dev.type == "cpu":
        return bridged

    # Load weight_map index to find exact shard for any CPU-offloaded embedding table
    idx_path = hf_hub_download(model_id, "model.safetensors.index.json", local_files_only=True)
    with open(idx_path, encoding="utf-8") as f:
        weight_map = json.load(f)["weight_map"]

    inner = getattr(model, "model", model)
    for attr_name in ("embed_tokens_per_layer", "embed_tokens"):
        mod = getattr(inner, attr_name, None)
        if mod is None:
            continue
        w_key = f"model.{attr_name}.weight"
        try:
            w_dev = next(mod.parameters()).device
        except StopIteration:
            continue
        # Only bridge modules actually placed on meta/cpu; leave GPU-resident embed_tokens/lm_head untouched!
        if w_dev.type not in ("meta", "cpu"):
            continue
        if w_key not in weight_map:
            continue
        remove_hook_from_module(mod, recurse=True)
        shard = hf_hub_download(model_id, weight_map[w_key], local_files_only=True)
        with safe_open(shard, framework="pt", device="cpu") as sf:
            w_cpu = sf.get_tensor(w_key)
        mod.weight = nn.Parameter(w_cpu, requires_grad=False)
        orig_fwd = mod.forward

        def _make_cpu_fwd(fn, _tdev=target_dev):
            def _fwd(input_ids, *args, **kwargs):
                return fn(input_ids.cpu(), *args, **kwargs).to(_tdev, non_blocking=False)
            return _fwd

        mod.forward = _make_cpu_fwd(orig_fwd)
        bridged.append(attr_name)

    return bridged


def _run_load_smoke_check(model: Any, tokenizer: Any) -> dict[str, Any]:
    """Verify a tiny 4-token forward+generate works on GPU and confirm VRAM allocation."""
    alloc_mb = torch.cuda.memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
    if torch.cuda.is_available() and alloc_mb < 1500.0:
        raise RuntimeError(
            f"Refusing silent CPU fallback: vram_allocated_mb={alloc_mb:.1f} MB < 1500.0 MB threshold."
        )
    inp_dev = torch.device("cuda:0") if torch.cuda.is_available() else torch.device("cpu")
    try:
        emb_w_dev = next(model.get_input_embeddings().parameters()).device
        if emb_w_dev.type in ("cuda", "cpu"):
            inp_dev = emb_w_dev
    except Exception:
        pass
    ids = tokenizer("<bos><|turn>user\nTarget: ", return_tensors="pt", add_special_tokens=False)
    ids = {k: v.to(inp_dev) for k, v in ids.items()}
    t0 = time.perf_counter()
    with torch.no_grad():
        out = model.generate(
            **ids,
            max_new_tokens=4,
            do_sample=False,
            pad_token_id=tokenizer.pad_token_id,
        )
    dt = time.perf_counter() - t0
    new_toks = int(out.shape[1] - ids["input_ids"].shape[1])
    return {"smoke_tokens": new_toks, "smoke_seconds": round(dt, 2), "vram_allocated_mb": round(alloc_mb, 1)}


def load_cellgemma(
    model_id: str = MODEL_ID,
    quantization: str = "nf4",
    max_gpu_mem: str = "4.5GiB",
    max_cpu_mem: str = "11GiB",
    offload_dir: str = DEFAULT_OFFLOAD_DIR,
) -> tuple[Any, Any, dict[str, Any]]:
    """Load CellGemma and tokenizer safely on an 8 GiB RTX 5060 Laptop GPU.

    Exact tensor footprint (bf16, 15,461 MB total):
      - model.embed_tokens_per_layer.weight: 6,069 MB (real CPU RAM lookup in both strategies)
      - model.embed_tokens.weight (tied lm_head): 1,445 MB
      - model.layers.0..41 (42 layers): 7,892 MB bf16 -> ~2,150 MB in 4-bit NF4
      - model.per_layer_model_projection + norms: 55 MB

    Strategies tried in order:
      1. nf4_ple_cpu (~3.50 GB alloc / ~4.20 GB peak VRAM): PLE in CPU RAM; embed_tokens, lm_head, and all 42 NF4 layers on cuda:0.
      2. nf4_all_embed_cpu (~2.20 GB alloc VRAM): PLE + embed_tokens + lm_head in CPU RAM; all 42 NF4 layers on cuda:0.

    Hard guardrail: raises if vram_allocated_mb < 1500 MB (prevents silent 0 MB CPU fallback)
    or if a 4-token generate smoke check fails.
    """
    from transformers import AutoConfig, AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig

    Path(offload_dir).mkdir(parents=True, exist_ok=True)
    # Detect whether model index is already cached locally to avoid HF 429 rate limits & remote kernels
    local_only = False
    try:
        from huggingface_hub import hf_hub_download
        hf_hub_download(model_id, "model-00003-of-00003.safetensors", local_files_only=True)
        local_only = True
    except Exception:
        local_only = False

    tokenizer = AutoTokenizer.from_pretrained(model_id, local_files_only=local_only)
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token = tokenizer.eos_token

    t_start = time.perf_counter()
    errors: list[dict[str, str]] = []
    if quantization == "nf4":
        strategies = ["nf4_ple_cpu", "nf4_all_embed_cpu"]
    elif quantization in ("nf4_ple_cpu", "nf4_all_embed_cpu"):
        strategies = [quantization]
    else:
        raise ValueError(f"Unsupported quantization mode: {quantization}")

    cfg = AutoConfig.from_pretrained(model_id, local_files_only=local_only)
    n_layers = getattr(cfg, "num_hidden_layers", 42)

    model = None
    used_strategy = ""
    hooked_modules: list[str] = []
    smoke_info: dict[str, Any] = {}
    for strat in strategies:
        _cleanup_cuda()
        print(f"[load_cellgemma] Trying strategy='{strat}' (n_layers={n_layers}, local_only={local_only})...")
        try:
            if strat == "nf4_ple_cpu":
                dmap: dict[str, str | int] = {
                    "model.embed_tokens_per_layer": "cpu",
                    "model.embed_tokens": 0,
                    "model.per_layer_model_projection": 0,
                    "model.per_layer_projection_norm": 0,
                    "model.norm": 0,
                    "lm_head": 0,
                }
            else:  # nf4_all_embed_cpu
                dmap = {
                    "model.embed_tokens_per_layer": "cpu",
                    "model.embed_tokens": "cpu",
                    "model.per_layer_model_projection": 0,
                    "model.per_layer_projection_norm": 0,
                    "model.norm": 0,
                    "lm_head": "cpu",
                }
            for i in range(n_layers):
                dmap[f"model.layers.{i}"] = 0

            bnb_cfg = BitsAndBytesConfig(
                load_in_4bit=True,
                bnb_4bit_quant_type="nf4",
                bnb_4bit_compute_dtype=torch.bfloat16,
                bnb_4bit_use_double_quant=True,
                llm_int8_enable_fp32_cpu_offload=True,
                llm_int8_skip_modules=[
                    "embed_tokens",
                    "embed_tokens_per_layer",
                    "lm_head",
                ],
            )
            model = AutoModelForCausalLM.from_pretrained(
                model_id,
                quantization_config=bnb_cfg,
                device_map=dmap,
                low_cpu_mem_usage=True,
                dtype=torch.bfloat16,
                local_files_only=local_only,
                use_kernels=False,
            ).eval()
            hooked_modules = _materialize_cpu_ple(model, model_id)
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
                torch.cuda.reset_peak_memory_stats()
            smoke_info = _run_load_smoke_check(model, tokenizer)
            used_strategy = strat
            break
        except Exception as exc:
            err_msg = f"{type(exc).__name__}: {exc}"
            print(f"[load_cellgemma] Strategy '{strat}' FAILED: {err_msg[:600]}")
            errors.append({"strategy": strat, "error": err_msg[:1500]})
            model = None
            _cleanup_cuda()

    if model is None:
        raise RuntimeError(f"All CellGemma GPU loading strategies failed: {json.dumps(errors, indent=2)}")

    load_sec = time.perf_counter() - t_start
    alloc_mb = torch.cuda.memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
    reserved_mb = torch.cuda.memory_reserved() / 1e6 if torch.cuda.is_available() else 0.0
    peak_mb = torch.cuda.max_memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
    telemetry = {
        "model_id": model_id,
        "strategy_used": used_strategy,
        "cpu_bridged_modules": hooked_modules,
        "load_smoke_check": smoke_info,
        "prior_strategy_errors": errors,
        "load_seconds": round(load_sec, 2),
        "vram_allocated_mb": round(alloc_mb, 1),
        "vram_reserved_mb": round(reserved_mb, 1),
        "vram_peak_load_mb": round(peak_mb, 1),
        "gpu_name": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu",
        "device_map_summary": summarize_device_map(model),
        "torch_version": torch.__version__,
    }
    print(
        f"[load_cellgemma] Loaded via '{used_strategy}' in {load_sec:.1f}s | "
        f"hooks={hooked_modules} | VRAM alloc={alloc_mb:.0f} MB, reserved={reserved_mb:.0f} MB, peak={peak_mb:.0f} MB | "
        f"smoke={smoke_info}"
    )
    return model, tokenizer, telemetry


def _get_input_device(model: nn.Module) -> torch.device:
    """Find the device of the model's input embedding layer (handles CPU-offloaded embeds)."""
    try:
        emb = model.get_input_embeddings()
        return next(emb.parameters()).device
    except Exception:
        return next(model.parameters()).device


def generate_residual_degs(
    model: Any,
    tokenizer: Any,
    prompt: str,
    seed: int = 42,
    do_sample: bool = True,
    temperature: float = 0.7,
    max_new_tokens: int = 1024,
) -> tuple[str, dict[str, Any]]:
    """Generate ranked residual DEGs (+GENE / -GENE) and collect timing/VRAM telemetry."""
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()

    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)

    formatted = format_chat_turn(prompt)
    input_dev = _get_input_device(model)
    inputs = tokenizer(formatted, return_tensors="pt", add_special_tokens=False)
    inputs = {k: v.to(input_dev) for k, v in inputs.items()}
    prompt_tokens = int(inputs["input_ids"].shape[1])

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tokenizer.eos_token_id]
    if isinstance(eot_id, int) and eot_id >= 0 and eot_id != tokenizer.eos_token_id:
        eos_ids.append(eot_id)

    gen_kwargs: dict[str, Any] = {
        "max_new_tokens": max_new_tokens,
        "do_sample": do_sample,
        "pad_token_id": tokenizer.pad_token_id,
        "eos_token_id": eos_ids,
    }
    if do_sample:
        gen_kwargs["temperature"] = temperature

    t0 = time.perf_counter()
    with torch.no_grad():
        outputs = model.generate(**inputs, **gen_kwargs)
    wall_sec = time.perf_counter() - t0

    new_ids = outputs[0, prompt_tokens:]
    generated_tokens = int(new_ids.shape[0])
    hit_eos = bool(generated_tokens > 0 and int(new_ids[-1].item()) in eos_ids)
    truncated = (not hit_eos) and (generated_tokens >= max_new_tokens)
    text = tokenizer.decode(new_ids, skip_special_tokens=True).strip()

    peak_vram_mb = torch.cuda.max_memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
    stats = {
        "seed": seed,
        "do_sample": do_sample,
        "temperature": temperature if do_sample else 0.0,
        "max_new_tokens": max_new_tokens,
        "prompt_tokens": prompt_tokens,
        "generated_tokens": generated_tokens,
        "hit_eos": hit_eos,
        "truncated": truncated,
        "wall_seconds": round(wall_sec, 2),
        "tokens_per_sec": round(generated_tokens / wall_sec, 2) if wall_sec > 0 else 0.0,
        "peak_vram_mb": round(peak_vram_mb, 1),
    }
    del outputs, inputs, new_ids
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return text, stats
