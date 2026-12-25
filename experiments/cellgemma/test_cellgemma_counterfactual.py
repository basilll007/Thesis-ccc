"""CPU-only unit tests for CellGemma runner utilities and counterfactual CCC propagation.

No GPU, network access, or downloaded LLM weights required.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
import torch

THIS_DIR = Path(__file__).resolve().parent
MATCHED_DIR = THIS_DIR.parent / "matched_ccc_baseline"
sys.path.insert(0, str(THIS_DIR))
sys.path.insert(0, str(MATCHED_DIR))

import cellgemma_runner as cg  # noqa: E402
import counterfactual_ccc as cf  # noqa: E402
import dyadic_ccc as dc  # noqa: E402


def test_expression_decoder_positivity_invariant():
    """baseline + delta >= 0 even under large negative linear outputs."""
    dec = cg.ExpressionDecoder(input_dim=12, hidden_dims=[32, 32, 32]).eval()
    # Force final linear bias strongly negative to stress the ELU-like clamp
    with torch.no_grad():
        dec.mlp[-1].weight.zero_()
        dec.mlp[-1].bias.fill_(-50.0)
    feats = torch.zeros((4, 12), dtype=torch.float32)
    ctrl = torch.tensor([0.0, 0.01, 0.5, 5.0], dtype=torch.float32)
    with torch.no_grad():
        deltas = dec(feats, ctrl).squeeze(1)
    assert deltas.shape == (4,)
    assert torch.all(torch.isfinite(deltas))
    assert torch.all(ctrl + deltas >= 0.0)


def test_prompt_format_exact_contract():
    """Prompt contains verbatim PREAMBLE, labels in order, and Gemma 4 turn wrapper."""
    genes = ["G1", "G2", "G3", "G4"]
    ctrl = np.array([2.0, 0.0, 5.0, 1.0], dtype=np.float32)
    base = np.array([3.0, 4.0, 1.0, 0.0], dtype=np.float32)
    p = cg.build_prompt("Drug name: Test", genes, ctrl, base, top_k=1000)

    assert p.startswith(cg.PREAMBLE)
    idx_pert = p.index("Drug name: Test")
    idx_src = p.index("Source: G3 G1 G4\n")
    idx_mg = p.index("Mean Global prediction: G2 G1 G3\n")
    idx_tgt = p.index("Target: ")
    assert idx_pert < idx_src < idx_mg < idx_tgt

    wrapped = cg.format_chat_turn(p)
    assert wrapped.startswith("<bos><|turn>user\n")
    assert wrapped.endswith("<turn|>\n<|turn>model\n")


def test_parse_genes_dedup_case_oov():
    """parse_genes preserves order, deduplicates, uppercases, and drops OOV symbols."""
    g2i = {"CXCL12": 0, "CXCR4": 1, "CD274": 2, "MYC": 3}
    text = "+cxcl12 -MYC +OOV +CXCL12 -cd274 +CXCR4 -MYC junk -FAKE + - "
    up, down = cg.parse_genes(text, g2i)
    assert up == ["CXCL12", "CXCR4"]
    assert down == ["MYC", "CD274"]

    stats = cg.count_parse_stats(text, g2i)
    assert stats["n_up_valid_unique"] == 2
    assert stats["n_down_valid_unique"] == 2
    assert stats["n_duplicates_dropped"] == 2
    assert stats["valid_token_fraction"] == pytest.approx(6 / 8)


def test_reconstruct_nonnegative_and_zero_when_empty():
    """Empty parsed output leaves predicted_expr == baseline and residual == 0."""
    dec = cg.ExpressionDecoder(input_dim=12, hidden_dims=[16]).eval()
    genes = ["A", "B", "C"]
    ctrl = np.array([1.0, 0.0, 0.5], dtype=np.float32)
    base = np.array([1.2, 0.1, 0.4], dtype=np.float32)
    expr, lfc, res = cg.reconstruct("no valid genes", genes, ctrl, base, dec)
    assert np.allclose(expr, base)
    assert np.allclose(res, 0.0)
    assert np.allclose(lfc, base - ctrl)


def _synthetic_tissue(seed: int = 0):
    rng = np.random.default_rng(seed)
    n = 60
    xy = np.zeros((n, 2), dtype=np.float64)
    # Two clusters: left (sender+receiver niche) and right (isolated)
    xy[:30, 0] = rng.uniform(0, 40, 30)
    xy[:30, 1] = rng.uniform(0, 40, 30)
    xy[30:, 0] = rng.uniform(120, 160, 30)
    xy[30:, 1] = rng.uniform(0, 40, 30)
    labels_str = np.array(["fib"] * 15 + ["imm"] * 15 + ["fib"] * 15 + ["imm"] * 15)
    labels, types = dc.encode_labels(labels_str)
    genes = ["CXCL12", "CXCR4", "UNMEASURED_X"]
    X = rng.uniform(0.2, 1.5, size=(n, 3))
    rows, cols, dists = dc.build_radius_graph(xy, radius_um=25.0)
    return xy, labels_str, labels, types, genes, X, rows, cols, dists


def test_counterfactual_zero_shift_exact_identity():
    """Zero shift reproduces baseline M_exact, E, Q to < 1e-12."""
    xy, labels_str, labels, types, genes, X, rows, cols, dists = _synthetic_tissue()
    w = np.ones(len(labels_str), dtype=np.float64)
    X_cf, modified = cf.apply_counterfactual_shift(X, genes, {"CXCL12": 0.0}, w)
    assert modified == ["CXCL12"]
    assert np.array_equal(X_cf, X)

    df = cf.evaluate_counterfactual_ccc(
        X, X_cf, genes, [("CXCL12", "CXCR4")], xy, labels, types, rows, cols, dists,
        run_nulls=False,
    )
    assert np.allclose(df["delta_M_exact"], 0.0, atol=1e-12)
    assert np.allclose(df["delta_E"], 0.0, atol=1e-12)
    assert np.allclose(df["delta_Q"], 0.0, atol=1e-12, equal_nan=True)
    assert (df["evidence_status"] == cf.EVIDENCE_STATUS).all()


def test_counterfactual_unmeasured_gene_untouched():
    """Genes outside shift_dict remain bit-identical (zero silent imputation)."""
    _, labels_str, _, _, genes, X, _, _, _ = _synthetic_tissue()
    w = np.where(labels_str == "fib", 1.0, 0.0)
    X_cf, modified = cf.apply_counterfactual_shift(
        X, genes, {"CXCL12": 0.8, "NOT_IN_PANEL": 9.9}, w, mode="additive_bounded"
    )
    assert modified == ["CXCL12"]
    assert np.array_equal(X_cf[:, 2], X[:, 2])  # UNMEASURED_X untouched
    assert np.array_equal(X_cf[:, 1], X[:, 1])  # CXCR4 untouched
    assert np.all(X_cf[labels_str == "fib", 0] > X[labels_str == "fib", 0])
    assert np.array_equal(X_cf[labels_str == "imm", 0], X[labels_str == "imm", 0])


def test_uniform_multiplicative_scaling_leaves_Q_invariant():
    """Uniform positive multiplicative scaling of a ligand shifts M_exact and E equally, leaving Q invariant."""
    xy, labels_str, labels, types, genes, X, rows, cols, dists = _synthetic_tissue()
    # Build positive X in raw-like space where expm1(X) > 0, then apply uniform multiplicative shift to fib CXCL12
    X_pos = np.log1p(np.exp(X))
    w_fib = np.where(labels_str == "fib", 1.0, 0.0)
    delta = 0.7
    X_cf, _ = cf.apply_counterfactual_shift(
        X_pos, genes, {"CXCL12": delta}, w_fib, alpha=1.0, mode="multiplicative_clipped"
    )
    # Test invariance on raw-count scale (expm1) with product compatibility
    raw_base = np.expm1(X_pos)
    raw_cf = np.expm1(X_cf)
    df = cf.evaluate_counterfactual_ccc(
        raw_base, raw_cf, genes, [("CXCL12", "CXCR4")], xy, labels, types, rows, cols, dists,
        compatibility="product", run_nulls=False,
    )
    fib_rows = df[df["sender"] == "fib"]
    assert np.allclose(fib_rows["ratio_M_exact"], np.exp(delta), rtol=1e-10)
    assert np.allclose(fib_rows["ratio_E"], np.exp(delta), rtol=1e-10)
    assert np.allclose(fib_rows["ratio_Q"], 1.0, rtol=1e-10)


def test_paracrine_gated_increases_Q_over_uniform():
    """On a spatially localized niche, paracrine-gated upregulation increases Q relative to uniform."""
    rng = np.random.default_rng(7)
    # 20 fib cells in dense niche + 20 fib cells isolated far away; 20 imm receivers next to dense niche
    xy = np.vstack([
        rng.uniform(0, 15, (20, 2)),     # niche fib
        rng.uniform(200, 260, (20, 2)),  # distant fib (no nearby imm)
        rng.uniform(0, 15, (20, 2)),     # niche imm
    ])
    labels_str = np.array(["fib"] * 40 + ["imm"] * 20)
    labels, types = dc.encode_labels(labels_str)
    genes = ["CXCL12", "CXCR4"]
    X = np.full((60, 2), 0.5, dtype=np.float64)
    rows, cols, dists = dc.build_radius_graph(xy, radius_um=25.0)

    w_unif = np.where(labels_str == "fib", 1.0, 0.0)
    w_para = cf.compute_paracrine_exposure_weights(
        xy, labels_str, target_cell_types=["fib"], source_cell_types=["imm"], radius_um=25.0
    )
    X_unif, _ = cf.apply_counterfactual_shift(X, genes, {"CXCL12": 1.5}, w_unif, mode="additive_bounded")
    X_para, _ = cf.apply_counterfactual_shift(X, genes, {"CXCL12": 1.5}, w_para, mode="additive_bounded")

    df_unif = cf.evaluate_counterfactual_ccc(
        X, X_unif, genes, [("CXCL12", "CXCR4")], xy, labels, types, rows, cols, dists, run_nulls=False
    )
    df_para = cf.evaluate_counterfactual_ccc(
        X, X_para, genes, [("CXCL12", "CXCR4")], xy, labels, types, rows, cols, dists, run_nulls=False
    )
    q_unif = float(df_unif.query("sender=='fib' and receiver=='imm'")["Q_cf"].iloc[0])
    q_para = float(df_para.query("sender=='fib' and receiver=='imm'")["Q_cf"].iloc[0])
    assert q_para > q_unif * 1.2


def test_counterfactual_ccc_null_branch_columns():
    """Verify run_nulls=True returns within-tile ratio z/p/q columns without error."""
    xy, labels_str, labels, types, genes, X, rows, cols, dists = _synthetic_tissue()
    w = np.where(labels_str == "fib", 1.0, 0.0)
    X_cf, _ = cf.apply_counterfactual_shift(X, genes, {"CXCL12": 0.4}, w)
    df = cf.evaluate_counterfactual_ccc(
        X, X_cf, genes, [("CXCL12", "CXCR4")], xy, labels, types, rows, cols, dists,
        tile_size_um=50.0, n_perms=10, seed=42, run_nulls=True,
    )
    for col in ("z_wtt_Q_base", "p_wtt_Q_base", "q_bh_wtt_Q_base", "z_wtt_Q_cf", "p_wtt_Q_cf", "q_bh_wtt_Q_cf", "delta_z_wtt_Q"):
        assert col in df.columns
    assert np.any(np.isfinite(df["z_wtt_Q_cf"]))

