"""Mathematically consistent dyadic cell-cell communication (CCC) framework.

Defines a single dyadic ligand-receptor compatibility function S(i, j, L, R)
applied identically to:
  - M_exact: non-spatial matched dyadic baseline over all ordered distinct pairs
    {(i, j) : type(i) = s, type(j) = r, i != j}.
  - E: spatially restricted dyadic score over directed edges (i -> j) in G
    with type(i) = s, type(j) = r (self-loops excluded).
  - E_w: distance-weighted dyadic score over G with kernel weights w(d_ij).

For comparison with historical results, also computes:
  - M_legacy = mean_s(u) * mean_r(v), which includes i == j self-loops when s == r.
  - C = (mean_s(L) + mean_r(R)) / 2, Squidpy/CellPhoneDB-style additive score.

Separates four randomized controls:
  1. global_label: permute cell-type labels globally across all cells
     (tests joint expression compatibility + spatial structure).
  2. within_type_expr: keep coordinates, graph, and labels fixed; permute intact
     cell expression rows within each cell type (M_exact is strictly invariant;
     tests within-type spatial expression coupling, microenvironmental response,
     or optical spillover).
  3. block_label: permute labels strictly within randomly offset square spatial
     tiles (controls for coarse cell-type zonation).
  4. within_type_tile_expr: permute intact expression rows strictly within
     (cell_type, tile) strata (controls for both cell-type layout and coarse
     regional expression gradients).

All empirical p-values use the primary add-one convention: (k + 1) / (n_valid + 1).
Large graphs use sparse matrix-vector accumulation O(nnz) to avoid materializing
dense (n_pairs, n_edges) arrays.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

CompatibilityMode = Literal["product", "geom_mean", "co_detection"]
WeightKernel = Literal["uniform", "exp", "inv"]
NullMode = Literal[
    "global_label",
    "within_type_expr",
    "block_label",
    "within_type_tile_expr",
]

COMPATIBILITY_MODES: tuple[CompatibilityMode, ...] = ("product", "geom_mean", "co_detection")
WEIGHT_KERNELS: tuple[WeightKernel, ...] = ("uniform", "exp", "inv")


def _transform_factors(
    L: np.ndarray,
    R: np.ndarray,
    compatibility: CompatibilityMode,
) -> tuple[np.ndarray, np.ndarray]:
    """Factorize S(i, j, L, R) = u_i * v_j for fast exact O(N) and sparse computation."""
    if compatibility == "product":
        return L, R
    if compatibility == "geom_mean":
        if np.any(L < 0) or np.any(R < 0):
            raise ValueError("geom_mean compatibility requires non-negative expression values.")
        return np.sqrt(L), np.sqrt(R)
    if compatibility == "co_detection":
        return (L > 0).astype(np.float64), (R > 0).astype(np.float64)
    raise ValueError(f"Unsupported compatibility mode: {compatibility!r}")


def extract_expression_matrix(
    adata,
    genes: Sequence[str],
    use_raw: bool = True,
    dtype=np.float64,
) -> np.ndarray:
    """Extract dense (n_cells, len(genes)) expression matrix from AnnData."""
    src = adata.raw if (use_raw and adata.raw is not None) else adata
    var_names = list(src.var_names)
    missing = [g for g in genes if g not in var_names]
    if missing:
        raise ValueError(f"Genes missing from AnnData var_names: {missing}")
    idx = [var_names.index(g) for g in genes]
    X = src.X[:, idx]
    if sp.issparse(X):
        X = X.toarray()
    return np.asarray(X, dtype=dtype)


def encode_labels(labels: Sequence[str], types: Sequence[str] | None = None) -> tuple[np.ndarray, list[str]]:
    """Map string/categorical labels to compact integer codes 0..T-1."""
    arr = np.asarray(labels, dtype=str)
    if types is None:
        type_list = sorted(set(arr.tolist()))
    else:
        type_list = list(types)
    ti = {t: i for i, t in enumerate(type_list)}
    codes = np.array([ti[x] for x in arr], dtype=np.int64)
    return codes, type_list


def extract_stored_graph(
    adata,
    key: str = "spatial_connectivities",
    xy: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Extract directed edges (rows, cols, distances_um) from adata.obsp[key] with no self-loops."""
    if key not in adata.obsp:
        raise KeyError(f"{key!r} not found in adata.obsp")
    conn = sp.csr_matrix(adata.obsp[key])
    rows, cols = conn.nonzero()
    mask = rows != cols
    rows = rows[mask].astype(np.int64)
    cols = cols[mask].astype(np.int64)
    if xy is None:
        xy = np.asarray(adata.obsm["spatial"], dtype=np.float64)
    else:
        xy = np.asarray(xy, dtype=np.float64)
    dists = np.linalg.norm(xy[rows] - xy[cols], axis=1).astype(np.float64)
    return rows, cols, dists


def build_knn_graph(
    xy: np.ndarray,
    k: int = 6,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Construct directed k-NN graph (excluding self-loops) returning (rows, cols, distances_um)."""
    xy = np.asarray(xy, dtype=np.float64)
    n = xy.shape[0]
    if n <= 1 or k <= 0:
        empty_i = np.array([], dtype=np.int64)
        return empty_i, empty_i, np.array([], dtype=np.float64)
    actual_k = min(k + 1, n)
    nn = NearestNeighbors(n_neighbors=actual_k, metric="euclidean").fit(xy)
    dists, indices = nn.kneighbors(xy, return_distance=True)
    # Exclude self-loops explicitly (handles exact coordinate ties robustly)
    row_list = []
    col_list = []
    dist_list = []
    arange_n = np.arange(n, dtype=np.int64)
    n_keep = min(k, n - 1)
    # Fast path when diagonal is always index 0
    if np.all(indices[:, 0] == arange_n):
        rows = np.repeat(arange_n, n_keep)
        cols = indices[:, 1 : 1 + n_keep].ravel().astype(np.int64)
        d = dists[:, 1 : 1 + n_keep].ravel().astype(np.float64)
        return rows, cols, d
    for i in range(n):
        keep = indices[i] != i
        nbrs = indices[i][keep][:n_keep]
        nd = dists[i][keep][:n_keep]
        row_list.append(np.full(len(nbrs), i, dtype=np.int64))
        col_list.append(nbrs.astype(np.int64))
        dist_list.append(nd.astype(np.float64))
    return np.concatenate(row_list), np.concatenate(col_list), np.concatenate(dist_list)


def build_radius_graph(
    xy: np.ndarray,
    radius_um: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Construct directed Euclidean radius graph (excluding self-loops)."""
    xy = np.asarray(xy, dtype=np.float64)
    n = xy.shape[0]
    if n <= 1 or radius_um <= 0:
        empty_i = np.array([], dtype=np.int64)
        return empty_i, empty_i, np.array([], dtype=np.float64)
    nn = NearestNeighbors(radius=radius_um, metric="euclidean").fit(xy)
    adj = nn.radius_neighbors_graph(xy, mode="distance")
    adj.setdiag(0.0)
    adj.eliminate_zeros()
    coo = adj.tocoo()
    mask = coo.row != coo.col
    return (
        coo.row[mask].astype(np.int64),
        coo.col[mask].astype(np.int64),
        coo.data[mask].astype(np.float64),
    )


def compute_edge_weights(
    distances: np.ndarray,
    kernel: WeightKernel = "uniform",
    scale_um: float = 15.0,
) -> np.ndarray:
    """Compute non-negative edge weights from Euclidean distances in micrometres."""
    d = np.asarray(distances, dtype=np.float64)
    if kernel == "uniform":
        return np.ones_like(d, dtype=np.float64)
    if scale_um <= 0:
        raise ValueError("scale_um must be positive for distance-decay kernels.")
    if kernel == "exp":
        return np.exp(-d / scale_um)
    if kernel == "inv":
        return 1.0 / (1.0 + d / scale_um)
    raise ValueError(f"Unsupported weight kernel: {kernel!r}")


def assign_spatial_tiles(
    xy: np.ndarray,
    tile_size_um: float,
    random_offset: bool = True,
    seed: int = 42,
) -> tuple[np.ndarray, dict]:
    """Assign cells to regular square 2D tiles with optional uniform random offset."""
    xy = np.asarray(xy, dtype=np.float64)
    if xy.shape[0] == 0:
        return np.array([], dtype=np.int64), {"tile_size_um": float(tile_size_um), "n_tiles": 0}
    min_xy = xy.min(axis=0)
    if random_offset:
        rng = np.random.default_rng(seed)
        offset = rng.uniform(0.0, tile_size_um, size=2)
    else:
        offset = np.zeros(2, dtype=np.float64)
    grid = np.floor((xy - min_xy + offset) / tile_size_um).astype(np.int64)
    max_y = int(grid[:, 1].max()) + 1
    raw_codes = grid[:, 0] * max_y + grid[:, 1]
    _, compact = np.unique(raw_codes, return_inverse=True)
    _, counts = np.unique(compact, return_counts=True)
    info = {
        "tile_size_um": float(tile_size_um),
        "random_offset": bool(random_offset),
        "offset_um": offset.tolist(),
        "n_tiles": int(len(counts)),
        "median_cells_per_tile": float(np.median(counts)),
        "min_cells_per_tile": int(counts.min()),
        "max_cells_per_tile": int(counts.max()),
        "n_singleton_tiles": int((counts == 1).sum()),
    }
    return compact.astype(np.int64), info


def interior_cell_mask(xy: np.ndarray, margin_um: float) -> np.ndarray:
    """Boolean mask of cells at least margin_um inside the coordinate bounding box."""
    xy = np.asarray(xy, dtype=np.float64)
    if margin_um <= 0:
        return np.ones(xy.shape[0], dtype=bool)
    x_min, y_min = xy.min(axis=0)
    x_max, y_max = xy.max(axis=0)
    return (
        (xy[:, 0] >= x_min + margin_um)
        & (xy[:, 0] <= x_max - margin_um)
        & (xy[:, 1] >= y_min + margin_um)
        & (xy[:, 1] <= y_max - margin_um)
    )


def _within_group_permutation_indices(
    groups: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    """Return permutation index array perm such that groups[perm] == groups."""
    n = groups.shape[0]
    pos = np.argsort(groups, kind="stable")
    order = np.lexsort((rng.random(n), groups))
    perm = np.empty(n, dtype=np.int64)
    perm[pos] = order
    return perm


@dataclass
class DyadicSetup:
    """Precomputed factorized gene expression and sparse weighted adjacency matrix."""
    lr_pairs: list[tuple[str, str]]
    genes: list[str]
    X_raw_lr: np.ndarray      # (n_cells, n_genes) original expression
    U: np.ndarray             # (n_cells, n_pairs) sender factor u_i
    V: np.ndarray             # (n_cells, n_pairs) receiver factor v_j
    lig_idx: np.ndarray       # (n_pairs,) into X_raw_lr
    rec_idx: np.ndarray       # (n_pairs,) into X_raw_lr
    adj_w: sp.csr_matrix      # (n_cells, n_cells) weighted directed adjacency (no self-loops)
    n_cells: int
    n_edges: int
    compatibility: CompatibilityMode
    kernel: WeightKernel
    scale_um: float


def prepare_dyadic_setup(
    X_genes: np.ndarray,
    gene_names: Sequence[str],
    lr_pairs: Sequence[tuple[str, str]],
    rows: np.ndarray,
    cols: np.ndarray,
    distances: np.ndarray | None = None,
    compatibility: CompatibilityMode = "product",
    kernel: WeightKernel = "uniform",
    scale_um: float = 15.0,
) -> DyadicSetup:
    """Prepare factorized arrays and sparse adjacency matrix for dyadic scoring."""
    pairs = list(lr_pairs)
    genes = list(gene_names)
    gi = {g: i for i, g in enumerate(genes)}
    for l, r in pairs:
        if l not in gi or r not in gi:
            raise ValueError(f"LR pair ({l}, {r}) missing gene in gene_names.")

    X = np.asarray(X_genes, dtype=np.float64)
    n_cells = X.shape[0]
    lig_idx = np.array([gi[l] for l, _ in pairs], dtype=np.int64)
    rec_idx = np.array([gi[r] for _, r in pairs], dtype=np.int64)

    U = np.empty((n_cells, len(pairs)), dtype=np.float64)
    V = np.empty((n_cells, len(pairs)), dtype=np.float64)
    for p, (l, r) in enumerate(pairs):
        u_p, v_p = _transform_factors(X[:, gi[l]], X[:, gi[r]], compatibility)
        U[:, p] = u_p
        V[:, p] = v_p

    rows = np.asarray(rows, dtype=np.int64)
    cols = np.asarray(cols, dtype=np.int64)
    mask = rows != cols
    rows = rows[mask]
    cols = cols[mask]
    if distances is None:
        if kernel != "uniform":
            raise ValueError("distances are required for non-uniform weight kernels.")
        weights = np.ones(len(rows), dtype=np.float64)
    else:
        d = np.asarray(distances, dtype=np.float64)[mask]
        weights = compute_edge_weights(d, kernel=kernel, scale_um=scale_um)

    adj_w = sp.csr_matrix((weights, (rows, cols)), shape=(n_cells, n_cells))
    return DyadicSetup(
        lr_pairs=pairs,
        genes=genes,
        X_raw_lr=X,
        U=U,
        V=V,
        lig_idx=lig_idx,
        rec_idx=rec_idx,
        adj_w=adj_w,
        n_cells=n_cells,
        n_edges=int(len(rows)),
        compatibility=compatibility,
        kernel=kernel,
        scale_um=float(scale_um),
    )


def compute_dyadic_scores(
    labels: np.ndarray,
    n_types: int,
    setup: DyadicSetup,
    U: np.ndarray | None = None,
    V: np.ndarray | None = None,
    X_raw_lr: np.ndarray | None = None,
    zero_fill_edge: bool = False,
) -> dict[str, np.ndarray]:
    """Compute exact matched dyadic CCC matrices of shape (P, T, T).

    Uses sparse matrix algebra:
      For type indicator matrix H (N x T):
        edge_wsum_{sr} = (H^T A_w H)_{sr}
        weighted_LR_sum_{sr} = ((U_p * H)^T A_w (V_p * H))_{sr}
      Exact non-spatial baseline without self-loops:
        M_exact_{sr} = mean(u_s) * mean(v_r)                           for s != r
        M_exact_{ss} = (n_s^2 * mean(u_s) * mean(v_s) - sum_{i in s} u_i v_i) / (n_s (n_s - 1))

    Complexity is O(T * nnz + P * T^2 * N) in the worst case? No:
    H^T A_w H is sparse-mat @ dense (N x T), costing O(T * nnz), and
    computing A_w @ (V_p * H) for all T types costs O(T * nnz) per LR pair —
    completely avoiding dense (P, n_edges) allocations even at 6.25M edges!
    """
    U_cur = setup.U if U is None else U
    V_cur = setup.V if V is None else V
    X_cur = setup.X_raw_lr if X_raw_lr is None else X_raw_lr
    n = setup.n_cells
    P = len(setup.lr_pairs)
    T = n_types

    # Dense one-hot matrix (N x T) — tiny for T <= 50
    H = np.zeros((n, T), dtype=np.float64)
    H[np.arange(n), labels] = 1.0
    counts = H.sum(axis=0)  # (T,)

    # Raw expression means for additive compositional score C
    raw_sums = H.T @ X_cur  # (T, G)
    with np.errstate(invalid="ignore", divide="ignore"):
        raw_means = np.where(counts[:, None] > 0, raw_sums / counts[:, None], 0.0)
    L_raw_m = raw_means[:, setup.lig_idx].T  # (P, T)
    R_raw_m = raw_means[:, setup.rec_idx].T  # (P, T)
    comp = (L_raw_m[:, :, None] + R_raw_m[:, None, :]) / 2.0

    # Factor sums & means for M_legacy and M_exact
    u_sums = H.T @ U_cur  # (T, P)
    v_sums = H.T @ V_cur  # (T, P)
    with np.errstate(invalid="ignore", divide="ignore"):
        u_means = np.where(counts[:, None] > 0, u_sums / counts[:, None], 0.0).T  # (P, T)
        v_means = np.where(counts[:, None] > 0, v_sums / counts[:, None], 0.0).T  # (P, T)

    matched_legacy = u_means[:, :, None] * v_means[:, None, :]  # (P, T, T)
    matched_exact = matched_legacy.copy()

    # Exact self-loop removal on diagonal s == r
    uv_self = U_cur * V_cur  # (N, P)
    uv_self_sums = (H.T @ uv_self).T  # (P, T)
    diag_denom = counts * (counts - 1.0)  # (T,)
    u_sum_pt = u_sums.T  # (P, T)
    v_sum_pt = v_sums.T  # (P, T)
    for t in range(T):
        if counts[t] >= 2:
            matched_exact[:, t, t] = (u_sum_pt[:, t] * v_sum_pt[:, t] - uv_self_sums[:, t]) / diag_denom[t]
        else:
            matched_exact[:, t, t] = np.nan

    # Edge weight sums and unweighted edge counts (computed once per label vector)
    A = setup.adj_w
    if setup.n_edges > 0:
        edge_wsum = H.T @ (A @ H)  # (T, T)
        if setup.kernel == "uniform":
            edge_count = np.rint(edge_wsum).astype(np.int64)
        else:
            A_bin = sp.csr_matrix((np.ones(A.nnz, dtype=np.float64), A.indices, A.indptr), shape=A.shape)
            edge_count = np.rint(H.T @ (A_bin @ H)).astype(np.int64)
    else:
        edge_wsum = np.zeros((T, T), dtype=np.float64)
        edge_count = np.zeros((T, T), dtype=np.int64)

    # Edge LR compatibility sums via sparse matvec
    edge_lr_sum = np.zeros((P, T, T), dtype=np.float64)
    if setup.n_edges > 0:
        for p in range(P):
            # (U_p * H)^T @ (A @ (V_p * H))
            UH = H * U_cur[:, p : p + 1]
            VH = H * V_cur[:, p : p + 1]
            edge_lr_sum[p] = UH.T @ (A @ VH)

    with np.errstate(invalid="ignore", divide="ignore"):
        edge = np.where(edge_wsum[None, :, :] > 0, edge_lr_sum / edge_wsum[None, :, :], np.nan)
    if zero_fill_edge:
        edge = np.where(edge_wsum[None, :, :] <= 0, 0.0, edge)

    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.where(
            np.isfinite(matched_exact) & (matched_exact > 0) & np.isfinite(edge),
            edge / matched_exact,
            np.nan,
        )
        delta = np.where(np.isfinite(matched_exact) & np.isfinite(edge), edge - matched_exact, np.nan)

    return {
        "comp": comp,
        "matched_legacy": matched_legacy,
        "matched_exact": matched_exact,
        "edge": edge,
        "ratio": ratio,
        "delta": delta,
        "edge_count": edge_count,
        "edge_wsum": edge_wsum,
    }


def empirical_stats(obs: np.ndarray, null: np.ndarray) -> dict[str, np.ndarray]:
    """Compute null mean, sample SD (ddof=1), z-score, legacy p, and add-one p."""
    obs = np.asarray(obs, dtype=np.float64)
    null = np.asarray(null, dtype=np.float64)
    n_valid = np.sum(np.isfinite(null), axis=0)
    mean = np.full(obs.shape, np.nan, dtype=np.float64)
    sd = np.full(obs.shape, np.nan, dtype=np.float64)
    for col_i in range(obs.shape[0]):
        if n_valid[col_i] > 0:
            vals = null[:, col_i]
            finite_vals = vals[np.isfinite(vals)]
            mean[col_i] = float(np.mean(finite_vals))
            if finite_vals.size > 1:
                sd[col_i] = float(np.std(finite_vals, ddof=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        z = np.where(np.isfinite(sd) & (sd > 1e-12), (obs - mean) / sd, 0.0)
    ge = np.sum(np.nan_to_num(null, nan=-np.inf) >= obs[None, :], axis=0)
    p_legacy = np.where(n_valid > 0, ge / np.maximum(n_valid, 1), np.nan)
    p_plus1 = np.where(n_valid > 0, (ge + 1) / (n_valid + 1), np.nan)
    bad = ~np.isfinite(obs)
    mean = mean.astype(np.float64)
    sd = sd.astype(np.float64)
    z = z.astype(np.float64)
    p_legacy = p_legacy.astype(np.float64)
    p_plus1 = p_plus1.astype(np.float64)
    for arr in (mean, sd, z, p_legacy, p_plus1):
        arr[bad] = np.nan
    return {
        "null_mean": mean,
        "null_sd": sd,
        "z": z,
        "p_legacy": p_legacy,
        "p_plus1": p_plus1,
        "n_null_valid": n_valid.astype(np.int64),
    }


def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment ignoring NaNs."""
    p = np.asarray(p, dtype=np.float64)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m, dtype=np.float64)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def run_null_test(
    labels: np.ndarray,
    n_types: int,
    types: Sequence[str],
    setup: DyadicSetup,
    interactions: Sequence[tuple[str, str, str, str]],
    null_mode: NullMode = "within_type_expr",
    n_perms: int = 500,
    seed: int = 42,
    xy: np.ndarray | None = None,
    tile_size_um: float = 100.0,
    alpha: float = 0.05,
    zero_fill_edge_in_null: bool = True,
) -> tuple[pd.DataFrame, dict[str, np.ndarray], dict]:
    """Run matched dyadic CCC comparison under one of the four separated null models."""
    labels = np.asarray(labels, dtype=np.int64)
    rng = np.random.default_rng(seed)
    meta: dict = {
        "null_mode": null_mode,
        "n_perms": int(n_perms),
        "seed": int(seed),
        "compatibility": setup.compatibility,
        "kernel": setup.kernel,
        "scale_um": setup.scale_um,
        "n_edges": setup.n_edges,
    }

    groups = None
    if null_mode in ("block_label", "within_type_tile_expr"):
        if xy is None:
            raise ValueError(f"xy coordinates are required for null_mode={null_mode!r}")
        tiles, tile_info = assign_spatial_tiles(xy, tile_size_um=tile_size_um, random_offset=True, seed=seed)
        meta["tile_info"] = tile_info
        if null_mode == "block_label":
            groups = tiles
        else:
            # Combined (cell_type, tile) stratum
            n_tiles = int(tiles.max()) + 1 if tiles.size > 0 else 1
            raw_strata = labels * n_tiles + tiles
            _, groups = np.unique(raw_strata, return_inverse=True)
            groups = groups.astype(np.int64)
            _, gcounts = np.unique(groups, return_counts=True)
            meta["n_strata"] = int(len(gcounts))
            meta["n_singleton_strata"] = int((gcounts == 1).sum())
            meta["median_cells_per_stratum"] = float(np.median(gcounts))
    elif null_mode == "within_type_expr":
        groups = labels

    obs = compute_dyadic_scores(labels, n_types, setup, zero_fill_edge=False)

    score_keys = ("comp", "matched_legacy", "matched_exact", "edge", "ratio", "delta")
    P = len(setup.lr_pairs)
    null_store = {k: np.empty((n_perms, P, n_types, n_types), dtype=np.float64) for k in score_keys}
    null_zero_edges = np.zeros((n_types, n_types), dtype=np.int64)

    for k in range(n_perms):
        if null_mode == "global_label":
            pl = labels[rng.permutation(setup.n_cells)]
            res = compute_dyadic_scores(pl, n_types, setup, zero_fill_edge=zero_fill_edge_in_null)
        elif null_mode == "block_label":
            assert groups is not None
            perm = _within_group_permutation_indices(groups, rng)
            pl = labels[perm]
            res = compute_dyadic_scores(pl, n_types, setup, zero_fill_edge=zero_fill_edge_in_null)
        elif null_mode in ("within_type_expr", "within_type_tile_expr"):
            assert groups is not None
            perm = _within_group_permutation_indices(groups, rng)
            res = compute_dyadic_scores(
                labels,
                n_types,
                setup,
                U=setup.U[perm],
                V=setup.V[perm],
                X_raw_lr=setup.X_raw_lr[perm],
                zero_fill_edge=zero_fill_edge_in_null,
            )
        else:
            raise ValueError(f"Unknown null_mode: {null_mode!r}")

        for sk in score_keys:
            null_store[sk][k] = res[sk]
        null_zero_edges += (res["edge_count"] == 0)

    ti = {t: i for i, t in enumerate(types)}
    pi = {p: i for i, p in enumerate(setup.lr_pairs)}
    idx = [(pi[(l, r)], ti[s], ti[rc]) for s, rc, l, r in interactions]

    base = pd.DataFrame(interactions, columns=["sender", "receiver", "ligand", "receptor"])
    base["n_qualifying_edges"] = [int(obs["edge_count"][a, b]) for _, a, b in idx]
    base["edge_wsum"] = [float(obs["edge_wsum"][a, b]) for _, a, b in idx]
    base["n_perms_zero_edges"] = [int(null_zero_edges[a, b]) for _, a, b in idx]
    base["edge_status"] = np.where(base["n_qualifying_edges"] == 0, "insufficient_edges", "evaluated")

    # Self-loop bias diagnostic
    m_ex = np.array([obs["matched_exact"][p, a, b] for p, a, b in idx], dtype=np.float64)
    m_lg = np.array([obs["matched_legacy"][p, a, b] for p, a, b in idx], dtype=np.float64)
    base["self_loop_bias_abs"] = m_lg - m_ex
    with np.errstate(invalid="ignore", divide="ignore"):
        base["self_loop_bias_pct"] = np.where(
            np.isfinite(m_ex) & (m_ex > 0), 100.0 * (m_lg - m_ex) / m_ex, np.nan
        )

    stat_dfs = []
    null_out: dict[str, np.ndarray] = {}
    for sk in score_keys:
        o = np.array([obs[sk][p, a, b] for p, a, b in idx], dtype=np.float64)
        nm = np.stack([null_store[sk][:, p, a, b] for p, a, b in idx], axis=1)
        null_out[sk] = nm
        st = empirical_stats(o, nm)
        d_sk = pd.DataFrame({f"{sk}_obs": o, **{f"{sk}_{col}": val for col, val in st.items()}})
        d_sk[f"{sk}_sig"] = d_sk[f"{sk}_p_plus1"] < alpha
        d_sk[f"{sk}_q_bh"] = bh_fdr(d_sk[f"{sk}_p_plus1"].to_numpy())
        stat_dfs.append(d_sk)

    df = pd.concat([base] + stat_dfs, axis=1)
    return df, null_out, meta


def compute_physical_opportunity(
    rows: np.ndarray,
    cols: np.ndarray,
    distances: np.ndarray,
    labels: np.ndarray,
    types: Sequence[str],
) -> pd.DataFrame:
    """Quantify physical contact opportunity, expected random edges, OR, and distance quantiles."""
    T = len(types)
    labels = np.asarray(labels, dtype=np.int64)
    rows = np.asarray(rows, dtype=np.int64)
    cols = np.asarray(cols, dtype=np.int64)
    distances = np.asarray(distances, dtype=np.float64)
    n = len(labels)
    n_edges = len(rows)
    counts = np.bincount(labels, minlength=T).astype(np.float64)

    records = []
    for s in range(T):
        for r in range(T):
            mask = (labels[rows] == s) & (labels[cols] == r)
            obs_e = int(mask.sum())
            if n > 1:
                if s == r:
                    p_rand = counts[s] * (counts[s] - 1.0) / (n * (n - 1.0))
                else:
                    p_rand = counts[s] * counts[r] / (n * (n - 1.0))
            else:
                p_rand = 0.0
            exp_e = n_edges * p_rand
            odds_ratio = (obs_e / exp_e) if exp_e > 0 else np.nan
            if obs_e > 0:
                d_sr = distances[mask]
                d_min, d_p25, d_med, d_p75, d_max = np.percentile(d_sr, [0, 25, 50, 75, 100])
            else:
                d_min = d_p25 = d_med = d_p75 = d_max = np.nan
            records.append({
                "sender": types[s],
                "receiver": types[r],
                "n_sender_cells": int(counts[s]),
                "n_receiver_cells": int(counts[r]),
                "obs_directed_edges": obs_e,
                "expected_edges_global_null": float(exp_e),
                "contact_enrichment_ratio": float(odds_ratio) if np.isfinite(odds_ratio) else np.nan,
                "edge_dist_min_um": float(d_min),
                "edge_dist_p25_um": float(d_p25),
                "edge_dist_median_um": float(d_med),
                "edge_dist_p75_um": float(d_p75),
                "edge_dist_max_um": float(d_max),
            })
    return pd.DataFrame(records)


def compute_spillover_stratified_scores(
    xy: np.ndarray,
    X_genes: np.ndarray,
    gene_names: Sequence[str],
    labels: np.ndarray,
    types: Sequence[str],
    interactions: Sequence[tuple[str, str, str, str]],
    bins_um: Sequence[tuple[float, float]] = ((0.0, 12.0), (12.0, 30.0), (30.0, 60.0)),
    compatibility: CompatibilityMode = "product",
) -> pd.DataFrame:
    """Compare dyadic E, M_exact, Q, and sender/receiver expression across distance rings.

    Useful to diagnose potential optical/segmentation spillover where enrichment Q
    is confined to touching pairs (<= 12 um) and vanishes in separated pairs (> 12 um).
    """
    max_r = max(hi for _, hi in bins_um)
    rows, cols, dists = build_radius_graph(xy, radius_um=max_r)
    lr_pairs = sorted({(l, r) for _, _, l, r in interactions})
    T = len(types)
    ti = {t: i for i, t in enumerate(types)}
    gi = {g: i for i, g in enumerate(gene_names)}

    records = []
    for lo, hi in bins_um:
        bm = (dists > lo) & (dists <= hi)
        b_rows, b_cols, b_d = rows[bm], cols[bm], dists[bm]
        setup = prepare_dyadic_setup(
            X_genes, gene_names, lr_pairs, b_rows, b_cols, b_d,
            compatibility=compatibility, kernel="uniform",
        )
        res = compute_dyadic_scores(labels, T, setup, zero_fill_edge=False)
        for s, rc, lig, rec in interactions:
            si, ri = ti[s], ti[rc]
            pi = lr_pairs.index((lig, rec))
            em = (labels[b_rows] == si) & (labels[b_cols] == ri)
            n_e = int(em.sum())
            if n_e > 0:
                l_edge = float(X_genes[b_rows[em], gi[lig]].mean())
                r_edge = float(X_genes[b_cols[em], gi[rec]].mean())
            else:
                l_edge = r_edge = np.nan
            l_all = float(X_genes[labels == si, gi[lig]].mean()) if (labels == si).any() else np.nan
            r_all = float(X_genes[labels == ri, gi[rec]].mean()) if (labels == ri).any() else np.nan
            records.append({
                "dist_bin_um": f"({lo:.0f}, {hi:.0f}]",
                "d_lo_um": float(lo),
                "d_hi_um": float(hi),
                "sender": s,
                "receiver": rc,
                "ligand": lig,
                "receptor": rec,
                "n_edges": n_e,
                "edge_obs": float(res["edge"][pi, si, ri]),
                "matched_exact": float(res["matched_exact"][pi, si, ri]),
                "ratio_Q": float(res["ratio"][pi, si, ri]),
                "sender_lig_mean_edge": l_edge,
                "sender_lig_mean_type": l_all,
                "receiver_rec_mean_edge": r_edge,
                "receiver_rec_mean_type": r_all,
                "receiver_rec_fold_vs_type": (r_edge / r_all) if (np.isfinite(r_all) and r_all > 0) else np.nan,
                "sender_lig_fold_vs_type": (l_edge / l_all) if (np.isfinite(l_all) and l_all > 0) else np.nan,
            })
    return pd.DataFrame(records)
