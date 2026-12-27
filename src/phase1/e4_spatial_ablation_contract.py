"""Dry-run graph memory, constrained rewiring, and E4 escalation contracts.

This module never trains a model or requests compute. Its memory figures are
exact for the listed input arrays and lower bounds for any future training run.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, QhullError, cKDTree
from sklearn.neighbors import NearestNeighbors

GRAPH_SCALE_LADDER = (
    ("delaunay_capped_20um", "delaunay", 20.0),
    ("radius_20um", "radius", 20.0),
    ("radius_30um", "radius", 30.0),
    ("radius_40um", "radius", 40.0),
    ("radius_65um", "radius", 65.0),
    ("radius_100um", "radius", 100.0),
    ("radius_150um", "radius", 150.0),
    ("knn6_capped_50um", "knn", 50.0),
)
LOCAL_VRAM_LIMIT_BYTES = 8 * 1024**3
LOCAL_RAM_LIMIT_BYTES = 16 * 1024**3
CONTINUOUS_DELTA_R2_MINIMUM = 0.01
BOOTSTRAP_DRAWS = 2000
BOOTSTRAP_SEED = 42
DEFAULT_DISTANCE_BIN_EDGES_UM = (0.0, 20.0, 30.0, 40.0, 50.0, 65.0, 100.0, 150.0, np.inf)


@dataclass(frozen=True)
class _SectionMetadata:
    patient: np.ndarray
    section: np.ndarray
    fov: np.ndarray
    component: np.ndarray


def _id_vector(values, n: int, name: str, default: str) -> np.ndarray:
    if values is None:
        return np.full(n, default, dtype=str)
    result = np.asarray(values)
    if result.shape != (n,):
        raise ValueError(f"{name} must have shape ({n},).")
    if pd.isna(result).any():
        raise ValueError(f"{name} cannot contain missing identifiers.")
    return result.astype(str)


def _metadata(
    n: int,
    *,
    patient_ids=None,
    section_ids=None,
    fov_ids=None,
    component_ids=None,
) -> _SectionMetadata:
    meta = _SectionMetadata(
        patient=_id_vector(patient_ids, n, "patient_ids", "patient_0"),
        section=_id_vector(section_ids, n, "section_ids", "section_0"),
        fov=_id_vector(fov_ids, n, "fov_ids", "fov_0"),
        component=_id_vector(component_ids, n, "component_ids", "component_0"),
    )
    if len(np.unique(meta.patient)) != 1:
        raise ValueError("A section-local profile cannot mix patients.")
    if len(np.unique(meta.section)) != 1:
        raise ValueError("A section-local profile cannot mix sections.")
    return meta


def _partition_groups(meta: _SectionMetadata) -> list[np.ndarray]:
    columns = [meta.patient, meta.section, meta.fov, meta.component]
    codes = np.column_stack([pd.factorize(column, sort=True)[0] for column in columns])
    _, inverse = np.unique(codes, axis=0, return_inverse=True)
    order = np.argsort(inverse, kind="stable")
    boundaries = np.r_[0, np.flatnonzero(np.diff(inverse[order])) + 1, len(order)]
    return [order[left:right] for left, right in zip(boundaries[:-1], boundaries[1:])]


def _coordinates(centroids_um: np.ndarray) -> np.ndarray:
    xy = np.asarray(centroids_um, dtype=np.float64)
    if xy.ndim != 2 or xy.shape[1] != 2 or xy.shape[0] == 0:
        raise ValueError("centroids_um must be a non-empty (n_cells, 2) array.")
    if not np.isfinite(xy).all():
        raise ValueError("centroids_um must contain only finite coordinates.")
    if np.unique(xy, axis=0).shape[0] != len(xy):
        raise ValueError("Duplicate centroids are invalid for graph construction.")
    return xy


def _unique_undirected_pairs(pairs: np.ndarray) -> np.ndarray:
    if pairs.size == 0:
        return np.empty((0, 2), dtype=np.int64)
    result = np.sort(np.asarray(pairs, dtype=np.int64).reshape(-1, 2), axis=1)
    result = result[result[:, 0] != result[:, 1]]
    return np.unique(result, axis=0)


def _make_pairs(xy: np.ndarray, method: str, cap_um: float) -> tuple[np.ndarray, int]:
    """Build a unique undirected edge set for one patient/section/FOV/component."""
    n = len(xy)
    if method == "radius":
        pairs = cKDTree(xy).query_pairs(cap_um, output_type="ndarray")
        return _unique_undirected_pairs(pairs), 0
    if method == "delaunay":
        if n < 3:
            return np.empty((0, 2), dtype=np.int64), 1
        try:
            simplices = Delaunay(xy).simplices
        except QhullError:
            return np.empty((0, 2), dtype=np.int64), 1
        pairs = np.concatenate(
            (
                simplices[:, [0, 1]],
                simplices[:, [1, 2]],
                simplices[:, [0, 2]],
            ),
            axis=0,
        )
        pairs = _unique_undirected_pairs(pairs)
        distances = np.linalg.norm(xy[pairs[:, 0]] - xy[pairs[:, 1]], axis=1)
        return pairs[distances <= cap_um], 0
    if method == "knn":
        if n < 2:
            return np.empty((0, 2), dtype=np.int64), 0
        nn = NearestNeighbors(n_neighbors=min(7, n), metric="euclidean").fit(xy)
        distances, indices = nn.kneighbors(xy, return_distance=True)
        rows = np.repeat(np.arange(n, dtype=np.int64), indices.shape[1] - 1)
        cols = indices[:, 1:].ravel().astype(np.int64)
        dists = distances[:, 1:].ravel()
        keep = (rows != cols) & (dists <= cap_um)
        return _unique_undirected_pairs(np.column_stack((rows[keep], cols[keep]))), 0
    raise ValueError(f"Unknown graph method: {method!r}")


def _pairs_for_graph(
    xy: np.ndarray,
    meta: _SectionMetadata,
    method: str,
    cap_um: float,
) -> tuple[np.ndarray, int]:
    edge_parts = []
    delaunay_failures = 0
    for indices in _partition_groups(meta):
        local_pairs, failures = _make_pairs(xy[indices], method, cap_um)
        delaunay_failures += failures
        if len(local_pairs):
            edge_parts.append(indices[local_pairs])
    if not edge_parts:
        return np.empty((0, 2), dtype=np.int64), delaunay_failures
    return _unique_undirected_pairs(np.concatenate(edge_parts)), delaunay_failures


def _symmetric_edge_index(edges: np.ndarray) -> np.ndarray:
    edges = _unique_undirected_pairs(edges)
    if len(edges) == 0:
        return np.empty((2, 0), dtype=np.int64)
    source = np.concatenate((edges[:, 0], edges[:, 1])).astype(np.int64)
    target = np.concatenate((edges[:, 1], edges[:, 0])).astype(np.int64)
    return np.vstack((source, target))


def _memory_sizes(n_nodes: int, feature_count: int, edges: np.ndarray) -> dict:
    edge_index = _symmetric_edge_index(edges)
    n_directed = int(edge_index.shape[1])
    feature_bytes = int(n_nodes * feature_count * np.dtype(np.float32).itemsize)
    csr = sp.csr_matrix(
        (
            np.ones(n_directed, dtype=np.float32),
            (edge_index[0], edge_index[1]),
        ),
        shape=(n_nodes, n_nodes),
        dtype=np.float32,
    )
    csr.sum_duplicates()
    csr.eliminate_zeros()
    csr_bytes = int(csr.data.nbytes + csr.indices.nbytes + csr.indptr.nbytes)
    edge_index_bytes = int(edge_index.nbytes)
    return {
        "n_directed_edges": n_directed,
        "edge_index_bytes_int64": edge_index_bytes,
        "feature_matrix_bytes_float32": feature_bytes,
        "csr_storage_bytes_float32": csr_bytes,
        "gpu_minimum_input_bytes": edge_index_bytes + feature_bytes,
        "ram_minimum_input_bytes": edge_index_bytes + feature_bytes + csr_bytes,
    }


def profile_section_graphs(
    centroids_um: np.ndarray,
    feature_count: int,
    *,
    patient_ids=None,
    section_ids=None,
    fov_ids=None,
    component_ids=None,
) -> pd.DataFrame:
    """Profile the locked section-local graph ladder without allocating feature tensors.

    Pass component_ids from a tissue-support segmentation when available. If omitted,
    each FOV is treated as one component; no automatic empty-space inference is made.
    Exact edge_index bytes refer to symmetric PyG-style int64 COO indices. CSR bytes
    are measured from the corresponding float32 SciPy CSR graph.
    """
    xy = _coordinates(centroids_um)
    if isinstance(feature_count, (bool, np.bool_)) or not isinstance(feature_count, (int, np.integer)):
        raise ValueError("feature_count must be a positive integer.")
    if feature_count <= 0:
        raise ValueError("feature_count must be a positive integer.")
    meta = _metadata(
        len(xy),
        patient_ids=patient_ids,
        section_ids=section_ids,
        fov_ids=fov_ids,
        component_ids=component_ids,
    )
    partition = np.column_stack([
        pd.factorize(column, sort=True)[0]
        for column in (meta.patient, meta.section, meta.fov, meta.component)
    ])
    _, node_partition = np.unique(partition, axis=0, return_inverse=True)
    records = []
    for graph_name, method, cap_um in GRAPH_SCALE_LADDER:
        edges, failed_groups = _pairs_for_graph(xy, meta, method, cap_um)
        degree = np.bincount(edges.ravel(), minlength=len(xy))
        n_components, _ = connected_components(
            sp.csr_matrix(
                (
                    np.ones(2 * len(edges), dtype=np.int8),
                    (
                        np.concatenate((edges[:, 0], edges[:, 1])),
                        np.concatenate((edges[:, 1], edges[:, 0])),
                    ),
                ),
                shape=(len(xy), len(xy)),
            ),
            directed=False,
        )
        memory = _memory_sizes(len(xy), feature_count, edges)
        cross_partition = int(
            np.sum(node_partition[edges[:, 0]] != node_partition[edges[:, 1]])
        ) if len(edges) else 0
        n_pairs = len(xy) * (len(xy) - 1) / 2
        records.append({
            "graph": graph_name,
            "construction": method,
            "cap_um": float(cap_um),
            "knn_k": 6 if method == "knn" else 0,
            "n_nodes": int(len(xy)),
            "n_undirected_edges": int(len(edges)),
            "n_directed_edges": memory["n_directed_edges"],
            "graph_density": float(len(edges) / n_pairs) if n_pairs else 0.0,
            "mean_degree": float(2 * len(edges) / len(xy)),
            "n_connected_components": int(n_components),
            "n_isolated_nodes": int(np.sum(degree == 0)),
            "isolated_node_fraction": float(np.mean(degree == 0)),
            "feature_count": int(feature_count),
            "edge_index_bytes_int64": memory["edge_index_bytes_int64"],
            "feature_matrix_bytes_float32": memory["feature_matrix_bytes_float32"],
            "csr_storage_bytes_float32": memory["csr_storage_bytes_float32"],
            "gpu_minimum_input_bytes": memory["gpu_minimum_input_bytes"],
            "gpu_limit_bytes": LOCAL_VRAM_LIMIT_BYTES,
            "gpu_budget_status": (
                "PASS_GRAPH_INPUTS_ONLY"
                if memory["gpu_minimum_input_bytes"] <= LOCAL_VRAM_LIMIT_BYTES
                else "WARN_EXCEEDS_8GB_VRAM"
            ),
            "ram_minimum_input_bytes": memory["ram_minimum_input_bytes"],
            "ram_limit_bytes": LOCAL_RAM_LIMIT_BYTES,
            "ram_budget_status": (
                "PASS_GRAPH_INPUTS_ONLY"
                if memory["ram_minimum_input_bytes"] <= LOCAL_RAM_LIMIT_BYTES
                else "WARN_EXCEEDS_16GB_RAM"
            ),
            "n_cross_partition_edges": cross_partition,
            "n_cross_patient_edges": int(
                np.sum(meta.patient[edges[:, 0]] != meta.patient[edges[:, 1]])
            ) if len(edges) else 0,
            "n_cross_section_edges": int(
                np.sum(meta.section[edges[:, 0]] != meta.section[edges[:, 1]])
            ) if len(edges) else 0,
            "n_cross_fov_edges": int(
                np.sum(meta.fov[edges[:, 0]] != meta.fov[edges[:, 1]])
            ) if len(edges) else 0,
            "n_cross_component_edges": int(
                np.sum(meta.component[edges[:, 0]] != meta.component[edges[:, 1]])
            ) if len(edges) else 0,
            "n_delaunay_failed_components": int(failed_groups),
            "memory_scope": (
                "Exact input-array bytes; lower bound for training. Excludes model "
                "weights, activations, gradients, optimizer state, copies and runtime."
            ),
            "component_policy": "No edges cross patient, section, FOV, or supplied component IDs.",
        })
    return pd.DataFrame(records)


def _normalise_edge_index(edge_index: np.ndarray, n_nodes: int) -> np.ndarray:
    index = np.asarray(edge_index)
    if index.ndim != 2 or index.shape[0] != 2:
        raise ValueError("edge_index must have shape (2, n_directed_edges).")
    if not np.issubdtype(index.dtype, np.integer):
        raise ValueError("edge_index must contain integer node indices.")
    index = index.astype(np.int64, copy=False)
    if index.size == 0:
        return np.empty((0, 2), dtype=np.int64)
    if np.any(index < 0) or np.any(index >= n_nodes):
        raise ValueError("edge_index contains an out-of-range node index.")
    source, target = index
    if np.any(source == target):
        raise ValueError("Self-loops are forbidden.")
    directed_keys = source * n_nodes + target
    reverse_keys = target * n_nodes + source
    if len(np.unique(directed_keys)) != index.shape[1]:
        raise ValueError("edge_index contains duplicate directed edges.")
    if not np.array_equal(np.sort(directed_keys), np.sort(reverse_keys)):
        raise ValueError("edge_index must contain both directions of every undirected edge.")
    return _unique_undirected_pairs(index.T)


def _distance_bins(distances: np.ndarray, edges_um: Sequence[float]) -> np.ndarray:
    edges = np.asarray(edges_um, dtype=np.float64)
    if (
        edges.ndim != 1
        or len(edges) < 2
        or edges[0] != 0
        or not np.isfinite(edges[:-1]).all()
        or not np.isposinf(edges[-1])
        or np.any(np.diff(edges) <= 0)
    ):
        raise ValueError("distance_bin_edges_um must increase from 0 and end at +inf.")
    return np.searchsorted(edges[1:], distances, side="left").astype(np.int64)


def _combined_group_codes(columns: Sequence[np.ndarray]) -> np.ndarray:
    encoded = np.column_stack([pd.factorize(column, sort=True)[0] for column in columns])
    _, result = np.unique(encoded, axis=0, return_inverse=True)
    return result.astype(np.int64)


def rewire_edge_index_by_degree_distance(
    centroids_um: np.ndarray,
    edge_index: np.ndarray,
    *,
    patient_ids: Sequence,
    section_ids: Sequence,
    fov_ids: Sequence,
    component_ids: Sequence,
    target_swaps: int,
    seed: int = 42,
    distance_bin_edges_um: Sequence[float] = DEFAULT_DISTANCE_BIN_EDGES_UM,
    max_attempts: int | None = None,
) -> tuple[np.ndarray, dict]:
    """Degree-preserving double-edge swaps within patient/section/FOV/component/distance strata.

    The input and output are symmetric directed COO arrays of shape (2, 2E).
    Swaps use only four distinct nodes; each replacement edge remains in the same
    distance bin as the removed edges. The realized swap count is reported because
    sparse or highly constrained strata may not permit the requested count.
    """
    xy = _coordinates(centroids_um)
    n = len(xy)
    meta = _metadata(
        n,
        patient_ids=patient_ids,
        section_ids=section_ids,
        fov_ids=fov_ids,
        component_ids=component_ids,
    )
    if isinstance(target_swaps, (bool, np.bool_)) or not isinstance(target_swaps, (int, np.integer)):
        raise ValueError("target_swaps must be a non-negative integer.")
    if target_swaps < 0:
        raise ValueError("target_swaps must be a non-negative integer.")
    if max_attempts is not None and (
        isinstance(max_attempts, (bool, np.bool_))
        or not isinstance(max_attempts, (int, np.integer))
        or max_attempts < 0
    ):
        raise ValueError("max_attempts must be a non-negative integer.")

    edges = _normalise_edge_index(edge_index, n)
    groups = _combined_group_codes((meta.patient, meta.section, meta.fov, meta.component))
    cross = {
        "patient": int(np.sum(meta.patient[edges[:, 0]] != meta.patient[edges[:, 1]])),
        "section": int(np.sum(meta.section[edges[:, 0]] != meta.section[edges[:, 1]])),
        "fov": int(np.sum(meta.fov[edges[:, 0]] != meta.fov[edges[:, 1]])),
        "component": int(np.sum(meta.component[edges[:, 0]] != meta.component[edges[:, 1]])),
    }
    if any(cross.values()):
        raise ValueError(f"Input graph violates patient/section/FOV/component isolation: {cross}.")
    distances = np.linalg.norm(xy[edges[:, 0]] - xy[edges[:, 1]], axis=1)
    bins = _distance_bins(distances, distance_bin_edges_um)
    degree_before = np.bincount(edges.ravel(), minlength=n)
    stratum_values = np.column_stack((groups[edges[:, 0]], bins)) if len(edges) else np.empty((0, 2), dtype=int)
    if len(edges):
        _, stratum_codes = np.unique(stratum_values, axis=0, return_inverse=True)
        order = np.argsort(stratum_codes, kind="stable")
        boundaries = np.r_[0, np.flatnonzero(np.diff(stratum_codes[order])) + 1, len(order)]
        strata = [
            order[left:right]
            for left, right in zip(boundaries[:-1], boundaries[1:])
            if right - left >= 2
        ]
    else:
        strata = []

    accepted = 0
    attempts = 0
    if max_attempts is None:
        max_attempts = int(target_swaps * 20)
    rng = np.random.default_rng(seed)
    edge_keys = {
        int(left) * n + int(right)
        for left, right in edges
    }
    if strata and target_swaps:
        weights = np.asarray([len(group) - 1 for group in strata], dtype=np.float64)
        probabilities = weights / weights.sum()
        while accepted < target_swaps and attempts < max_attempts:
            attempts += 1
            group = strata[int(rng.choice(len(strata), p=probabilities))]
            chosen = rng.choice(group, size=2, replace=False)
            first_idx, second_idx = int(chosen[0]), int(chosen[1])
            a, b = map(int, edges[first_idx])
            c, d = map(int, edges[second_idx])
            if len({a, b, c, d}) != 4:
                continue
            stratum_bin = int(bins[first_idx])
            proposals = (
                ((min(a, d), max(a, d)), (min(c, b), max(c, b))),
                ((min(a, c), max(a, c)), (min(b, d), max(b, d))),
            )
            accepted_proposal = None
            for first, second in proposals:
                if first == second:
                    continue
                proposed_distances = np.asarray([
                    np.linalg.norm(xy[first[0]] - xy[first[1]]),
                    np.linalg.norm(xy[second[0]] - xy[second[1]]),
                ])
                if not np.all(_distance_bins(proposed_distances, distance_bin_edges_um) == stratum_bin):
                    continue
                if (
                    groups[first[0]] != groups[first[1]]
                    or groups[second[0]] != groups[second[1]]
                ):
                    continue
                old_keys = (
                    int(a) * n + int(b),
                    int(c) * n + int(d),
                )
                first_key = int(first[0]) * n + int(first[1])
                second_key = int(second[0]) * n + int(second[1])
                if first_key in edge_keys or second_key in edge_keys:
                    continue
                if first_key == second_key:
                    continue
                accepted_proposal = (first, second, old_keys, first_key, second_key)
                break
            if accepted_proposal is None:
                continue
            first, second, old_keys, first_key, second_key = accepted_proposal
            edges[first_idx] = first
            edges[second_idx] = second
            edge_keys.remove(old_keys[0])
            edge_keys.remove(old_keys[1])
            edge_keys.add(first_key)
            edge_keys.add(second_key)
            accepted += 1

    degree_after = np.bincount(edges.ravel(), minlength=n)
    new_cross = {
        "patient": int(np.sum(meta.patient[edges[:, 0]] != meta.patient[edges[:, 1]])),
        "section": int(np.sum(meta.section[edges[:, 0]] != meta.section[edges[:, 1]])),
        "fov": int(np.sum(meta.fov[edges[:, 0]] != meta.fov[edges[:, 1]])),
        "component": int(np.sum(meta.component[edges[:, 0]] != meta.component[edges[:, 1]])),
    }
    final_distances = np.linalg.norm(xy[edges[:, 0]] - xy[edges[:, 1]], axis=1)
    final_bins = _distance_bins(final_distances, distance_bin_edges_um)
    bin_counts_before = np.bincount(bins, minlength=len(distance_bin_edges_um) - 1)
    bin_counts_after = np.bincount(final_bins, minlength=len(distance_bin_edges_um) - 1)
    degree_preserved = bool(np.array_equal(degree_before, degree_after))
    distance_bins_preserved = bool(np.array_equal(bin_counts_before, bin_counts_after))
    if not degree_preserved or not distance_bins_preserved or any(new_cross.values()):
        raise AssertionError("Rewiring violated a locked graph invariant.")
    result = _symmetric_edge_index(edges)
    report = {
        "n_nodes": int(n),
        "n_undirected_edges": int(len(edges)),
        "target_swaps": int(target_swaps),
        "accepted_swaps": int(accepted),
        "attempts": int(attempts),
        "seed": int(seed),
        "degree_preserved": degree_preserved,
        "distance_bin_counts_preserved": distance_bins_preserved,
        "n_self_loops": int(np.sum(result[0] == result[1])),
        "cross_patient_edges": new_cross["patient"],
        "cross_section_edges": new_cross["section"],
        "cross_fov_edges": new_cross["fov"],
        "cross_component_edges": new_cross["component"],
        "distance_bin_edges_um": [float(x) for x in distance_bin_edges_um],
    }
    return result, report


def evaluate_e4_stop_rule(
    paired_patient_scores: pd.DataFrame,
    *,
    baseline_name: str,
    metric_name: str,
    patient_col: str = "patient_id",
    graph_score_col: str = "graph_score",
    baseline_score_col: str = "baseline_score",
    practical_threshold: float | None = None,
) -> dict:
    """Apply the locked paired patient-bootstrap E4 gate; does not trigger training.

    For continuous ``delta_r2``, the repository-locked practical threshold is 0.01.
    Other metrics (including AP/AUPRC) require a collaborator-predeclared threshold.
    The baseline must already be selected as the strongest eligible E3 tabular or
    DeepSets model on the same outer folds and patient set.
    """
    if not isinstance(paired_patient_scores, pd.DataFrame):
        raise TypeError("paired_patient_scores must be a pandas DataFrame.")
    required = {patient_col, graph_score_col, baseline_score_col}
    missing = required - set(paired_patient_scores.columns)
    if missing:
        raise ValueError(f"Missing paired-score columns: {sorted(missing)}")
    if len(paired_patient_scores) < 2:
        raise ValueError("At least two independent patients are required.")
    if not isinstance(baseline_name, str) or not baseline_name.strip():
        raise ValueError("baseline_name must identify the strongest E3 baseline.")
    if not isinstance(metric_name, str) or not metric_name.strip():
        raise ValueError("metric_name must be explicit.")

    metric = metric_name.strip().lower()
    if practical_threshold is not None:
        if (
            isinstance(practical_threshold, (bool, np.bool_))
            or not isinstance(practical_threshold, (int, float, np.integer, np.floating))
        ):
            raise ValueError("practical_threshold must be finite and non-negative.")
        practical_threshold = float(practical_threshold)
    if metric == "delta_r2":
        if practical_threshold is None:
            practical_threshold = CONTINUOUS_DELTA_R2_MINIMUM
        elif not np.isclose(practical_threshold, CONTINUOUS_DELTA_R2_MINIMUM):
            raise ValueError("The locked continuous delta_r2 threshold is 0.01.")
    elif practical_threshold is None:
        raise ValueError(
            "Non-delta_r2 metrics need an explicitly predeclared practical_threshold."
        )
    if not np.isfinite(practical_threshold) or practical_threshold < 0:
        raise ValueError("practical_threshold must be finite and non-negative.")

    frame = paired_patient_scores[[patient_col, graph_score_col, baseline_score_col]].copy()
    if frame[patient_col].isna().any():
        raise ValueError("Patient IDs cannot be missing.")
    frame["_patient_key"] = frame[patient_col].astype(str)
    if frame["_patient_key"].duplicated().any():
        raise ValueError("Scores must contain exactly one paired outer-OOF row per patient.")
    frame = frame.sort_values("_patient_key", kind="mergesort")
    graph = pd.to_numeric(frame[graph_score_col], errors="coerce").to_numpy(dtype=np.float64)
    baseline = pd.to_numeric(frame[baseline_score_col], errors="coerce").to_numpy(dtype=np.float64)
    if not np.isfinite(graph).all() or not np.isfinite(baseline).all():
        raise ValueError("Patient-level graph and baseline scores must be finite numeric values.")

    differences = graph - baseline
    estimate = float(differences.mean())
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = rng.integers(0, len(differences), size=(BOOTSTRAP_DRAWS, len(differences)))
    bootstrap_estimates = differences[draws].mean(axis=1)
    lower, upper = np.quantile(bootstrap_estimates, (0.025, 0.975), method="linear")
    unlock = bool(lower > 0.0 and estimate >= practical_threshold)
    return {
        "verdict": "UNLOCK_ESCALATION" if unlock else "REJECT_GNN_USE_TABULAR",
        "metric_name": metric,
        "baseline_name": baseline_name.strip(),
        "n_patients": int(len(differences)),
        "point_estimate_graph_minus_baseline": estimate,
        "paired_patient_bootstrap_ci95_lower": float(lower),
        "paired_patient_bootstrap_ci95_upper": float(upper),
        "practical_threshold": float(practical_threshold),
        "bootstrap_draws": BOOTSTRAP_DRAWS,
        "seed": BOOTSTRAP_SEED,
        "rule": (
            "Unlock only when paired patient-bootstrap 95% CI lower bound > 0 "
            "AND point estimate >= practical threshold."
        ),
        "next_action": (
            "Eligible for human review/escalation only; this function does not train a GNN or request compute."
            if unlock
            else "Reject GNN escalation; retain the strongest tabular/DeepSets baseline."
        ),
    }
