"""CPU-only E4b profile of real PDAC CosMx section/FOV spatial graphs.

Reads the AnnData file in backed mode and only inspects obs/var metadata; X is
never accessed. Writes the two E4b profile artifacts and performs no training.
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import src.phase1.e4_spatial_ablation_contract as e4  # noqa: E402

INPUT = ROOT / "data" / "pdac" / "mendeley_pdac_smi" / "raw_meta_data_final.h5ad"
FOLDS = ROOT / "model_dev" / "results" / "phase1" / "folds.csv"
OUT_DIR = ROOT / "results" / "phase1_e4"
CSV_OUT = OUT_DIR / "e4_pdac_16sec_graph_memory_profile.csv"
JSON_OUT = OUT_DIR / "e4_pdac_graph_profile_summary.json"
EXPECTED_SHA256 = "7c65c0719d4242dcb4cc6e6d2d5798c4ad7bed64008ac66e791395251f3a4157"
EXPECTED_SHAPE = (717_493, 1_009)
COSMX_UM_PER_PX = 0.18
FEATURE_COUNT = 960
PARTITION_MODES = ("section_global", "fov_partitioned")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_metadata_only() -> tuple[pd.DataFrame, list[str], dict]:
    """Load backed obs/var metadata without dereferencing AnnData.X."""
    digest = file_sha256(INPUT)
    if digest != EXPECTED_SHA256:
        raise ValueError(f"PDAC h5ad SHA-256 mismatch: expected {EXPECTED_SHA256}, got {digest}.")

    data = ad.read_h5ad(INPUT, backed="r")
    try:
        if tuple(data.shape) != EXPECTED_SHAPE:
            raise ValueError(f"Unexpected backed AnnData shape: {data.shape}.")
        required_obs = {
            "sample_id", "fov", "CenterX_global_px", "CenterY_global_px",
        }
        missing_obs = required_obs - set(data.obs.columns)
        if missing_obs:
            raise ValueError(f"AnnData obs is missing fields: {sorted(missing_obs)}")
        if "probe_type" not in data.var.columns:
            raise ValueError("AnnData var is missing probe_type.")
        feature_count = int((data.var["probe_type"].astype(str) == "Base").sum())
        if feature_count != FEATURE_COUNT:
            raise ValueError(f"Expected {FEATURE_COUNT} Base features; found {feature_count}.")
        if data.obs_names.has_duplicates:
            raise ValueError("AnnData cell identifiers must be unique.")

        obs = data.obs[
            ["sample_id", "fov", "CenterX_global_px", "CenterY_global_px"]
        ].copy()
        obs.index = data.obs_names.astype(str)
        metadata = {
            "shape": [int(x) for x in data.shape],
            "n_vars": int(data.n_vars),
            "n_base_features": feature_count,
            "probe_type_counts": {
                str(key): int(value)
                for key, value in data.var["probe_type"].astype(str).value_counts().items()
            },
            "backed_read": True,
            "X_accessed": False,
            "coordinate_columns": ["CenterX_global_px", "CenterY_global_px"],
            "coordinate_conversion_um_per_px": COSMX_UM_PER_PX,
        }
    finally:
        data.file.close()
    return obs, obs.index.astype(str).tolist(), metadata


def audit_and_jitter_duplicates(
    centroids_um: np.ndarray,
    cell_ids: list[str],
) -> tuple[np.ndarray, dict]:
    """Audit exact duplicate centroids and separate ties by deterministic ULP jitter."""
    xy = np.asarray(centroids_um, dtype=np.float64).copy()
    if xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all():
        raise ValueError("PDAC coordinates must be a finite (n_cells, 2) array.")
    if len(cell_ids) != len(xy):
        raise ValueError("Centroid and cell ID lengths differ.")
    _, inverse, frequencies = np.unique(
        xy, axis=0, return_inverse=True, return_counts=True
    )
    duplicate_group_ids = np.flatnonzero(frequencies > 1)
    extra_cells = int(np.sum(frequencies[frequencies > 1] - 1))
    duplicate_pair_count = int(np.sum(
        frequencies[frequencies > 1] * (frequencies[frequencies > 1] - 1) // 2
    ))
    jittered = 0
    max_jitter = 0.0
    if extra_cells:
        occupied = {tuple(row) for row in xy}
        assigned = set()
        for group_id in duplicate_group_ids:
            indices = np.flatnonzero(inverse == group_id)
            indices = sorted(indices.tolist(), key=lambda index: (cell_ids[index], index))
            original = xy[indices[0]].copy()
            for index in indices[1:]:
                candidate_x = original[0]
                while True:
                    candidate_x = np.nextafter(candidate_x, np.inf)
                    candidate = (float(candidate_x), float(original[1]))
                    if candidate not in occupied and candidate not in assigned:
                        break
                xy[index] = candidate
                assigned.add(candidate)
                jittered += 1
                max_jitter = max(
                    max_jitter,
                    float(np.linalg.norm(xy[index] - original)),
                )
        if np.unique(xy, axis=0).shape[0] != len(xy):
            raise AssertionError("Deterministic centroid tie-break did not produce unique coordinates.")
    return xy, {
        "n_duplicate_coordinate_groups": int(len(duplicate_group_ids)),
        "n_cells_in_duplicate_groups": int(
            frequencies[frequencies > 1].sum()
        ),
        "n_duplicate_excess_cells": extra_cells,
        "n_duplicate_pairs": duplicate_pair_count,
        "n_jittered_cells": int(jittered),
        "max_jitter_um": float(max_jitter),
        "cells_dropped": 0,
        "jitter_method": (
            "stable cell-ID order; move duplicate x values by successive nextafter ULPs"
            if extra_cells
            else "none; no duplicate centroids"
        ),
    }


def degree_topology(
    centroids_um: np.ndarray,
    fov_ids: np.ndarray,
    partition_mode: str,
) -> dict[str, dict]:
    """Compute exact edge counts and section-level degree distributions."""
    n = len(centroids_um)
    if partition_mode == "section_global":
        partitions = [np.arange(n, dtype=np.int64)]
    elif partition_mode == "fov_partitioned":
        partitions = [
            np.flatnonzero(fov_ids == fov).astype(np.int64)
            for fov in sorted(np.unique(fov_ids).tolist())
        ]
    else:
        raise ValueError(f"Unknown partition mode {partition_mode!r}.")

    results = {}
    for graph_name, method, cap_um in e4.GRAPH_SCALE_LADDER:
        degree = np.zeros(n, dtype=np.int64)
        undirected_edges = 0
        cross_fov_edges = 0
        failed_components = 0
        for indices in partitions:
            local_pairs, failures = e4._make_pairs(
                centroids_um[indices], method, cap_um
            )
            failed_components += failures
            if not len(local_pairs):
                continue
            global_pairs = indices[local_pairs]
            degree[indices] = np.bincount(local_pairs.ravel(), minlength=len(indices))
            undirected_edges += int(len(global_pairs))
            if partition_mode == "section_global":
                cross_fov_edges += int(
                    np.sum(fov_ids[global_pairs[:, 0]] != fov_ids[global_pairs[:, 1]])
                )
        if int(degree.sum()) != 2 * undirected_edges:
            raise AssertionError(f"Degree sum does not match edge count for {graph_name}.")
        quantiles = np.quantile(degree, (0.0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0))
        results[graph_name] = {
            "n_undirected_edges": int(undirected_edges),
            "n_directed_edges": int(2 * undirected_edges),
            "n_cross_fov_edges": int(cross_fov_edges),
            "n_isolated_nodes": int(np.sum(degree == 0)),
            "isolated_node_fraction": float(np.mean(degree == 0)),
            "mean_degree": float(degree.mean()),
            "degree_min": int(quantiles[0]),
            "degree_p25": float(quantiles[1]),
            "degree_median": float(quantiles[2]),
            "degree_p75": float(quantiles[3]),
            "degree_p90": float(quantiles[4]),
            "degree_p95": float(quantiles[5]),
            "degree_p99": float(quantiles[6]),
            "degree_max": int(quantiles[7]),
            "n_delaunay_failed_components": int(failed_components),
        }
    return results


def load_crosswalk() -> dict[str, str]:
    folds = pd.read_csv(FOLDS, dtype=str)
    if not {"section", "tumour"}.issubset(folds.columns):
        raise ValueError("folds.csv must map section to tumour.")
    if folds["section"].duplicated().any():
        raise ValueError("folds.csv contains duplicate section mappings.")
    return dict(zip(folds["section"], folds["tumour"]))


def python_scalar(value):
    if isinstance(value, np.generic):
        return value.item()
    return value


def assemble_profile(
    obs: pd.DataFrame,
    cell_ids: list[str],
    crosswalk: dict[str, str],
    metadata: dict,
) -> tuple[pd.DataFrame, dict]:
    obs = obs.copy()
    obs["sample_id"] = obs["sample_id"].astype(str)
    obs["fov"] = obs["fov"].astype(str)
    sections = sorted(obs["sample_id"].unique().tolist())
    if len(sections) != 16:
        raise ValueError(f"Expected 16 PDAC sections; found {len(sections)}.")
    if set(sections) != set(crosswalk):
        raise ValueError(
            f"folds.csv crosswalk mismatch; missing={sorted(set(sections)-set(crosswalk))}, "
            f"extra={sorted(set(crosswalk)-set(sections))}."
        )
    n_tumours = len(set(crosswalk.values()))
    if n_tumours != 13:
        raise ValueError(f"Expected 13 independent tumours; found {n_tumours}.")

    profile_records = []
    section_audits = {}
    section_fov_counts = {}
    for section in sections:
        indices = np.flatnonzero(obs["sample_id"].to_numpy() == section)
        section_obs = obs.iloc[indices]
        px = section_obs[["CenterX_global_px", "CenterY_global_px"]].to_numpy(dtype=np.float64)
        xy = px * COSMX_UM_PER_PX
        section_ids = np.full(len(indices), section, dtype=object)
        patient_ids = np.full(len(indices), crosswalk[section], dtype=object)
        fov_ids = section_obs["fov"].to_numpy(dtype=str)
        section_cell_ids = [cell_ids[index] for index in indices]
        xy, duplicate_info = audit_and_jitter_duplicates(xy, section_cell_ids)
        section_audits[section] = duplicate_info
        section_fov_counts[section] = {
            str(fov): int(count)
            for fov, count in section_obs["fov"].value_counts().sort_index().items()
        }
        print(
            f"[{section}] cells={len(indices):,} FOVs={len(np.unique(fov_ids))} "
            f"duplicate_groups={duplicate_info['n_duplicate_coordinate_groups']} "
            f"extra_duplicate_cells={duplicate_info['n_duplicate_excess_cells']} "
            f"jittered={duplicate_info['n_jittered_cells']}"
        )

        profile_by_mode = {}
        topology_by_mode = {}
        for mode in PARTITION_MODES:
            fov_arg = fov_ids if mode == "fov_partitioned" else None
            profiled = e4.profile_section_graphs(
                xy,
                FEATURE_COUNT,
                patient_ids=patient_ids,
                section_ids=section_ids,
                fov_ids=fov_arg,
                component_ids=np.full(len(indices), "section_component_0", dtype=object),
            )
            if len(profiled) != len(e4.GRAPH_SCALE_LADDER):
                raise AssertionError(f"Unexpected scale count in {section}/{mode}.")
            profile_by_mode[mode] = profiled.set_index("graph")
            topology_by_mode[mode] = degree_topology(xy, fov_ids, mode)

        global_topology = topology_by_mode["section_global"]
        fov_topology = topology_by_mode["fov_partitioned"]
        for graph_name, _, _ in e4.GRAPH_SCALE_LADDER:
            global_stats = global_topology[graph_name]
            fov_stats = fov_topology[graph_name]
            global_edges = global_stats["n_undirected_edges"]
            within_global = global_edges - global_stats["n_cross_fov_edges"]
            fov_edges = fov_stats["n_undirected_edges"]
            if graph_name.startswith("radius_") and fov_edges != within_global:
                raise AssertionError(f"Radius FOV edge accounting mismatch for {section}/{graph_name}.")
            for mode in PARTITION_MODES:
                profiled_row = profile_by_mode[mode].loc[graph_name]
                topology = topology_by_mode[mode][graph_name]
                if int(profiled_row["n_undirected_edges"]) != topology["n_undirected_edges"]:
                    raise AssertionError(
                        f"Profiler/topology edge mismatch for {section}/{mode}/{graph_name}: "
                        f"{profiled_row['n_undirected_edges']} != {topology['n_undirected_edges']}."
                    )
                if int(profiled_row["n_isolated_nodes"]) != topology["n_isolated_nodes"]:
                    raise AssertionError(f"Profiler/topology isolate mismatch for {section}/{mode}/{graph_name}.")
                row = {key: python_scalar(value) for key, value in profiled_row.to_dict().items()}
                row.update(topology)
                partition_sizes = (
                    [len(indices)]
                    if mode == "section_global"
                    else [int(np.sum(fov_ids == fov)) for fov in np.unique(fov_ids)]
                )
                within_partition_pairs = sum(size * (size - 1) / 2 for size in partition_sizes)
                row.update({
                    "graph": graph_name,
                    "section": section,
                    "tumour": crosswalk[section],
                    "partition_mode": mode,
                    "n_cells": int(len(indices)),
                    "n_fovs": int(len(np.unique(fov_ids))),
                    "partition_aware_graph_density": (
                        float(topology["n_undirected_edges"] / within_partition_pairs)
                        if within_partition_pairs else 0.0
                    ),
                    "n_cells_in_section": int(len(indices)),
                    "n_fovs_in_section": int(len(np.unique(fov_ids))),
                    "n_fov_partitioned_edges": int(fov_edges),
                    "n_section_global_edges": int(global_edges),
                    "n_section_global_cross_fov_edges": int(global_stats["n_cross_fov_edges"]),
                    "section_global_cross_fov_edge_fraction": (
                        float(global_stats["n_cross_fov_edges"] / global_edges)
                        if global_edges else 0.0
                    ),
                    "n_section_global_within_fov_edges": int(within_global),
                    "fov_partition_edge_delta_vs_global_within_fov": int(fov_edges - within_global),
                    "fov_partition_total_edge_delta_vs_section_global": int(fov_edges - global_edges),
                    "n_duplicate_coordinate_groups": duplicate_info["n_duplicate_coordinate_groups"],
                    "n_duplicate_excess_cells": duplicate_info["n_duplicate_excess_cells"],
                    "n_duplicate_pairs": duplicate_info["n_duplicate_pairs"],
                    "n_jittered_cells": duplicate_info["n_jittered_cells"],
                    "max_deterministic_jitter_um": duplicate_info["max_jitter_um"],
                })
                profile_records.append(row)

    profile = pd.DataFrame(profile_records)
    expected_rows = 16 * len(PARTITION_MODES) * len(e4.GRAPH_SCALE_LADDER)
    if len(profile) != expected_rows:
        raise AssertionError(f"Expected {expected_rows} profile rows; found {len(profile)}.")
    return profile, {
        "section_duplicate_audit": section_audits,
        "section_fov_counts": section_fov_counts,
        "n_sections": len(sections),
        "n_tumours": n_tumours,
        "n_cells": int(len(obs)),
    }


def summarize_profile(profile: pd.DataFrame, audit: dict, metadata: dict, digest: str) -> dict:
    scales = []
    for graph_name, method, cap_um in e4.GRAPH_SCALE_LADDER:
        scale_rows = profile[profile["graph"] == graph_name]
        by_mode = {}
        for mode in PARTITION_MODES:
            rows = scale_rows[scale_rows["partition_mode"] == mode]
            worst_gpu = rows.loc[rows["gpu_minimum_input_bytes"].idxmax()]
            worst_ram = rows.loc[rows["ram_minimum_input_bytes"].idxmax()]
            by_mode[mode] = {
                "total_undirected_edges": int(rows["n_undirected_edges"].sum()),
                "total_directed_edges": int(rows["n_directed_edges"].sum()),
                "total_isolated_nodes": int(rows["n_isolated_nodes"].sum()),
                "median_section_isolate_fraction": float(rows["isolated_node_fraction"].median()),
                "max_section_isolate_fraction": float(rows["isolated_node_fraction"].max()),
                "median_section_degree_median": float(rows["degree_median"].median()),
                "max_section_degree_p95": float(rows["degree_p95"].max()),
                "max_section_degree": int(rows["degree_max"].max()),
                "worst_gpu_section": str(worst_gpu["section"]),
                "worst_gpu_input_bytes": int(worst_gpu["gpu_minimum_input_bytes"]),
                "worst_gpu_status": str(worst_gpu["gpu_budget_status"]),
                "worst_ram_section": str(worst_ram["section"]),
                "worst_ram_input_bytes": int(worst_ram["ram_minimum_input_bytes"]),
                "worst_ram_status": str(worst_ram["ram_budget_status"]),
                "max_profiled_section_cells": int(rows["n_cells"].max()),
            }
        global_rows = scale_rows[scale_rows["partition_mode"] == "section_global"]
        fov_rows = scale_rows[scale_rows["partition_mode"] == "fov_partitioned"]
        cross = global_rows["n_section_global_cross_fov_edges"]
        scales.append({
            "graph": graph_name,
            "construction": method,
            "cap_um": float(cap_um),
            "by_partition_mode": by_mode,
            "section_global_cross_fov_edges": int(cross.sum()),
            "sections_with_cross_fov_edges": int((cross > 0).sum()),
            "max_section_cross_fov_edges": int(cross.max()),
            "section_global_edges_total": int(global_rows["n_undirected_edges"].sum()),
            "fov_partitioned_edges_total": int(fov_rows["n_undirected_edges"].sum()),
            "fov_partition_total_edge_delta": int(
                fov_rows["n_undirected_edges"].sum()
                - global_rows["n_undirected_edges"].sum()
            ),
            "mean_section_cross_fov_fraction": float(
                global_rows["section_global_cross_fov_edge_fraction"].mean()
            ),
        })
    duplicate_groups = sum(
        row["n_duplicate_coordinate_groups"]
        for row in audit["section_duplicate_audit"].values()
    )
    duplicate_extras = sum(
        row["n_duplicate_excess_cells"]
        for row in audit["section_duplicate_audit"].values()
    )
    return {
        "schema_version": "1",
        "input": {
            "path": str(INPUT.relative_to(ROOT)),
            "sha256": digest,
            **metadata,
            "fov_column": "obs['fov']",
            "section_column": "obs['sample_id']",
            "tumour_crosswalk": str(FOLDS.relative_to(ROOT)),
            "n_sections": audit["n_sections"],
            "n_tumours": audit["n_tumours"],
            "section_cell_counts": profile[
                profile["partition_mode"] == "section_global"
            ][["section", "tumour", "n_nodes", "n_fovs"]]
            .drop_duplicates()
            .rename(columns={"n_nodes": "n_cells"})
            .sort_values("section")
            .to_dict("records"),
            "section_fov_cell_counts": audit["section_fov_counts"],
        },
        "coordinate_handling": {
            "conversion": "global_centroid_um = global_px * 0.18",
            "duplicates_by_section": audit["section_duplicate_audit"],
            "total_duplicate_coordinate_groups": int(duplicate_groups),
            "total_duplicate_excess_cells": int(duplicate_extras),
            "cells_dropped": 0,
            "deterministic_duplicate_handling": (
                "Exact duplicates are retained and separated in stable cell-ID order "
                "by successive nextafter ULPs on x; every affected section records "
                "group/cell/pair counts and maximum displacement."
            ),
        },
        "graph_protocol": {
            "scale_ladder": [
                {"graph": name, "construction": method, "cap_um": float(cap)}
                for name, method, cap in e4.GRAPH_SCALE_LADDER
            ],
            "feature_count": FEATURE_COUNT,
            "section_global": (
                "One graph group per section; cross-FOV edges are allowed and counted. "
                "No expression matrix is read."
            ),
            "fov_partitioned": (
                "Graph groups are section x FOV; edges cannot cross FOV boundaries."
            ),
            "component_handling": (
                "No segmentation-derived tissue-component IDs are in the supplied schema; "
                "each section or FOV is treated as one component. Large empty-space bridges "
                "are therefore a limitation of the section-global sensitivity."
            ),
            "edge_index": "symmetric PyG-style COO, int64, two directed entries per undirected edge",
            "csr": "SciPy float32 CSR, exact data/indices/indptr buffer bytes",
        },
        "memory_budgets": {
            "gpu_vram_limit_bytes": e4.LOCAL_VRAM_LIMIT_BYTES,
            "cpu_ram_limit_bytes": e4.LOCAL_RAM_LIMIT_BYTES,
            "gpu_estimate": "edge_index + float32 features; exact listed input arrays only",
            "ram_estimate": "CSR + edge_index + float32 features; lower bound",
            "status_scope": (
                "PASS_GRAPH_INPUTS_ONLY means listed arrays fit the numeric limit, "
                "not that training fits. Model weights, activations, gradients, optimizer "
                "state, runtime overhead and copies are excluded."
            ),
        },
        "fov_boundary_impact": {
            "definition": (
                "Exact cross-FOV edges in each section-global graph; additionally compares "
                "the fov-partitioned graph against global within-FOV edges. For radius "
                "graphs, these counts must agree; Delaunay and kNN may change within-FOV "
                "edges when recomputed under partitioning."
            ),
            "per_scale": scales,
        },
        "runtime_seconds": None,
        "execution_constraints": {
            "cpu_only": True,
            "training_performed": False,
            "gpu_or_colab_requested": False,
            "dependencies_installed": False,
            "backed_ann_data_X_accessed": False,
        },
    }


def main() -> None:
    started = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    digest = file_sha256(INPUT)
    if digest != EXPECTED_SHA256:
        raise ValueError(f"PDAC h5ad SHA-256 mismatch: expected {EXPECTED_SHA256}, got {digest}.")
    obs, cell_ids, metadata = read_metadata_only()
    crosswalk = load_crosswalk()
    print(
        f"Backed metadata read: {metadata['shape'][0]:,} cells x "
        f"{metadata['shape'][1]:,} variables; X untouched; "
        f"{metadata['n_base_features']} Base features."
    )
    profile, audit = assemble_profile(obs, cell_ids, crosswalk, metadata)
    summary = summarize_profile(profile, audit, metadata, digest)
    summary["runtime_seconds"] = round(time.perf_counter() - started, 3)

    if profile["n_cross_partition_edges"].ne(0).any():
        raise AssertionError("Profiler returned a cross-partition edge.")
    if profile["edge_index_bytes_int64"].ne(
        profile["n_directed_edges"] * 2 * np.dtype(np.int64).itemsize
    ).any():
        raise AssertionError("PyG edge_index byte count is inconsistent.")
    if profile["feature_matrix_bytes_float32"].ne(
        profile["n_cells"] * FEATURE_COUNT * np.dtype(np.float32).itemsize
    ).any():
        raise AssertionError("Feature-matrix byte count is inconsistent.")
    if len(profile) != 16 * 2 * 8:
        raise AssertionError(f"Unexpected profile row count: {len(profile)}.")

    profile.to_csv(CSV_OUT, index=False)
    with JSON_OUT.open("w", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
    print(
        f"Wrote {CSV_OUT.relative_to(ROOT)} ({CSV_OUT.stat().st_size:,} bytes) "
        f"and {JSON_OUT.relative_to(ROOT)} ({JSON_OUT.stat().st_size:,} bytes)."
    )
    print(f"Profiled {len(profile)} rows in {summary['runtime_seconds']:.1f} s.")
    for row in summary["fov_boundary_impact"]["per_scale"]:
        print(
            f"  {row['graph']}: global_edges={row['section_global_edges_total']:,}; "
            f"fov_edges={row['fov_partitioned_edges_total']:,}; "
            f"cross_fov={row['section_global_cross_fov_edges']:,}"
        )


if __name__ == "__main__":
    main()
