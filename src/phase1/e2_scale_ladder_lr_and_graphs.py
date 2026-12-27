"""E2: CPU-only graph-topology sensitivity, Xenium LR screen and ROI exports."""

from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp
from scipy.ndimage import distance_transform_edt
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, QhullError, cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "matched_ccc_baseline"))
import dyadic_ccc as dc  # noqa: E402

BREAST_DIR = ROOT / "data" / "raw" / "10x_xenium_breast"
PDAC_CROP = ROOT / "results" / "pdac" / "phase4" / "benchmark_crop_cells.csv"
OUT_DIR = ROOT / "results" / "phase1_e2"
N_PERMS = 200
SEED = 42
TILE_UM = 100.0
GRID_UM = 5.0
SUPPORT_BUFFER_UM = 20.0
SAMPLE_STEP_UM = 15.0
ROI_HALF_WIDTH_UM = 130.0

LR_PAIRS = [
    ("CXCL12", "CXCR4"),
    ("PTN", "SDC4"),
    ("CD86", "CTLA4"),
    ("CD274", "PDCD1"),
]
FOCAL_TYPES = ("epithelial", "fibroblast", "immune")
MARKERS = {
    "epithelial": ("EPCAM", "KRT8", "KRT18", "KRT19", "KRT5", "KRT14"),
    "fibroblast": ("COL1A1", "COL1A2", "DCN", "LUM", "ACTA2", "PDGFRA"),
    "immune": (
        "PTPRC", "CD74", "HLA-DRA", "LYZ", "CD3E", "CD8A", "TRAC",
        "CD68", "CD163", "CD79A", "MS4A1",
    ),
    "endothelial": ("PECAM1", "VWF", "EMCN", "KDR"),
}
GRAPH_CONFIGS = (
    ("delaunay_capped_20um", "delaunay", 20.0),
    ("radius_20um", "radius", 20.0),
    ("radius_30um", "radius", 30.0),
    ("radius_40um", "radius", 40.0),
    ("radius_65um", "radius", 65.0),
    ("radius_100um", "radius", 100.0),
    ("radius_150um", "radius", 150.0),
    ("knn6_capped_50um", "knn", 50.0),
)
NULL_MODES = ("global_label", "within_type_expr", "within_type_tile_expr")
BREAST_TYPES = ("epithelial", "fibroblast", "immune", "other")
BREAST_FOCAL_PAIRS = [
    (s, r, ligand, receptor)
    for ligand, receptor in LR_PAIRS
    for s in FOCAL_TYPES
    for r in FOCAL_TYPES
]
PDAC_IMMUNE = frozenset(("T_cell", "myeloid", "B_plasma", "mast"))
VERDICTS = (
    "SUPPORTED",
    "EXPLAINED_BY_ABUNDANCE",
    "EXPLAINED_BY_SPILLOVER",
    "EXPLAINED_BY_ZONATION",
    "NO_SIGNAL",
    "NOT_TESTABLE",
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_breast() -> dict:
    """Read and validate the raw Xenium matrix and assign cells to transcript FOVs."""
    cells = pd.read_csv(BREAST_DIR / "cells.csv.gz")
    with h5py.File(BREAST_DIR / "cell_feature_matrix.h5", "r") as store:
        matrix = store["matrix"]
        barcodes = matrix["barcodes"].asstr()[:]
        if not np.array_equal(barcodes, cells["cell_id"].to_numpy()):
            raise ValueError("Xenium matrix barcodes do not match cells.csv.gz order.")
        is_gene = matrix["features/feature_type"].asstr()[:] == "Gene Expression"
        gene_names = matrix["features/name"].asstr()[:][is_gene].tolist()
        counts = sp.csc_matrix(
            (
                matrix["data"][:],
                matrix["indices"][:],
                matrix["indptr"][:],
            ),
            shape=matrix["shape"][:],
        ).T[:, is_gene].tocsr()

    totals = np.asarray(counts.sum(axis=1)).ravel()
    if not np.array_equal(totals, cells["transcript_counts"].to_numpy()):
        raise ValueError("Raw Xenium matrix totals do not match cells.csv.gz.")
    keep = totals >= 10
    if int(keep.sum()) != 7163:
        raise ValueError(f"Expected 7,163 Xenium cells at total_counts >= 10; got {keep.sum()}.")
    cells = cells.loc[keep].reset_index(drop=True)
    counts = counts[keep]
    xy = cells[["x_centroid", "y_centroid"]].to_numpy(dtype=np.float64)
    if not np.isfinite(xy).all() or not (cells["cell_area"].to_numpy() > 0).all():
        raise ValueError("Xenium QC-retained cells contain invalid coordinates or cell areas.")

    transcript_pairs = pq.read_table(
        BREAST_DIR / "transcripts.parquet", columns=["cell_id", "fov_name"]
    ).to_pandas()
    fov_counts = transcript_pairs.groupby(["cell_id", "fov_name"], observed=True).size().unstack(fill_value=0)
    fov_names = []
    for cell_id in cells["cell_id"]:
        if cell_id not in fov_counts.index:
            fov_names.append("FOV_UNKNOWN")
            continue
        row = fov_counts.loc[cell_id]
        top = row.index[row.to_numpy() == row.to_numpy().max()].tolist()
        fov_names.append(top[0] if len(top) == 1 else "FOV_OVERLAP_AMBIGUOUS")

    experiment = json.loads((BREAST_DIR / "experiment.xenium").read_text())
    import zarr

    with zarr.ZipStore(str(BREAST_DIR / "cells.zarr.zip"), mode="r") as store:
        zgroup = zarr.open_group(store)
        units = zgroup.attrs.get("spatial_units")
        zxy = np.asarray(zgroup["cell_summary"][:, :2], dtype=np.float64)[keep]
    if units not in ("microns", "um", "µm") or not np.allclose(zxy, xy, atol=1e-6):
        raise ValueError(f"Xenium coordinate units/order check failed: units={units!r}.")

    genes = np.asarray(gene_names, dtype=str)
    gene_index = {gene: i for i, gene in enumerate(gene_names)}
    missing_lr = sorted({g for pair in LR_PAIRS for g in pair} - set(gene_names))
    if missing_lr:
        raise ValueError(f"Xenium panel is missing requested LR genes: {missing_lr}")

    raw_lr = np.column_stack([
        counts[:, gene_index[gene]].toarray().ravel() for gene in sorted({g for p in LR_PAIRS for g in p})
    ]).astype(np.float64)
    lr_genes = sorted({g for p in LR_PAIRS for g in p})

    norm = counts.astype(np.float64).multiply(
        (1e4 / np.maximum(totals[keep], 1))[:, None]
    ).tocsr()
    log_norm = np.log1p(norm.toarray())
    score_columns = {}
    for label, markers in MARKERS.items():
        present = [gene_index[g] for g in markers if g in gene_index]
        if present:
            score_columns[label] = log_norm[:, present].mean(axis=1)
    if not score_columns:
        raise ValueError("No lineage markers from the configured Xenium panel are present.")
    score_names = list(score_columns)
    score_matrix = np.column_stack([score_columns[name] for name in score_names])
    best = score_matrix.argmax(axis=1)
    best_score = score_matrix[np.arange(len(best)), best]
    breast_labels = np.asarray(score_names, dtype=object)[best]
    breast_labels[best_score <= 0] = "other"
    breast_labels[breast_labels == "endothelial"] = "other"

    coords_by_fov = {}
    for fov in sorted(set(fov_names)):
        ids = np.flatnonzero(np.asarray(fov_names) == fov)
        if fov not in ("FOV_UNKNOWN", "FOV_OVERLAP_AMBIGUOUS"):
            coords_by_fov[fov] = {
                "n_cells": int(len(ids)),
                "bbox_um": [
                    float(xy[ids, 0].min()), float(xy[ids, 1].min()),
                    float(xy[ids, 0].max()), float(xy[ids, 1].max()),
                ],
            }
    return {
        "cohort": "breast_xenium",
        "cell_ids": cells["cell_id"].astype(str).to_numpy(),
        "xy": xy,
        "fov": np.asarray(fov_names, dtype=object),
        "labels": breast_labels.astype(str),
        "counts": counts,
        "genes": genes,
        "lr_genes": lr_genes,
        "X_lr": raw_lr,
        "fov_summary": coords_by_fov,
        "coordinate_units": units,
        "experiment": experiment,
        "n_valid_cells": int(len(cells)),
        "n_fov_ambiguous": int(np.sum(np.asarray(fov_names) == "FOV_OVERLAP_AMBIGUOUS")),
        "n_fov_unknown": int(np.sum(np.asarray(fov_names) == "FOV_UNKNOWN")),
        "median_cell_area_um2": float(cells["cell_area"].median()),
        "nearest_neighbor_median_um": float(np.median(
            cKDTree(xy).query(xy, k=2)[0][:, 1]
        )),
    }


def read_pdac() -> dict:
    crop = pd.read_csv(PDAC_CROP)
    required = {"cell_id", "x_um", "y_um", "cell_type_marker"}
    if not required.issubset(crop.columns):
        raise ValueError(f"PDAC crop is missing required columns: {required - set(crop.columns)}")
    if crop["cell_id"].duplicated().any() or crop[["x_um", "y_um"]].duplicated().any():
        raise ValueError("PDAC crop contains duplicate cell IDs or coordinates.")
    xy = crop[["x_um", "y_um"]].to_numpy(dtype=np.float64)
    if not np.isfinite(xy).all():
        raise ValueError("PDAC crop has invalid coordinates.")
    return {
        "cohort": "pdac_u5a_crop",
        "cell_ids": crop["cell_id"].astype(str).to_numpy(),
        "xy": xy,
        "fov": np.full(len(crop), "U5-a", dtype=object),
        "labels": crop["cell_type_marker"].astype(str).to_numpy(),
        "counts": None,
        "genes": np.array([], dtype=str),
        "lr_genes": [],
        "X_lr": None,
        "fov_summary": {
            "U5-a": {
                "n_cells": int(len(crop)),
                "bbox_um": [
                    float(xy[:, 0].min()), float(xy[:, 1].min()),
                    float(xy[:, 0].max()), float(xy[:, 1].max()),
                ],
            }
        },
        "coordinate_units": "um (source columns x_um/y_um)",
        "n_valid_cells": int(len(crop)),
        "n_fov_ambiguous": 0,
        "n_fov_unknown": 0,
    }


def support_grid(xy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    origin = np.floor(xy.min(axis=0) / GRID_UM) * GRID_UM - GRID_UM
    shape_xy = np.ceil((xy.max(axis=0) - origin) / GRID_UM).astype(int) + 2
    occupancy = np.zeros((shape_xy[1], shape_xy[0]), dtype=bool)
    ix = np.floor((xy[:, 0] - origin[0]) / GRID_UM).astype(int)
    iy = np.floor((xy[:, 1] - origin[1]) / GRID_UM).astype(int)
    occupancy[iy, ix] = True
    distance = distance_transform_edt(~occupancy) * GRID_UM
    return origin, distance


def supported_pairs(
    xy: np.ndarray,
    pairs: np.ndarray,
    origin: np.ndarray,
    distance: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    if len(pairs) == 0:
        return np.empty((0, 2), dtype=np.int64), np.empty(0, dtype=np.float64)
    pairs = np.asarray(pairs, dtype=np.int64)
    pairs = np.sort(pairs, axis=1)
    pairs = np.unique(pairs, axis=0)
    lengths = np.linalg.norm(xy[pairs[:, 0]] - xy[pairs[:, 1]], axis=1)
    valid = np.ones(len(pairs), dtype=bool)
    steps = np.maximum(1, np.ceil(lengths / SAMPLE_STEP_UM).astype(np.int64))
    for start in range(0, len(pairs), 50000):
        stop = min(start + 50000, len(pairs))
        p = pairs[start:stop]
        nstep = steps[start:stop]
        okay = np.ones(len(p), dtype=bool)
        delta = xy[p[:, 1]] - xy[p[:, 0]]
        for step in range(1, int(nstep.max())):
            use = nstep > step
            if not use.any():
                continue
            frac = (step / nstep[use])[:, None]
            sample = xy[p[use, 0]] + delta[use] * frac
            ix = np.floor((sample[:, 0] - origin[0]) / GRID_UM).astype(int)
            iy = np.floor((sample[:, 1] - origin[1]) / GRID_UM).astype(int)
            inside = (
                (ix >= 0) & (ix < distance.shape[1])
                & (iy >= 0) & (iy < distance.shape[0])
            )
            local_ok = np.zeros(len(sample), dtype=bool)
            local_ok[inside] = distance[iy[inside], ix[inside]] <= SUPPORT_BUFFER_UM
            okay[use] &= local_ok
        valid[start:stop] = okay
    return pairs[valid], lengths[valid]


def candidate_pairs(xy: np.ndarray, method: str, cap_um: float) -> np.ndarray:
    if len(xy) < 2:
        return np.empty((0, 2), dtype=np.int64)
    if method == "radius":
        return cKDTree(xy).query_pairs(cap_um, output_type="ndarray")
    if method == "delaunay":
        try:
            simplices = Delaunay(xy).simplices
        except QhullError as exc:
            raise ValueError(f"Delaunay triangulation failed for a tissue FOV: {exc}") from exc
        pairs = np.concatenate(
            (simplices[:, [0, 1]], simplices[:, [1, 2]], simplices[:, [0, 2]]),
            axis=0,
        )
        pairs = np.unique(np.sort(pairs, axis=1), axis=0)
        lengths = np.linalg.norm(xy[pairs[:, 0]] - xy[pairs[:, 1]], axis=1)
        return pairs[lengths <= cap_um]
    if method == "knn":
        rows, cols, distances = dc.build_knn_graph(xy, k=6)
        keep = distances <= cap_um
        return np.unique(np.sort(np.column_stack((rows[keep], cols[keep])), axis=1), axis=0)
    raise ValueError(f"Unknown graph construction method: {method}")


def build_graphs(cohort: dict) -> dict[str, dict]:
    xy = cohort["xy"]
    fov = cohort["fov"]
    valid_fovs = [
        f for f in sorted(set(fov.tolist()))
        if f not in ("FOV_UNKNOWN", "FOV_OVERLAP_AMBIGUOUS")
    ]
    graphs = {}
    for graph_name, method, cap_um in GRAPH_CONFIGS:
        edge_parts, distance_parts = [], []
        for fov_name in valid_fovs:
            global_indices = np.flatnonzero(fov == fov_name)
            local_xy = xy[global_indices]
            pairs = candidate_pairs(local_xy, method, cap_um)
            origin, support = support_grid(local_xy)
            pairs, distances = supported_pairs(local_xy, pairs, origin, support)
            if len(pairs):
                edge_parts.append(global_indices[pairs])
                distance_parts.append(distances)
        if edge_parts:
            edges = np.concatenate(edge_parts).astype(np.int64)
            distances = np.concatenate(distance_parts).astype(np.float64)
        else:
            edges = np.empty((0, 2), dtype=np.int64)
            distances = np.empty(0, dtype=np.float64)
        graphs[graph_name] = {
            "method": method,
            "cap_um": cap_um,
            "edges": edges,
            "distances": distances,
            "rows": np.concatenate((edges[:, 0], edges[:, 1])).astype(np.int64),
            "cols": np.concatenate((edges[:, 1], edges[:, 0])).astype(np.int64),
            "directed_distances": np.concatenate((distances, distances)).astype(np.float64),
        }
    return graphs


def is_immune(label: str, cohort_name: str) -> bool:
    if cohort_name == "pdac_u5a_crop":
        return label in PDAC_IMMUNE
    return label == "immune"


def topology_table(cohorts: list[dict], graph_sets: list[dict[str, dict]]) -> pd.DataFrame:
    records = []
    for cohort, graph_map in zip(cohorts, graph_sets):
        labels, xy, fov = cohort["labels"], cohort["xy"], cohort["fov"]
        for graph_name, graph in graph_map.items():
            edges = graph["edges"]
            if len(edges):
                left = labels[edges[:, 0]]
                right = labels[edges[:, 1]]
                immune_left = np.asarray([is_immune(x, cohort["cohort"]) for x in left])
                immune_right = np.asarray([is_immune(x, cohort["cohort"]) for x in right])
                if cohort["cohort"] == "pdac_u5a_crop":
                    tumor_mask = labels == "epithelial_ductal_tumor"
                    caf_mask = labels == "CAF_fibroblast"
                else:
                    tumor_mask = labels == "epithelial"
                    caf_mask = labels == "fibroblast"
                tumor_immune = (
                    (tumor_mask[edges[:, 0]] & immune_right)
                    | (tumor_mask[edges[:, 1]] & immune_left)
                )
                caf_immune = (
                    (caf_mask[edges[:, 0]] & immune_right)
                    | (caf_mask[edges[:, 1]] & immune_left)
                )
                cross_fov = fov[edges[:, 0]] != fov[edges[:, 1]]
                edge_d = graph["distances"]
            else:
                tumor_immune = caf_immune = np.zeros(0, dtype=bool)
                cross_fov = np.zeros(0, dtype=bool)
                edge_d = np.empty(0, dtype=np.float64)
            adj = sp.csr_matrix(
                (np.ones(2 * len(edges)), (graph["rows"], graph["cols"])),
                shape=(len(xy), len(xy)),
            )
            n_components, component_labels = connected_components(adj, directed=False)
            component_sizes = np.bincount(component_labels)
            records.append({
                "cohort": cohort["cohort"],
                "graph": graph_name,
                "construction": graph["method"],
                "cap_um": graph["cap_um"],
                "support_grid_um": GRID_UM,
                "support_buffer_um": SUPPORT_BUFFER_UM,
                "n_cells": int(len(xy)),
                "n_fovs_or_sections": int(len(set(fov.tolist()) - {"FOV_UNKNOWN", "FOV_OVERLAP_AMBIGUOUS"})),
                "n_fov_ambiguous_or_unknown_cells": int(
                    np.isin(fov, ["FOV_UNKNOWN", "FOV_OVERLAP_AMBIGUOUS"]).sum()
                ),
                "n_undirected_edges": int(len(edges)),
                "n_directed_edges": int(2 * len(edges)),
                "n_components": int(n_components),
                "n_isolated_cells": int(np.sum(np.asarray(adj.sum(axis=1)).ravel() == 0)),
                "largest_component_cells": int(component_sizes.max()) if len(component_sizes) else 0,
                "median_edge_distance_um": float(np.median(edge_d)) if len(edge_d) else np.nan,
                "p90_edge_distance_um": float(np.quantile(edge_d, 0.9)) if len(edge_d) else np.nan,
                "max_edge_distance_um": float(edge_d.max()) if len(edge_d) else np.nan,
                "n_tumor_immune_edges": int(tumor_immune.sum()),
                "n_caf_immune_edges": int(caf_immune.sum()),
                "n_cross_fov_edges": int(cross_fov.sum()),
                "component_policy": "FOV/section isolated; sampled straight-edge tissue-support mask",
            })
    return pd.DataFrame(records)


def breast_lr_table(cohort: dict, graphs: dict[str, dict]) -> pd.DataFrame:
    records = []
    label_codes, types = dc.encode_labels(cohort["labels"], BREAST_TYPES)
    gene_pos = {gene: i for i, gene in enumerate(cohort["lr_genes"])}
    fov_names = sorted(
        f for f in set(cohort["fov"].tolist())
        if f not in ("FOV_UNKNOWN", "FOV_OVERLAP_AMBIGUOUS")
    )
    for graph_name, graph in graphs.items():
        for fov_index, fov_name in enumerate(fov_names):
            nodes = np.flatnonzero(cohort["fov"] == fov_name)
            node_map = np.full(len(cohort["xy"]), -1, dtype=np.int64)
            node_map[nodes] = np.arange(len(nodes), dtype=np.int64)
            if len(graph["edges"]):
                keep = (cohort["fov"][graph["edges"][:, 0]] == fov_name) & (
                    cohort["fov"][graph["edges"][:, 1]] == fov_name
                )
                edge = graph["edges"][keep]
                distances = graph["distances"][keep]
                local_edges = node_map[edge]
            else:
                local_edges = np.empty((0, 2), dtype=np.int64)
                distances = np.empty(0, dtype=np.float64)
            directed_rows = np.concatenate((local_edges[:, 0], local_edges[:, 1]))
            directed_cols = np.concatenate((local_edges[:, 1], local_edges[:, 0]))
            directed_dist = np.concatenate((distances, distances))
            setup = dc.prepare_dyadic_setup(
                cohort["X_lr"][nodes],
                cohort["lr_genes"],
                LR_PAIRS,
                directed_rows,
                directed_cols,
                directed_dist,
                compatibility="product",
                kernel="uniform",
            )
            interactions = BREAST_FOCAL_PAIRS
            for mode in NULL_MODES:
                result, _, meta = dc.run_null_test(
                    label_codes[nodes],
                    len(types),
                    types,
                    setup,
                    interactions,
                    null_mode=mode,
                    n_perms=N_PERMS,
                    seed=SEED + fov_index,
                    xy=cohort["xy"][nodes] if mode == "within_type_tile_expr" else None,
                    tile_size_um=TILE_UM,
                )
                result["cohort"] = cohort["cohort"]
                result["fov_name"] = fov_name
                result["graph"] = graph_name
                result["null_mode"] = mode
                result["n_perms"] = N_PERMS
                result["seed"] = SEED + fov_index
                result["tile_size_um"] = TILE_UM if mode == "within_type_tile_expr" else np.nan
                result["n_cells_in_fov"] = len(nodes)
                result["n_sender_cells"] = [
                    int(np.sum(cohort["labels"][nodes] == row.sender)) for row in result.itertuples()
                ]
                result["n_receiver_cells"] = [
                    int(np.sum(cohort["labels"][nodes] == row.receiver)) for row in result.itertuples()
                ]
                result["n_ligand_detected_sender_cells"] = [
                    int(np.sum(
                        (cohort["labels"][nodes] == row.sender)
                        & (cohort["X_lr"][nodes, gene_pos[row.ligand]] > 0)
                    )) for row in result.itertuples()
                ]
                result["n_receptor_detected_receiver_cells"] = [
                    int(np.sum(
                        (cohort["labels"][nodes] == row.receiver)
                        & (cohort["X_lr"][nodes, gene_pos[row.receptor]] > 0)
                    )) for row in result.itertuples()
                ]
                result["null_metadata_json"] = json.dumps(meta, sort_keys=True)
                records.append(result)
            print(
                f"  LR {graph_name}, {fov_name}: {len(local_edges):,} unique edges; "
                f"{len(interactions)} axes/pairs"
            )
    if not records:
        raise ValueError("No breast FOVs were available for the LR screen.")
    out = pd.concat(records, ignore_index=True)
    for mode in NULL_MODES:
        mode_mask = out["null_mode"] == mode
        for metric in ("comp", "matched_exact", "edge", "ratio"):
            pcol = f"{metric}_p_plus1"
            qcol = f"{metric}_q_bh"
            out.loc[mode_mask, qcol] = dc.bh_fdr(out.loc[mode_mask, pcol].to_numpy())
            out.loc[mode_mask, f"{metric}_sig"] = (
                out.loc[mode_mask, qcol].to_numpy() < 0.05
            )

    key_cols = ["cohort", "fov_name", "graph", "sender", "receiver", "ligand", "receptor"]
    verdict_rows = []
    for key, sub in out.groupby(key_cols, sort=False):
        modes = {row.null_mode: row for row in sub.itertuples(index=False)}
        g, w, t = (
            modes["global_label"],
            modes["within_type_expr"],
            modes["within_type_tile_expr"],
        )
        if (
            g.n_qualifying_edges < 10
            or g.n_ligand_detected_sender_cells == 0
            or g.n_receptor_detected_receiver_cells == 0
            or not np.isfinite(g.ratio_obs)
        ):
            verdict = "NOT_TESTABLE"
            detail = "Fewer than 10 directed qualifying edges, absent focal expression, or undefined Q."
        elif w.ratio_q_bh < 0.05 and t.ratio_q_bh < 0.05 and t.ratio_obs > 1:
            verdict = "SUPPORTED"
            detail = "Q>1 survives both within-type expression and within-type/tile nulls; spatial enrichment is not proof of signaling."
        elif w.ratio_q_bh < 0.05 and t.ratio_q_bh >= 0.05:
            verdict = "EXPLAINED_BY_ZONATION"
            detail = "Q is enriched under within-type expression shuffling but not after expression is constrained within 100-um tiles."
        elif (
            (g.matched_exact_q_bh < 0.05 or g.edge_q_bh < 0.05)
            and w.ratio_q_bh >= 0.05
            and t.ratio_q_bh >= 0.05
        ):
            verdict = "EXPLAINED_BY_ABUNDANCE"
            detail = "Global-label M_exact or E is elevated without Q enrichment under the expression/tile controls."
        else:
            verdict = "NO_SIGNAL"
            detail = "No family-adjusted evidence of spatial Q enrichment or global-label M_exact/E elevation."
        if verdict not in VERDICTS:
            raise AssertionError(f"Unexpected breast verdict: {verdict}")
        verdict_rows.append((*key, verdict, detail))
    verdict_frame = pd.DataFrame(
        verdict_rows,
        columns=key_cols + ["verdict", "verdict_detail"],
    )
    out = out.merge(verdict_frame, on=key_cols, how="left", validate="many_to_one")
    out["spillover_caveat"] = (
        "No independent optical/transcript-spillover measurement is available; "
        "within-type expression null is a control, not proof of absent spillover."
    )
    out["independence_caveat"] = (
        "Two FOVs are nested within one specimen and are not independent patients; "
        "marker-derived cell classes are proxies."
    )
    return out


def pdac_verdict_for_tumour(
    tumour: str,
    null_name: str,
    tumour_scores: dict[tuple[str, str], pd.Series],
) -> tuple[str, str]:
    q_block = tumour_scores.get((tumour, "block200"))
    q_global = tumour_scores.get((tumour, "global"))
    block_q_sig = bool(q_block is not None and q_block.get("Q_sig", False))
    global_q_sig = bool(q_global is not None and q_global.get("Q_sig", False))
    if block_q_sig:
        return (
            "NOT_TESTABLE",
            "Q survives the block200 audit in this tumour, but calibration power is only 0.49 for a planted 2x contact effect; this is not validated proximity-specific communication.",
        )
    if global_q_sig and not block_q_sig:
        return (
            "EXPLAINED_BY_ZONATION",
            "Global-label Q significance does not survive the 200-um block null for this tumour.",
        )
    same = tumour_scores.get((tumour, null_name))
    if same is not None and (same.get("E_sig", False) or same.get("M_sig", False)):
        return (
            "EXPLAINED_BY_ABUNDANCE",
            "E or M_exact is elevated without family-adjusted Q enrichment under the corresponding audit null.",
        )
    return "NO_SIGNAL", "No family-adjusted E, M_exact or Q signal is recorded for this tumour/null."


def pdac_consolidation() -> pd.DataFrame:
    base_dir = ROOT / "results" / "pdac"
    radius_path = base_dir / "phase3" / "mendeley_pdac_smi__U5-a_radius_sensitivity_headline_pair.csv"
    tumour_path = base_dir / "v3_phase1" / "tumour_level_headline_by_null.csv"
    section_path = base_dir / "v3_phase1" / "headline_by_null.csv"
    bootstrap_path = base_dir / "v3_phase3" / "Q_block_bootstrap_by_section.csv"
    calibration_path = base_dir / "v3_phase2" / "calibration_table.csv"

    radius = pd.read_csv(radius_path)
    focus = (
        (radius["sender"] == "CAF_fibroblast")
        & (radius["receiver"] == "T_cell")
        & (radius["ligand"] == "CXCL12")
        & (radius["receptor"] == "CXCR4")
    )
    radius = radius.loc[focus].sort_values("radius_um")
    if len(radius) != 8:
        raise ValueError(f"Expected 8 U5-a CXCL12-CXCR4 radius rows; found {len(radius)}.")

    tumour = pd.read_csv(tumour_path)
    tumour = tumour[
        (tumour["annotation"] == "author_mapped")
        & tumour["null"].isin(["global", "block200"])
        & tumour["score"].isin(["E", "M", "Q"])
    ].copy()
    if tumour.empty:
        raise ValueError("No verified multi-tumour author_mapped PDAC rows were found.")
    tumour["sig_bh"] = tumour["tumour_q_bh"] < 0.05

    score_lookup: dict[tuple[str, str], dict] = {}
    records = []
    for (tumour_id, null_name), block in tumour.groupby(["tumour", "null"], sort=True):
        score_rows = {row.score: row for row in block.itertuples(index=False)}
        status = {
            score: bool(getattr(score_rows.get(score), "sig_bh", False))
            for score in ("E", "M", "Q")
        }
        score_lookup[(str(tumour_id), str(null_name))] = {
            "E_sig": status["E"], "M_sig": status["M"], "Q_sig": status["Q"],
        }
    for row in tumour.itertuples(index=False):
        verdict, detail = pdac_verdict_for_tumour(
            str(row.tumour), str(row.null), score_lookup
        )
        records.append({
            "record_type": "multi_tumour_v3",
            "source_file": str(tumour_path.relative_to(ROOT)),
            "annotation": row.annotation,
            "null": row.null,
            "score": row.score,
            "tumour": str(row.tumour),
            "n_sections": int(row.n_sections),
            "sections": row.sections,
            "statistic_observed": float(row.tumour_mean_obs),
            "statistic_mean_z": float(row.tumour_mean_z),
            "tumour_p_fisher": float(row.tumour_p_fisher),
            "tumour_q_bh": float(row.tumour_q_bh),
            "n_edges_total": int(row.n_edges_total),
            "n_tumours_in_audit": int(tumour["tumour"].nunique()),
            "verdict": verdict,
            "verdict_detail": detail,
        })

    n_q_global = int((
        (tumour["score"] == "Q") & (tumour["null"] == "global") & tumour["sig_bh"]
    ).sum())
    n_q_block = int((
        (tumour["score"] == "Q") & (tumour["null"] == "block200") & tumour["sig_bh"]
    ).sum())
    n_e_block = int((
        (tumour["score"] == "E") & (tumour["null"] == "block200") & tumour["sig_bh"]
    ).sum())
    n_m_block = int((
        (tumour["score"] == "M") & (tumour["null"] == "block200") & tumour["sig_bh"]
    ).sum())

    calibration = pd.read_csv(calibration_path)
    def calibration_power(scenario: str, effect: float) -> float:
        row = calibration[
            (calibration["section"] == "U5-a")
            & (calibration["null"] == "block200")
            & (calibration["score"] == "Q")
            & (calibration["scenario"] == scenario)
            & np.isclose(pd.to_numeric(calibration["effect"]), effect)
        ]
        if row.empty:
            return np.nan
        return float(row["rate_p05"].mean())

    bootstrap = pd.read_csv(bootstrap_path)
    bootstrap = bootstrap[
        (bootstrap["annotation"] == "author_mapped")
        & (bootstrap["sender"] == "CAF_fibroblast")
        & (bootstrap["receiver"] == "T_cell")
        & (bootstrap["ligand"] == "CXCL12")
        & (bootstrap["receptor"] == "CXCR4")
    ].copy()
    if len(bootstrap) != 16:
        raise ValueError(f"Expected 16 PDAC section bootstrap rows; found {len(bootstrap)}.")
    n_ci_above_one = int(bootstrap["ci_excludes_1"].sum())
    n_ci_tumours = int(bootstrap.loc[bootstrap["ci_excludes_1"], "tumour"].nunique())
    power_f2 = calibration_power("proximity", 2.0)
    zonation_fpr_f15 = calibration_power("zonation", 1.5)

    for row in radius.itertuples(index=False):
        records.append({
            "record_type": "U5a_radius_sensitivity",
            "source_file": str(radius_path.relative_to(ROOT)),
            "annotation": "author_mapped",
            "null": "global_label (source table)",
            "score": "Q=E/M_exact",
            "scale": "radius",
            "radius_um": float(row.radius_um),
            "sender": row.sender,
            "receiver": row.receiver,
            "ligand": row.ligand,
            "receptor": row.receptor,
            "tumour": "004",
            "n_qualifying_edges": int(row.n_qualifying_edges),
            "edge_obs": float(row.edge_obs),
            "matched_exact_obs": float(row.matched_obs),
            "ratio_obs": float(row.ratio_obs),
            "ratio_q_bh": float(row.ratio_q_bh),
            "n_perms": int(row.ratio_n_null_valid),
            "multi_tumours_in_v3": int(tumour["tumour"].nunique()),
            "multi_tumour_Q_global_bh_sig": n_q_global,
            "multi_tumour_Q_block200_bh_sig": n_q_block,
            "multi_tumour_E_block200_bh_sig": n_e_block,
            "multi_tumour_M_block200_bh_sig": n_m_block,
            "Q_bootstrap_sections_ci_above_1": n_ci_above_one,
            "Q_bootstrap_tumours_ci_above_1": n_ci_tumours,
            "block200_Q_power_proximity_f2_U5a": power_f2,
            "block200_Q_zonation_FPR_f1_5_U5a": zonation_fpr_f15,
            "verdict": "NOT_TESTABLE",
            "verdict_detail": (
                "U5-a radius sensitivity uses a global-label null; it has no "
                "scale-matched within-type expression/tile null or independent "
                "spillover measurement, so it cannot adjudicate proximity-specific "
                "communication."
            ),
        })

    section = pd.read_csv(section_path)
    section = section[
        (section["annotation"] == "author_mapped")
        & (section["sender"] == "CAF_fibroblast")
        & (section["receiver"] == "T_cell")
        & (section["ligand"] == "CXCL12")
        & (section["receptor"] == "CXCR4")
        & section["null"].isin(["global", "block200"])
    ]
    for row in bootstrap.itertuples(index=False):
        if row.ci_excludes_1:
            verdict = "NOT_TESTABLE"
            detail = (
                "The tile-bootstrap Q interval is above 1, but section-level calibration "
                "and spatial statistic alone cannot establish proximity-specific communication."
            )
        else:
            verdict = "NO_SIGNAL"
            detail = "The section-level 100-um tile-bootstrap interval includes Q=1."
        records.append({
            "record_type": "Q_block_bootstrap_section",
            "source_file": str(bootstrap_path.relative_to(ROOT)),
            "annotation": row.annotation,
            "null": "block200 (paired v3 audit)",
            "score": "Q=E/M_exact; 100-um tile bootstrap",
            "section": row.section,
            "tumour": str(row.tumour),
            "sender": row.sender,
            "receiver": row.receiver,
            "ligand": row.ligand,
            "receptor": row.receptor,
            "n_qualifying_edges": int(row.n_edges),
            "edge_obs": float(row.E_obs),
            "matched_exact_obs": float(row.M_obs),
            "ratio_obs": float(row.Q_obs),
            "Q_ci_low": float(row.Q_ci_low),
            "Q_ci_high": float(row.Q_ci_high),
            "Q_ci_excludes_1": bool(row.ci_excludes_1),
            "n_tumours_in_audit": int(tumour["tumour"].nunique()),
            "Q_bootstrap_sections_ci_above_1": n_ci_above_one,
            "Q_bootstrap_tumours_ci_above_1": n_ci_tumours,
            "block200_Q_power_proximity_f2_U5a": power_f2,
            "block200_Q_zonation_FPR_f1_5_U5a": zonation_fpr_f15,
            "verdict": verdict,
            "verdict_detail": detail,
        })
    if not records:
        raise ValueError("PDAC consolidation did not produce any source-grounded rows.")
    result = pd.DataFrame(records)
    result["spillover_power_caveat"] = (
        "No independent optical-spillover assay is present in these tables. "
        "The v3 calibration found block200 Q power 0.49 for a planted 2x contact "
        "effect in U5-a; low-power sections and limited sensitivity preclude "
        "a negative or causal claim."
    )
    result["no_pdac_expression_in_crop"] = True
    result["provenance_note"] = (
        "PDAC rows are copied/aggregated only from the listed verified CSVs; "
        "the 8k-cell crop supplies geometry/labels but no expression matrix."
    )
    return result


def pair_type_match(a: str, b: str, cohort_name: str) -> bool:
    if cohort_name == "pdac_u5a_crop":
        return (
            (a == "epithelial_ductal_tumor" and b in PDAC_IMMUNE)
            or (b == "epithelial_ductal_tumor" and a in PDAC_IMMUNE)
            or (a == "CAF_fibroblast" and b in PDAC_IMMUNE)
            or (b == "CAF_fibroblast" and a in PDAC_IMMUNE)
        )
    return (
        (a == "epithelial" and b == "immune")
        or (b == "epithelial" and a == "immune")
        or (a == "fibroblast" and b == "immune")
        or (b == "fibroblast" and a == "immune")
    )


def roi_candidates(
    cohort: dict,
    graph_map: dict[str, dict],
    role: str,
    fov_name: str,
) -> list[dict]:
    xy, labels = cohort["xy"], cohort["labels"]
    eligible = np.flatnonzero(cohort["fov"] == fov_name)
    if len(eligible) == 0:
        return []
    local_xy = xy[eligible]
    lo = local_xy.min(axis=0) + ROI_HALF_WIDTH_UM
    hi = local_xy.max(axis=0) - ROI_HALF_WIDTH_UM
    if np.any(lo > hi):
        return []
    xs = np.arange(lo[0], hi[0] + 1e-6, 50.0)
    ys = np.arange(lo[1], hi[1] + 1e-6, 50.0)
    if len(xs) == 0:
        xs = np.array([(lo[0] + hi[0]) / 2])
    if len(ys) == 0:
        ys = np.array([(lo[1] + hi[1]) / 2])
    centers = np.array([(x, y) for x in xs for y in ys], dtype=np.float64)

    if cohort["cohort"] == "pdac_u5a_crop":
        tumor_name, caf_name = "epithelial_ductal_tumor", "CAF_fibroblast"
    else:
        tumor_name, caf_name = "epithelial", "fibroblast"
    immune_mask = np.asarray([is_immune(x, cohort["cohort"]) for x in labels])
    tree = cKDTree(xy[eligible])
    radius20 = graph_map["radius_20um"]
    cross = radius20["edges"]
    if len(cross):
        cross_keep = np.asarray([
            pair_type_match(labels[i], labels[j], cohort["cohort"])
            for i, j in cross
        ])
        cross = cross[cross_keep]
    results = []
    for center in centers:
        local_outer = tree.query_ball_point(center, ROI_HALF_WIDTH_UM)
        outer = eligible[np.asarray(local_outer, dtype=np.int64)]
        displacement = xy[outer] - center
        squared = np.sum(displacement * displacement, axis=1)
        core = outer[squared <= 65.0**2]
        shell = outer[(squared > 65.0**2) & (squared <= ROI_HALF_WIDTH_UM**2)]
        n_tumor_core = int(np.sum(labels[core] == tumor_name))
        n_caf_shell = int(np.sum(labels[shell] == caf_name))
        n_immune_core = int(immune_mask[core].sum())
        n_immune_shell = int(immune_mask[shell].sum())
        n_t_core = int(np.sum(labels[core] == "T_cell"))
        n_myeloid_core = int(np.sum(labels[core] == "myeloid"))
        if len(cross):
            in_core = np.zeros(len(xy), dtype=bool)
            in_core[core] = True
            contact_count = int((in_core[cross[:, 0]] & in_core[cross[:, 1]]).sum())
        else:
            contact_count = 0
        if role == "excluded":
            criteria = (
                n_tumor_core >= 20
                and n_caf_shell >= 5
                and n_immune_shell >= 1
                and n_immune_core <= max(1, int(0.05 * n_tumor_core))
            )
            score = n_tumor_core + 2 * n_caf_shell + n_immune_shell - 8 * n_immune_core
        elif role == "infiltrated":
            criteria = n_tumor_core >= 20 and n_immune_core >= 2 and contact_count >= 1
            score = n_tumor_core + 3 * n_immune_core + 10 * contact_count
        else:
            counts = cohort.get("counts")
            gene_pos = {gene: i for i, gene in enumerate(cohort["genes"])}
            cxcl12 = gene_pos.get("CXCL12")
            cxcr4 = gene_pos.get("CXCR4")
            fibro_core = core[labels[core] == caf_name]
            immune_core = core[immune_mask[core]]
            n_cxcl12_fib = (
                int(np.sum(counts[fibro_core, cxcl12].toarray().ravel() > 0))
                if cxcl12 is not None else 0
            )
            n_cxcr4_immune = (
                int(np.sum(counts[immune_core, cxcr4].toarray().ravel() > 0))
                if cxcr4 is not None else 0
            )
            n_epithelial = int(np.sum(labels[outer] == tumor_name))
            n_fibroblast = int(np.sum(labels[outer] == caf_name))
            n_immune = int(immune_mask[outer].sum())
            criteria = (
                n_epithelial > 0 and n_fibroblast > 0 and n_immune > 0
                and n_cxcl12_fib > 0 and n_cxcr4_immune > 0
            )
            score = (
                min(n_epithelial, n_fibroblast, n_immune)
                + 2 * n_cxcl12_fib + 2 * n_cxcr4_immune
            )
        results.append({
            "center": center,
            "fov_name": fov_name,
            "score": float(score),
            "criteria_met": bool(criteria),
            "outer": outer,
            "core": core,
            "shell": shell,
            "n_tumor_core": n_tumor_core,
            "n_caf_shell": n_caf_shell,
            "n_immune_core": n_immune_core,
            "n_immune_shell": n_immune_shell,
            "n_t_core": n_t_core,
            "n_myeloid_core": n_myeloid_core,
            "n_contact_edges": contact_count,
            **({
                "n_epithelial": n_epithelial,
                "n_fibroblast": n_fibroblast,
                "n_immune": n_immune,
                "n_cxcl12_positive_fibroblasts": n_cxcl12_fib,
                "n_cxcr4_positive_immune": n_cxcr4_immune,
            } if role == "interface" else {}),
        })
    passing = [r for r in results if r["criteria_met"]]
    return sorted(passing or results, key=lambda r: (-r["score"], tuple(r["center"])))


def choose_roi(
    candidates: list[dict],
    excluded_centers: list[np.ndarray] | None = None,
) -> dict | None:
    excluded_centers = excluded_centers or []
    for candidate in candidates:
        if all(
            np.linalg.norm(candidate["center"] - center) >= 2 * ROI_HALF_WIDTH_UM
            for center in excluded_centers
        ):
            return candidate
    return candidates[0] if candidates else None


def export_roi(
    cohort: dict,
    graph_map: dict[str, dict],
    name: str,
    role: str,
    fov_name: str,
    candidate: dict | None,
) -> dict:
    caveat = (
        "Exploratory geometry candidate only; not a validated immune-exclusion/infiltration state. "
        "Edges represent centroid-distance proximity, not confirmed ligand-receptor communication."
    )
    if candidate is None:
        return {
            "roi_name": name,
            "status": "not_found",
            "candidate_role": role,
            "caveat": caveat,
            "nodes": [],
            "edges": [],
        }
    xy, labels = cohort["xy"], cohort["labels"]
    if cohort["cohort"] == "breast_xenium":
        tumor_name, caf_name = "epithelial", "fibroblast"
    else:
        tumor_name, caf_name = "epithelial_ductal_tumor", "CAF_fibroblast"
    center = candidate["center"]
    global_nodes = np.flatnonzero(
        (cohort["fov"] == fov_name)
        & (np.abs(xy[:, 0] - center[0]) <= ROI_HALF_WIDTH_UM)
        & (np.abs(xy[:, 1] - center[1]) <= ROI_HALF_WIDTH_UM)
    )
    node_lookup = {int(index): pos for pos, index in enumerate(global_nodes)}
    breast_gene_cols = {
        gene: i for i, gene in enumerate(cohort.get("genes", []))
    }
    nodes = []
    for index in global_nodes:
        if cohort["cohort"] == "breast_xenium":
            highlights = {
                gene: int(cohort["counts"][index, breast_gene_cols[gene]])
                for gene in sorted(set(g for pair in LR_PAIRS for g in pair))
                if gene in breast_gene_cols
            }
        else:
            highlights = {}
        nodes.append({
            "cell_id": str(cohort["cell_ids"][index]),
            "x_um": float(xy[index, 0]),
            "y_um": float(xy[index, 1]),
            "cell_type": str(labels[index]),
            "highlight_expr": highlights,
            "highlight_expr_units": "raw counts" if cohort["cohort"] == "breast_xenium" else "not available",
        })

    roi_edges = []
    for graph_name, distance_class, lower, upper in (
        ("radius_20um", "physical_proximity_proxy_le_20um", -np.inf, 20.0),
        ("radius_65um", "extended_distance_candidate_20_65um", 20.0, 65.0),
    ):
        graph = graph_map[graph_name]
        selected = []
        for (a, b), distance in zip(graph["edges"], graph["distances"]):
            if (
                int(a) in node_lookup and int(b) in node_lookup
                and lower < distance <= upper
                and pair_type_match(labels[a], labels[b], cohort["cohort"])
            ):
                selected.append({
                    "source_cell_id": str(cohort["cell_ids"][a]),
                    "target_cell_id": str(cohort["cell_ids"][b]),
                    "source_node_index": int(node_lookup[int(a)]),
                    "target_node_index": int(node_lookup[int(b)]),
                    "distance_um": float(distance),
                    "edge_class": distance_class,
                    "graph": graph_name,
                })
        roi_edges.extend(selected)

    detail = {
        "n_nodes": int(len(nodes)),
        "n_tumor": int(np.sum(labels[global_nodes] == tumor_name)),
        "n_t_or_immune": int(np.sum([
            is_immune(str(label), cohort["cohort"]) for label in labels[global_nodes]
        ])),
        "n_caf_or_fib": int(np.sum(labels[global_nodes] == caf_name)),
        "n_tumor_in_roi": int(np.sum(labels[global_nodes] == tumor_name)),
        "n_t_or_immune_in_roi": int(np.sum([
            is_immune(str(label), cohort["cohort"]) for label in labels[global_nodes]
        ])),
        "n_caf_or_fib_in_roi": int(np.sum(labels[global_nodes] == caf_name)),
        "n_t_or_immune_core": candidate["n_immune_core"],
        "n_caf_or_fib_shell": candidate["n_caf_shell"],
        "n_epithelial_or_tumor_core": candidate["n_tumor_core"],
        "n_caf_shell": candidate["n_caf_shell"],
        "n_immune_core": candidate["n_immune_core"],
        "n_immune_shell": candidate["n_immune_shell"],
        "n_T_cells_core": candidate["n_t_core"],
        "n_myeloid_core": candidate["n_myeloid_core"],
        "n_focal_contact_proximity_edges_core": candidate["n_contact_edges"],
        "selection_score": candidate["score"],
        "selection_criteria_met": candidate["criteria_met"],
    }
    for key in (
        "n_epithelial", "n_fibroblast", "n_immune",
        "n_cxcl12_positive_fibroblasts", "n_cxcr4_positive_immune",
    ):
        if key in candidate:
            detail[key] = candidate[key]
    return {
        "roi_name": name,
        "status": "candidate_exported",
        "candidate_role": role,
        "cohort": cohort["cohort"],
        "fov_or_section": fov_name,
        "coordinate_units": cohort["coordinate_units"],
        "center_x_um": float(center[0]),
        "center_y_um": float(center[1]),
        "bbox_um": [
            float(center[0] - ROI_HALF_WIDTH_UM),
            float(center[1] - ROI_HALF_WIDTH_UM),
            float(center[0] + ROI_HALF_WIDTH_UM),
            float(center[1] + ROI_HALF_WIDTH_UM),
        ],
        "metrics": detail,
        "caveat": caveat,
        "edge_interpretation": (
            "Centroid proximity classes only: <=20 um and (20,65] um. "
            "These are not segmentation-boundary contact measurements or verified secreted signals."
        ),
        "nodes": nodes,
        "edges": roi_edges,
    }


def make_roi_export(
    breast: dict,
    breast_graphs: dict[str, dict],
    pdac: dict,
    pdac_graphs: dict[str, dict],
) -> dict:
    pdac_excluded = choose_roi(roi_candidates(pdac, pdac_graphs, "excluded", "U5-a"))
    exclusion_center = [pdac_excluded["center"]] if pdac_excluded is not None else []
    pdac_infiltrated = choose_roi(
        roi_candidates(pdac, pdac_graphs, "infiltrated", "U5-a"),
        excluded_centers=exclusion_center,
    )
    breast_candidates = []
    for fov_name in breast["fov_summary"]:
        breast_candidates.extend(
            roi_candidates(breast, breast_graphs, "interface", fov_name)
        )
    breast_interface = choose_roi(
        sorted(breast_candidates, key=lambda r: (-r["score"], tuple(r["center"])))
    )
    breast_fov = breast_interface["fov_name"] if breast_interface is not None else "FOV_UNKNOWN"
    return {
        "schema_version": "1",
        "seed": SEED,
        "roi_half_width_um": ROI_HALF_WIDTH_UM,
        "distance_classification": {
            "physical_proximity_proxy_le_20um": "centroid distance <=20 um; not boundary contact",
            "extended_distance_candidate_20_65um": "centroid distance >20 and <=65 um; not confirmed secretion",
        },
        "label_caveats": {
            "breast": "Coarse cell classes are inferred from panel expression markers; no independent cell-type labels are available.",
            "pdac": "Cell labels come from the verified phase4 crop; crop has no expression matrix.",
        },
        "rois": [
            export_roi(
                pdac, pdac_graphs, "pdac_immune_excluded_geometry_candidate",
                "immune_excluded_geometry_candidate", "U5-a", pdac_excluded,
            ),
            export_roi(
                pdac, pdac_graphs, "pdac_tumor_infiltrated_geometry_candidate",
                "tumor_infiltrated_geometry_candidate", "U5-a", pdac_infiltrated,
            ),
            export_roi(
                breast, breast_graphs, "breast_tumor_fibroblast_immune_interface",
                "epithelial_fibroblast_immune_interface", breast_fov, breast_interface,
            ),
        ],
    }


def main() -> None:
    started = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("Loading and validating Xenium and PDAC inputs...")
    breast = read_breast()
    pdac = read_pdac()
    cohorts = [breast, pdac]
    print(
        f"  Xenium: {breast['n_valid_cells']:,} cells; FOVs "
        f"{ {k: v['n_cells'] for k, v in breast['fov_summary'].items()} }; "
        f"{breast['n_fov_ambiguous']} ambiguous FOV assignments"
    )
    print(f"  PDAC crop: {pdac['n_valid_cells']:,} cells; no expression matrix")

    graph_sets = []
    for cohort in cohorts:
        print(f"Building tissue-supported graphs for {cohort['cohort']}...")
        graph_map = build_graphs(cohort)
        graph_sets.append(graph_map)
        for name, graph in graph_map.items():
            print(f"  {name}: {len(graph['edges']):,} undirected edges")

    print("Running the breast Xenium ligand-receptor null ladder on local CPU...")
    breast_lr = breast_lr_table(breast, graph_sets[0])
    topology = topology_table(cohorts, graph_sets)
    pdac_summary = pdac_consolidation()
    roi_export = make_roi_export(breast, graph_sets[0], pdac, graph_sets[1])
    roi_export["provenance"] = {
        "xenium_cells_csv_sha256": sha256(BREAST_DIR / "cells.csv.gz"),
        "xenium_matrix_sha256": sha256(BREAST_DIR / "cell_feature_matrix.h5"),
        "xenium_transcripts_sha256": sha256(BREAST_DIR / "transcripts.parquet"),
        "pdac_crop_sha256": sha256(PDAC_CROP),
        "xenium_retained_cells": breast["n_valid_cells"],
        "pdac_crop_cells": pdac["n_valid_cells"],
        "xenium_coordinate_units": breast["coordinate_units"],
        "xenium_fov_summary": breast["fov_summary"],
        "cell_classification": "mean log1p(CP10k) across available lineage marker sets; coarse proxy labels",
        "graph_parameters": {
            "graphs": [
                {"name": name, "method": method, "cap_um": cap}
                for name, method, cap in GRAPH_CONFIGS
            ],
            "tissue_support_grid_um": GRID_UM,
            "support_buffer_um": SUPPORT_BUFFER_UM,
            "line_sample_step_um": SAMPLE_STEP_UM,
            "cross_fov_edges": "prohibited",
        },
        "lr_parameters": {
            "compatibility": "product of raw Xenium counts",
            "null_modes": list(NULL_MODES),
            "n_permutations_each": N_PERMS,
            "seed": SEED,
            "tile_size_um": TILE_UM,
            "bh_family": "all FOV x sender/receiver x LR axis x graph-scale rows per null and score",
        },
        "runtime_seconds": round(time.perf_counter() - started, 3),
    }

    topology_path = OUT_DIR / "e2_graph_topology_sensitivity.csv"
    breast_path = OUT_DIR / "e2_breast_lr_scale_ladder_verdicts.csv"
    pdac_path = OUT_DIR / "e2_pdac_v3_consolidated_verdicts.csv"
    roi_path = OUT_DIR / "e2_roi_biological_graphs.json"
    topology.to_csv(topology_path, index=False)
    breast_lr.to_csv(breast_path, index=False)
    pdac_summary.to_csv(pdac_path, index=False)
    with roi_path.open("w", encoding="utf-8") as stream:
        json.dump(roi_export, stream, indent=2, allow_nan=False)
    print("Wrote E2 outputs:")
    for path in (topology_path, breast_path, pdac_path, roi_path):
        print(f"  {path.relative_to(ROOT)} ({path.stat().st_size:,} bytes)")
    print(f"Completed in {time.perf_counter() - started:.1f} s.")


if __name__ == "__main__":
    main()
