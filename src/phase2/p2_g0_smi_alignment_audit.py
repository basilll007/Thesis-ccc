#!/usr/bin/env python3
"""Read-only in-memory alignment, compartment, and contact audit for PDAC CosMx."""

from __future__ import annotations

import io
import json
import time
import zipfile
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from PIL import Image
from scipy.spatial import cKDTree
from skimage.measure import regionprops_table

ROOT = Path(__file__).resolve().parents[2]
ZIP_PATH = ROOT / "data/pdac/PDAC-SMI and co-culture dataset/SMI/SMI_raw.zip"
H5AD_PATH = ROOT / "data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad"
OUT_DIR = ROOT / "results/phase2_g0"
SUMMARY_OUT = OUT_DIR / "p2_g0_smi_alignment_summary.json"
ANATOMY_OUT = OUT_DIR / "p2_g0_compartment_anatomy_by_section.csv"
CONTACT_OUT = OUT_DIR / "p2_g0_membrane_vs_centroid_contacts.csv"

SECTIONS = ("U4-a", "U4-b", "U5-a")
REPRESENTATIVE_FOVS = {
    "U4-a": (1, 11, 20),
    "U4-b": (3, 12, 21),
    "U5-a": (1, 15, 24),
}
UM_PER_PX = 0.18
PIXEL_AREA_UM2 = UM_PER_PX**2
CENTROID_RADIUS_UM = 20.0
COMPARTMENT_NAMES = {0: "background", 1: "nucleus", 2: "membrane", 3: "cytoplasm"}
PAIR_GROUPS = ("Malignant-T_cell", "CAF-T_cell", "CAF-Macrophage")


def _native(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _native(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_native(item) for item in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def _cell_type_group(annotation: str) -> str:
    if annotation in {"CD4+ T", "CD8+ T", "Treg"}:
        return "T_cell"
    if annotation in {"Malignant", "CAF", "Macrophage", "Neutrophil"}:
        return annotation
    return "Other"


def _read_obs() -> tuple[pd.DataFrame, dict]:
    backed = ad.read_h5ad(H5AD_PATH, backed="r")
    try:
        required = {
            "sample_id", "fov", "CenterX_local_px", "CenterY_local_px",
            "CenterX_global_px", "CenterY_global_px", "Area", "annotation_majortypes",
        }
        missing = sorted(required - set(backed.obs.columns))
        if missing:
            raise ValueError(f"AnnData obs is missing required columns: {missing}.")
        obs = backed.obs.loc[backed.obs["sample_id"].isin(SECTIONS)].copy()
        shape = tuple(int(value) for value in backed.shape)
        obs_columns = [str(column) for column in backed.obs.columns]
    finally:
        backed.file.close()

    suffix = obs.index.astype(str).str.rsplit("_", n=1).str[-1]
    if not suffix.str.fullmatch(r"\d+").all():
        raise ValueError("Could not parse integer cell_ID suffixes from h5ad obs_names.")
    obs["cell_ID"] = suffix.astype(np.int64).to_numpy()
    obs["fov"] = pd.to_numeric(obs["fov"], errors="raise").astype(np.int64)
    obs["cell_type_group"] = obs["annotation_majortypes"].astype(str).map(_cell_type_group)
    obs["Area"] = pd.to_numeric(obs["Area"], errors="coerce")
    if obs.duplicated(["sample_id", "fov", "cell_ID"]).any():
        raise ValueError("AnnData has duplicate (section, fov, cell_ID) keys.")
    if not np.isfinite(obs[["CenterX_local_px", "CenterY_local_px"]].to_numpy(dtype=float)).all():
        raise ValueError("AnnData local centroids contain non-finite coordinates.")
    return obs, {
        "shape": list(shape),
        "obs_columns": obs_columns,
        "target_cells": int(len(obs)),
        "target_sections": list(SECTIONS),
        "X_accessed": False,
    }


def _zip_member_names(zf: zipfile.ZipFile) -> set[str]:
    return {info.filename for info in zf.infolist()}


def _section_mask_fovs(
    member_names: set[str], section: str, modality: str = "CellLabels"
) -> list[int]:
    prefix = f"SMI_images/{section}/{modality}/{modality}_F"
    return sorted({
        int(member[len(prefix):-4])
        for member in member_names
        if member.startswith(prefix) and member.endswith(".tif")
    })


def _read_mask(zf: zipfile.ZipFile, section: str, fov: int, modality: str) -> np.ndarray:
    member = f"SMI_images/{section}/{modality}/{modality}_F{fov:03d}.tif"
    try:
        payload = zf.read(member)
    except KeyError as exc:
        raise FileNotFoundError(f"Missing in-archive mask: {member}") from exc
    with Image.open(io.BytesIO(payload)) as image:
        result = np.array(image, copy=True)
    expected_dtype = np.dtype(np.uint16 if modality == "CellLabels" else np.uint8)
    if result.shape != (3648, 5472) or result.dtype != expected_dtype:
        raise ValueError(
            f"Unexpected {member} shape/dtype: {result.shape}/{result.dtype}; "
            f"expected (3648, 5472)/{expected_dtype}."
        )
    return result


def _metadata_fov_alignment(
    labels: np.ndarray,
    metadata: pd.DataFrame | None,
    fov: int,
) -> dict:
    if metadata is None:
        return {
            "n_metadata_csv_cells": None,
            "n_metadata_csv_ids_in_mask": None,
            "n_metadata_csv_ids_without_mask": None,
            "n_mask_ids_without_metadata_csv": None,
            "n_metadata_centroids_exact_pixel_match": None,
            "n_metadata_centroids_tested": None,
        }
    fov_metadata = metadata.loc[metadata["fov"] == fov]
    cell_ids = fov_metadata["cell_ID"].to_numpy(dtype=np.int64)
    height, width = labels.shape
    x = np.rint(fov_metadata["CenterX_local_px"].to_numpy(dtype=float)).astype(np.int64)
    y = height - 1 - np.rint(
        fov_metadata["CenterY_local_px"].to_numpy(dtype=float)
    ).astype(np.int64)
    in_bounds = (x >= 0) & (x < width) & (y >= 0) & (y < height)
    matched = np.zeros(len(fov_metadata), dtype=bool)
    matched[in_bounds] = labels[y[in_bounds], x[in_bounds]] == cell_ids[in_bounds]
    mask_ids = set(np.unique(labels).astype(int).tolist()) - {0}
    metadata_ids = set(cell_ids.astype(int).tolist())
    return {
        "n_metadata_csv_cells": int(len(fov_metadata)),
        "n_metadata_csv_ids_in_mask": int(len(metadata_ids & mask_ids)),
        "n_metadata_csv_ids_without_mask": int(len(metadata_ids - mask_ids)),
        "n_mask_ids_without_metadata_csv": int(len(mask_ids - metadata_ids)),
        "n_metadata_centroids_exact_pixel_match": int(matched.sum()),
        "n_metadata_centroids_tested": int(len(fov_metadata)),
    }


def _compare_metadata_csv(
    zf: zipfile.ZipFile, member_names: set[str], obs: pd.DataFrame, section: str
) -> tuple[dict, pd.DataFrame | None]:
    member = f"SMI_images/{section}/{section}_metadata_file.csv"
    section_obs = obs.loc[obs["sample_id"] == section]
    obs_keys = set(zip(section_obs["fov"].astype(int), section_obs["cell_ID"].astype(int)))
    if member not in member_names:
        return {
            "csv_member": member,
            "csv_available_in_zip": False,
            "n_h5ad_cells": len(section_obs),
            "n_h5ad_keys": len(obs_keys),
            "n_csv_rows": None,
            "n_csv_keys": None,
            "n_shared_keys": None,
            "h5ad_key_coverage_by_csv": None,
            "csv_key_coverage_by_h5ad": None,
            "n_csv_extra_keys": None,
            "n_h5ad_missing_from_csv": None,
            "n_duplicate_csv_keys": None,
            "n_shared_local_coordinate_mismatches": None,
        }, None

    with zf.open(member) as stream:
        csv = pd.read_csv(stream)
    required = {"fov", "cell_ID", "CenterX_local_px", "CenterY_local_px"}
    missing = sorted(required - set(csv.columns))
    if missing:
        raise ValueError(f"{member} is missing columns: {missing}.")
    csv["fov"] = pd.to_numeric(csv["fov"], errors="raise").astype(np.int64)
    csv["cell_ID"] = pd.to_numeric(csv["cell_ID"], errors="raise").astype(np.int64)
    if csv.duplicated(["fov", "cell_ID"]).any():
        raise ValueError(f"{member} has duplicate (fov, cell_ID) keys.")
    csv_keys = set(zip(csv["fov"].astype(int), csv["cell_ID"].astype(int)))
    shared = obs_keys & csv_keys

    h5ad_coordinates = section_obs[
        ["fov", "cell_ID", "CenterX_local_px", "CenterY_local_px"]
    ]
    merged = h5ad_coordinates.merge(
        csv[["fov", "cell_ID", "CenterX_local_px", "CenterY_local_px"]],
        on=["fov", "cell_ID"],
        how="inner",
        suffixes=("_h5ad", "_csv"),
        validate="one_to_one",
    )
    coordinate_mismatches = (
        (merged["CenterX_local_px_h5ad"] != merged["CenterX_local_px_csv"])
        | (merged["CenterY_local_px_h5ad"] != merged["CenterY_local_px_csv"])
    )
    n_shared = len(shared)
    check = {
        "csv_member": member,
        "csv_available_in_zip": True,
        "n_h5ad_cells": len(section_obs),
        "n_h5ad_keys": len(obs_keys),
        "n_csv_rows": int(len(csv)),
        "n_csv_keys": len(csv_keys),
        "n_shared_keys": n_shared,
        "h5ad_key_coverage_by_csv": n_shared / len(obs_keys) if obs_keys else 0.0,
        "csv_key_coverage_by_h5ad": n_shared / len(csv_keys) if csv_keys else 0.0,
        "n_csv_extra_keys": len(csv_keys - obs_keys),
        "n_h5ad_missing_from_csv": len(obs_keys - csv_keys),
        "n_duplicate_csv_keys": int(csv.duplicated(["fov", "cell_ID"]).sum()),
        "n_shared_local_coordinate_mismatches": int(coordinate_mismatches.sum()),
    }
    return check, csv[[
        "fov", "cell_ID", "CenterX_local_px", "CenterY_local_px"
    ]].copy()


def _encoded_pixel_counts(labels: np.ndarray, compartments: np.ndarray) -> np.ndarray:
    values = np.unique(compartments)
    if not set(int(value) for value in values).issubset(COMPARTMENT_NAMES):
        raise ValueError(f"Unexpected compartment labels: {values.tolist()}.")
    max_id = int(labels.max())
    encoded = labels.astype(np.int32) * 4 + compartments.astype(np.int32)
    return np.bincount(encoded.ravel(), minlength=(max_id + 1) * 4).reshape(max_id + 1, 4)


def _touching_border_counts(labels: np.ndarray) -> dict[tuple[int, int], int]:
    encoded_edges = []
    for left, right in (
        (labels[:, :-1], labels[:, 1:]),
        (labels[:-1, :], labels[1:, :]),
    ):
        different_cells = (left > 0) & (right > 0) & (left != right)
        if not different_cells.any():
            continue
        left_ids = left[different_cells].astype(np.int64)
        right_ids = right[different_cells].astype(np.int64)
        low = np.minimum(left_ids, right_ids)
        high = np.maximum(left_ids, right_ids)
        encoded_edges.append(low * 65536 + high)
    if not encoded_edges:
        return {}
    keys, counts = np.unique(np.concatenate(encoded_edges), return_counts=True)
    return {
        (int(key // 65536), int(key % 65536)): int(count)
        for key, count in zip(keys, counts)
    }


def _pair_group(type_a: str, type_b: str) -> str | None:
    pair = frozenset((type_a, type_b))
    for group in PAIR_GROUPS:
        if pair == frozenset(group.split("-")):
            return group
    return None


def _safe_ratio(numerator: int, denominator: int) -> float | None:
    return float(numerator / denominator) if denominator else None


def _contact_rows_for_fov(
    section: str,
    fov: int,
    labels: np.ndarray,
    section_obs: pd.DataFrame,
    cell_frame: pd.DataFrame,
) -> tuple[list[dict], dict[int, int]]:
    fov_obs = section_obs.loc[section_obs["fov"] == fov].copy()
    cell_ids = fov_obs["cell_ID"].to_numpy(dtype=np.int64)
    ids_to_row = {int(cell_id): index for index, cell_id in enumerate(cell_ids)}
    type_by_id = dict(zip(cell_ids, fov_obs["cell_type_group"].astype(str)))
    area_by_id = dict(zip(
        cell_frame["cell_ID"].astype(int),
        cell_frame["mask_area_px"].astype(float),
    ))
    height, width = labels.shape
    x = fov_obs["CenterX_local_px"].to_numpy(dtype=float)
    y = (height - 1) - fov_obs["CenterY_local_px"].to_numpy(dtype=float)
    xy_um = np.column_stack((x, y)) * UM_PER_PX
    predicted_index = cKDTree(xy_um).query_pairs(
        CENTROID_RADIUS_UM, output_type="ndarray"
    )
    if predicted_index.size:
        predicted_distances = np.linalg.norm(
            xy_um[predicted_index[:, 0]] - xy_um[predicted_index[:, 1]], axis=1
        )
        predicted_pairs = {
            tuple(sorted((int(cell_ids[a]), int(cell_ids[b])))): float(distance)
            for (a, b), distance in zip(predicted_index, predicted_distances)
        }
    else:
        predicted_pairs = {}

    raw_borders = _touching_border_counts(labels)
    true_borders = {
        pair: border
        for pair, border in raw_borders.items()
        if pair[0] in type_by_id and pair[1] in type_by_id
    }
    true_distances = {
        pair: float(np.linalg.norm(xy_um[ids_to_row[pair[0]]] - xy_um[ids_to_row[pair[1]]]))
        for pair in true_borders
    }
    predicted_groups = {
        pair: _pair_group(type_by_id[pair[0]], type_by_id[pair[1]])
        for pair in predicted_pairs
    }
    true_groups = {
        pair: _pair_group(type_by_id[pair[0]], type_by_id[pair[1]])
        for pair in true_borders
    }
    all_areas = np.asarray([area_by_id.get(int(cell_id), 0.0) for cell_id in cell_ids])
    small_threshold = float(np.median(all_areas)) if len(all_areas) else 0.0
    large_threshold = float(np.quantile(all_areas, 0.75)) if len(all_areas) else 0.0
    degrees = {int(cell_id): 0 for cell_id in cell_ids}
    for a, b in true_borders:
        degrees[a] += 1
        degrees[b] += 1
    degree_mean = float(np.mean(list(degrees.values()))) if degrees else 0.0
    degree_by_id = degrees

    def metric(pair_group: str) -> dict:
        pred = {
            pair for pair in predicted_pairs
            if pair_group == "All" or predicted_groups[pair] == pair_group
        }
        truth = {
            pair for pair in true_borders
            if pair_group == "All" or true_groups[pair] == pair_group
        }
        tp_pairs = pred & truth
        fp_pairs = pred - truth
        fn_pairs = truth - pred
        missed_gt20 = {
            pair for pair in fn_pairs
            if true_distances[pair] > CENTROID_RADIUS_UM
        }
        missed_large_gt20 = {
            pair for pair in missed_gt20
            if area_by_id.get(pair[0], 0.0) >= large_threshold
            or area_by_id.get(pair[1], 0.0) >= large_threshold
        }
        false_small = {
            pair for pair in fp_pairs
            if area_by_id.get(pair[0], 0.0) < small_threshold
            and area_by_id.get(pair[1], 0.0) < small_threshold
        }
        border_px = sum(true_borders[pair] for pair in truth)
        tp, fp, fn = len(tp_pairs), len(fp_pairs), len(fn_pairs)
        union = tp + fp + fn
        return {
            "section": section,
            "scope": "representative_fov",
            "fov": int(fov),
            "pair_group": pair_group,
            "n_h5ad_cells": int(len(fov_obs)),
            "n_true_touch_pairs": len(truth),
            "n_centroid_le20_pairs": len(pred),
            "n_true_positive": tp,
            "n_false_positive": fp,
            "n_false_negative": fn,
            "jaccard": _safe_ratio(tp, union),
            "precision": _safe_ratio(tp, tp + fp),
            "recall": _safe_ratio(tp, tp + fn),
            "n_missed_contacts_centroid_gt20um": len(missed_gt20),
            "n_missed_gt20um_with_large_cell": len(missed_large_gt20),
            "large_cell_area_threshold_px2_q75": large_threshold,
            "n_false_small_cell_noncontacts_le20um": len(false_small),
            "small_cell_area_threshold_px2_median": small_threshold,
            "shared_border_length_um_total": float(border_px * UM_PER_PX),
            "mean_shared_border_length_um": (
                float(border_px * UM_PER_PX / len(truth)) if truth else None
            ),
            "mean_true_contact_centroid_distance_um": (
                float(np.mean([true_distances[pair] for pair in truth])) if truth else None
            ),
            "physical_contact_degree_mean": degree_mean,
            "physical_contact_pairs_per_1000_cells": (
                float(1000 * len(true_borders) / len(fov_obs)) if len(fov_obs) else 0.0
            ),
        }

    rows = [metric("All"), *(metric(group) for group in PAIR_GROUPS)]
    return rows, degree_by_id


def _section_rollup(rows: list[dict], section: str) -> list[dict]:
    section_rows = [row for row in rows if row["section"] == section and row["scope"] == "representative_fov"]
    pooled = []
    for group in ("All", *PAIR_GROUPS):
        group_rows = [row for row in section_rows if row["pair_group"] == group]
        if not group_rows:
            continue
        tp = sum(row["n_true_positive"] for row in group_rows)
        fp = sum(row["n_false_positive"] for row in group_rows)
        fn = sum(row["n_false_negative"] for row in group_rows)
        truth_count = sum(row["n_true_touch_pairs"] for row in group_rows)
        pool = {
            "section": section,
            "scope": "all_representative_fovs",
            "fov": None,
            "pair_group": group,
            "n_h5ad_cells": sum(row["n_h5ad_cells"] for row in group_rows),
            "n_true_touch_pairs": truth_count,
            "n_centroid_le20_pairs": sum(row["n_centroid_le20_pairs"] for row in group_rows),
            "n_true_positive": tp,
            "n_false_positive": fp,
            "n_false_negative": fn,
            "jaccard": _safe_ratio(tp, tp + fp + fn),
            "precision": _safe_ratio(tp, tp + fp),
            "recall": _safe_ratio(tp, tp + fn),
            "n_missed_contacts_centroid_gt20um": sum(
                row["n_missed_contacts_centroid_gt20um"] for row in group_rows
            ),
            "n_missed_gt20um_with_large_cell": sum(
                row["n_missed_gt20um_with_large_cell"] for row in group_rows
            ),
            "large_cell_area_threshold_px2_q75": None,
            "n_false_small_cell_noncontacts_le20um": sum(
                row["n_false_small_cell_noncontacts_le20um"] for row in group_rows
            ),
            "small_cell_area_threshold_px2_median": None,
            "shared_border_length_um_total": sum(
                row["shared_border_length_um_total"] for row in group_rows
            ),
            "mean_shared_border_length_um": (
                sum(row["shared_border_length_um_total"] for row in group_rows) / truth_count
                if truth_count else None
            ),
            "mean_true_contact_centroid_distance_um": None,
            "physical_contact_degree_mean": (
                sum(row["physical_contact_degree_mean"] * row["n_h5ad_cells"] for row in group_rows)
                / sum(row["n_h5ad_cells"] for row in group_rows)
                if sum(row["n_h5ad_cells"] for row in group_rows) else 0.0
            ),
            "physical_contact_pairs_per_1000_cells": (
                1000 * truth_count / sum(row["n_h5ad_cells"] for row in group_rows)
                if sum(row["n_h5ad_cells"] for row in group_rows) else 0.0
            ),
        }
        pooled.append(pool)
    return pooled


def _aggregate_anatomy(
    cell_frames: list[pd.DataFrame], fov_stats: list[dict]
) -> tuple[pd.DataFrame, dict]:
    cells = pd.concat(cell_frames, ignore_index=True)
    cells["mask_area_um2"] = cells["mask_area_px"] * PIXEL_AREA_UM2
    cells["nucleus_um2"] = cells["nucleus_px"] * PIXEL_AREA_UM2
    cells["membrane_um2"] = cells["membrane_px"] * PIXEL_AREA_UM2
    cells["cytoplasm_um2"] = cells["cytoplasm_px"] * PIXEL_AREA_UM2
    cells["unclassified_inside_cell_um2"] = cells["compartment0_inside_cell_px"] * PIXEL_AREA_UM2
    cells["obs_to_mask_area_ratio"] = np.divide(
        cells["mask_area_px"].to_numpy(dtype=float),
        cells["obs_Area_px2"].to_numpy(dtype=float),
        out=np.full(len(cells), np.nan),
        where=cells["obs_Area_px2"].to_numpy(dtype=float) > 0,
    )
    for name in ("nucleus", "membrane", "cytoplasm"):
        cells[f"{name}_fraction_of_mask_area"] = np.divide(
            cells[f"{name}_px"].to_numpy(dtype=float),
            cells["mask_area_px"].to_numpy(dtype=float),
            out=np.full(len(cells), np.nan),
            where=cells["mask_area_px"].to_numpy(dtype=float) > 0,
        )

    fov_stats_frame = pd.DataFrame(fov_stats)
    rows = []
    measures = (
        "mask_area_um2", "nucleus_um2", "membrane_um2", "cytoplasm_um2",
        "unclassified_inside_cell_um2", "obs_Area_px2", "obs_to_mask_area_ratio",
        "nucleus_fraction_of_mask_area", "membrane_fraction_of_mask_area",
        "cytoplasm_fraction_of_mask_area", "solidity", "physical_contact_degree",
    )
    for (section, cell_type), group in cells.groupby(
        ["section", "cell_type_group"], observed=True, sort=True
    ):
        row = {
            "section": section,
            "cell_type": cell_type,
            "n_cells": int(len(group)),
            "n_solidity_cells_in_representative_fovs": int(group["solidity"].notna().sum()),
            "n_contact_degree_cells_in_representative_fovs": int(
                group["physical_contact_degree"].notna().sum()
            ),
        }
        for measure in measures:
            values = group[measure].dropna()
            row[f"mean_{measure}"] = float(values.mean()) if len(values) else None
            row[f"median_{measure}"] = float(values.median()) if len(values) else None
        rows.append(row)
    anatomy = pd.DataFrame(rows)

    section_qc = {}
    for section, group in fov_stats_frame.groupby("section", sort=True):
        total_pixels = int(group["total_pixels"].sum())
        metadata_available = group["n_metadata_csv_cells"].notna().any()
        section_qc[section] = {
            "n_profiled_fovs": int(len(group)),
            "n_h5ad_populated_fovs": int((group["n_h5ad_cells"] > 0).sum()),
            "n_mask_fovs_without_h5ad_cells": int((group["n_h5ad_cells"] == 0).sum()),
            "n_h5ad_cells": int(group["n_h5ad_cells"].sum()),
            "n_mask_labels": int(group["n_mask_labels"].sum()),
            "n_mask_labels_not_in_h5ad": int(group["n_mask_only_labels"].sum()),
            "n_h5ad_cells_without_mask_label": int(group["n_h5ad_cells_without_mask_label"].sum()),
            "n_metadata_csv_cells": (
                int(group["n_metadata_csv_cells"].fillna(0).sum())
                if metadata_available else None
            ),
            "n_metadata_csv_ids_in_mask": (
                int(group["n_metadata_csv_ids_in_mask"].fillna(0).sum())
                if metadata_available else None
            ),
            "n_metadata_csv_ids_without_mask": (
                int(group["n_metadata_csv_ids_without_mask"].fillna(0).sum())
                if metadata_available else None
            ),
            "n_mask_ids_without_metadata_csv": (
                int(group["n_mask_ids_without_metadata_csv"].fillna(0).sum())
                if metadata_available else None
            ),
            "n_metadata_csv_centroids_exact_pixel_match": (
                int(group["n_metadata_centroids_exact_pixel_match"].fillna(0).sum())
                if metadata_available else None
            ),
            "n_metadata_csv_centroids_tested": (
                int(group["n_metadata_centroids_tested"].fillna(0).sum())
                if metadata_available else None
            ),
            "metadata_csv_centroid_pixel_match_fraction": (
                float(
                    group["n_metadata_centroids_exact_pixel_match"].fillna(0).sum()
                    / group["n_metadata_centroids_tested"].fillna(0).sum()
                )
                if metadata_available
                and group["n_metadata_centroids_tested"].fillna(0).sum()
                else None
            ),
            "n_centroids_exact_pixel_match": int(group["n_exact_centroid_matches"].sum()),
            "n_centroids_tested": int(group["n_centroids_tested"].sum()),
            "centroid_exact_pixel_match_fraction": (
                float(group["n_exact_centroid_matches"].sum() / group["n_centroids_tested"].sum())
                if group["n_centroids_tested"].sum() else 0.0
            ),
            "mask_background_fraction": float(group["background_pixels"].sum() / total_pixels),
            "cell_label_occupancy_fraction": float(group["labeled_pixels"].sum() / total_pixels),
            "compartment0_fraction_inside_cell_labels": (
                float(group["compartment0_inside_cell_pixels"].sum() / group["labeled_pixels"].sum())
                if group["labeled_pixels"].sum() else 0.0
            ),
            "nonzero_compartment_fraction_outside_cell_labels": (
                float(group["nonzero_compartment_outside_cell_pixels"].sum()
                      / group["background_pixels"].sum())
                if group["background_pixels"].sum() else 0.0
            ),
        }
    return anatomy, {"cells": cells, "section_qc": section_qc}


def _u4a_u4b_ratios(anatomy: pd.DataFrame) -> dict:
    ratios = {}
    measures = (
        "mean_mask_area_um2", "mean_nucleus_um2", "mean_membrane_um2",
        "mean_cytoplasm_um2", "mean_unclassified_inside_cell_um2",
    )
    for cell_type in sorted(set(anatomy["cell_type"])):
        a_rows = anatomy[(anatomy["section"] == "U4-a") & (anatomy["cell_type"] == cell_type)]
        b_rows = anatomy[(anatomy["section"] == "U4-b") & (anatomy["cell_type"] == cell_type)]
        if a_rows.empty or b_rows.empty:
            continue
        row = {}
        for measure in measures:
            numerator = a_rows.iloc[0][measure]
            denominator = b_rows.iloc[0][measure]
            row[f"U4-a_vs_U4-b_{measure}_ratio"] = (
                float(numerator / denominator)
                if pd.notna(numerator) and pd.notna(denominator) and denominator != 0
                else None
            )
        ratios[cell_type] = row
    return ratios


def main() -> None:
    started = time.perf_counter()
    if not ZIP_PATH.is_file() or not H5AD_PATH.is_file():
        raise FileNotFoundError("The specified SMI_raw.zip or backed AnnData input is missing.")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    obs, h5ad_info = _read_obs()

    metadata_checks = {}
    metadata_frames = {}
    with zipfile.ZipFile(ZIP_PATH) as zf:
        member_names = _zip_member_names(zf)
        for section in SECTIONS:
            metadata_checks[section], metadata_frames[section] = _compare_metadata_csv(
                zf, member_names, obs, section
            )

        cell_frames = []
        fov_stats = []
        contact_rows = []
        representative_fovs = {}
        alignment_examples = {}
        archive_fovs_by_section = {}
        h5ad_fovs_by_section = {}

        for section in SECTIONS:
            section_obs = obs.loc[obs["sample_id"] == section]
            populated_fovs = sorted(section_obs["fov"].unique().astype(int).tolist())
            archive_fovs = _section_mask_fovs(member_names, section)
            archive_compartment_fovs = set(
                _section_mask_fovs(member_names, section, "CompartmentLabels")
            )
            missing_masks = sorted(
                (set(populated_fovs) | set(archive_fovs)) - set(archive_fovs)
                | (set(populated_fovs) | set(archive_fovs)) - archive_compartment_fovs
            )
            if missing_masks:
                raise FileNotFoundError(f"{section} has FOVs without paired masks: {missing_masks}.")
            archive_fovs_by_section[section] = archive_fovs
            h5ad_fovs_by_section[section] = populated_fovs
            selected = REPRESENTATIVE_FOVS[section]
            if not set(selected).issubset(populated_fovs):
                raise ValueError(f"Representative FOVs {selected} are not all populated in {section}.")
            representative_fovs[section] = list(selected)
            alignment_examples[section] = []

            for fov in populated_fovs:
                fov_obs = section_obs.loc[section_obs["fov"] == fov].copy()
                labels = _read_mask(zf, section, fov, "CellLabels")
                compartments = _read_mask(zf, section, fov, "CompartmentLabels")
                if labels.shape != compartments.shape:
                    raise ValueError(f"Cell/compartment mask shapes differ for {section} FOV {fov}.")

                counts = _encoded_pixel_counts(labels, compartments)
                cell_ids = fov_obs["cell_ID"].to_numpy(dtype=np.int64)
                if int(cell_ids.max(initial=0)) >= len(counts):
                    raise ValueError(f"AnnData cell_ID exceeds label range for {section} FOV {fov}.")
                per_cell = counts[cell_ids]
                mask_area_px = per_cell.sum(axis=1)
                mask_ids = set(np.flatnonzero(counts[1:].sum(axis=1) > 0).astype(int) + 1)
                obs_ids = set(cell_ids.astype(int).tolist())
                csv_alignment = _metadata_fov_alignment(
                    labels, metadata_frames[section], fov
                )

                height, width = labels.shape
                x_px = np.rint(fov_obs["CenterX_local_px"].to_numpy(dtype=float)).astype(np.int64)
                y_px = height - 1 - np.rint(
                    fov_obs["CenterY_local_px"].to_numpy(dtype=float)
                ).astype(np.int64)
                in_bounds = (x_px >= 0) & (x_px < width) & (y_px >= 0) & (y_px < height)
                pixel_match = np.zeros(len(fov_obs), dtype=bool)
                pixel_match[in_bounds] = (
                    labels[y_px[in_bounds], x_px[in_bounds]] == cell_ids[in_bounds]
                )
                bad_indices = np.flatnonzero(~pixel_match)
                mismatch_examples = []
                for index in bad_indices[:10]:
                    row = fov_obs.iloc[int(index)]
                    cx, cy, cid = int(x_px[index]), int(y_px[index]), int(cell_ids[index])
                    near = labels[max(0, cy - 2):min(height, cy + 3),
                                  max(0, cx - 2):min(width, cx + 3)]
                    mismatch_examples.append({
                        "cell_ID": cid,
                        "obs_name": str(row.name),
                        "x_px": int(cx),
                        "image_y_px": int(cy),
                        "label_at_centroid": (
                            int(labels[cy, cx]) if in_bounds[index] else None
                        ),
                        "same_id_within_2px": bool(np.any(near == cid)),
                    })
                alignment_examples[section].extend(
                    [{"fov": int(fov), **example} for example in mismatch_examples]
                )

                labeled_pixels = int(np.count_nonzero(labels))
                background_pixels = int(labels.size - labeled_pixels)
                compartment0_inside = int(counts[1:, 0].sum())
                nonzero_compartment_outside = int(counts[0, 1:].sum())
                fov_stats.append({
                    "section": section,
                    "fov": int(fov),
                    "height_px": int(height),
                    "width_px": int(width),
                    "total_pixels": int(labels.size),
                    "n_h5ad_cells": int(len(fov_obs)),
                    "n_h5ad_ids": int(len(obs_ids)),
                    "n_mask_labels": int(len(mask_ids)),
                    "n_shared_h5ad_mask_ids": int(len(obs_ids & mask_ids)),
                    "n_mask_only_labels": int(len(mask_ids - obs_ids)),
                    "n_h5ad_cells_without_mask_label": int(len(obs_ids - mask_ids)),
                    **csv_alignment,
                    "n_centroids_tested": int(len(fov_obs)),
                    "n_exact_centroid_matches": int(pixel_match.sum()),
                    "n_centroid_out_of_bounds": int((~in_bounds).sum()),
                    "n_pixel_mismatches": int((~pixel_match).sum()),
                    "compartment0_inside_cell_pixels": compartment0_inside,
                    "nonzero_compartment_outside_cell_pixels": nonzero_compartment_outside,
                    "labeled_pixels": labeled_pixels,
                    "background_pixels": background_pixels,
                    "cell_label_occupancy_fraction": float(labeled_pixels / labels.size),
                    "background_fraction": float(background_pixels / labels.size),
                    "compartment0_inside_cell_fraction": (
                        float(compartment0_inside / labeled_pixels) if labeled_pixels else 0.0
                    ),
                    "nonzero_compartment_outside_cell_fraction": (
                        float(nonzero_compartment_outside / background_pixels)
                        if background_pixels else 0.0
                    ),
                    "compartment_pixel_counts_inside_cells": {
                        COMPARTMENT_NAMES[index]: int(counts[1:, index].sum())
                        for index in (1, 2, 3)
                    },
                })

                frame = pd.DataFrame({
                    "section": section,
                    "fov": int(fov),
                    "cell_ID": cell_ids,
                    "cell_type_group": fov_obs["cell_type_group"].astype(str).to_numpy(),
                    "annotation_majortypes": fov_obs["annotation_majortypes"].astype(str).to_numpy(),
                    "mask_area_px": mask_area_px.astype(np.int64),
                    "nucleus_px": per_cell[:, 1].astype(np.int64),
                    "membrane_px": per_cell[:, 2].astype(np.int64),
                    "cytoplasm_px": per_cell[:, 3].astype(np.int64),
                    "compartment0_inside_cell_px": per_cell[:, 0].astype(np.int64),
                    "obs_Area_px2": fov_obs["Area"].to_numpy(dtype=float),
                    "solidity": np.full(len(fov_obs), np.nan),
                    "physical_contact_degree": np.full(len(fov_obs), np.nan),
                })

                if fov in selected:
                    props = regionprops_table(labels, properties=("label", "solidity"))
                    solidity_by_id = dict(zip(
                        props["label"].astype(int),
                        props["solidity"].astype(float),
                    ))
                    frame["solidity"] = frame["cell_ID"].map(solidity_by_id)
                    contact_fov_rows, degree_by_id = _contact_rows_for_fov(
                        section, fov, labels, section_obs, frame
                    )
                    frame["physical_contact_degree"] = (
                        frame["cell_ID"].map(degree_by_id).fillna(0).astype(float)
                    )
                    contact_rows.extend(contact_fov_rows)
                cell_frames.append(frame)
                del frame, counts, labels, compartments, per_cell

            for fov in sorted(set(archive_fovs) - set(populated_fovs)):
                labels = _read_mask(zf, section, fov, "CellLabels")
                compartments = _read_mask(zf, section, fov, "CompartmentLabels")
                if labels.shape != compartments.shape:
                    raise ValueError(f"Cell/compartment mask shapes differ for {section} FOV {fov}.")
                counts = _encoded_pixel_counts(labels, compartments)
                mask_ids = set(np.flatnonzero(counts[1:].sum(axis=1) > 0).astype(int) + 1)
                csv_alignment = _metadata_fov_alignment(
                    labels, metadata_frames[section], fov
                )
                labeled_pixels = int(np.count_nonzero(labels))
                background_pixels = int(labels.size - labeled_pixels)
                compartment0_inside = int(counts[1:, 0].sum())
                nonzero_compartment_outside = int(counts[0, 1:].sum())
                fov_stats.append({
                    "section": section,
                    "fov": int(fov),
                    "height_px": int(labels.shape[0]),
                    "width_px": int(labels.shape[1]),
                    "total_pixels": int(labels.size),
                    "n_h5ad_cells": 0,
                    "n_h5ad_ids": 0,
                    "n_mask_labels": int(len(mask_ids)),
                    "n_shared_h5ad_mask_ids": 0,
                    "n_mask_only_labels": int(len(mask_ids)),
                    "n_h5ad_cells_without_mask_label": 0,
                    **csv_alignment,
                    "n_centroids_tested": 0,
                    "n_exact_centroid_matches": 0,
                    "n_centroid_out_of_bounds": 0,
                    "n_pixel_mismatches": 0,
                    "compartment0_inside_cell_pixels": compartment0_inside,
                    "nonzero_compartment_outside_cell_pixels": nonzero_compartment_outside,
                    "labeled_pixels": labeled_pixels,
                    "background_pixels": background_pixels,
                    "cell_label_occupancy_fraction": float(labeled_pixels / labels.size),
                    "background_fraction": float(background_pixels / labels.size),
                    "compartment0_inside_cell_fraction": (
                        float(compartment0_inside / labeled_pixels) if labeled_pixels else 0.0
                    ),
                    "nonzero_compartment_outside_cell_fraction": (
                        float(nonzero_compartment_outside / background_pixels)
                        if background_pixels else 0.0
                    ),
                    "compartment_pixel_counts_inside_cells": {
                        COMPARTMENT_NAMES[index]: int(counts[1:, index].sum())
                        for index in (1, 2, 3)
                    },
                })
                del counts, labels, compartments

    for section in SECTIONS:
        section_fov_rows = [row for row in fov_stats if row["section"] == section]
        archive_fovs = archive_fovs_by_section[section]
        metadata = metadata_frames[section]
        mask_alignment = {
            "n_cell_label_fovs": len(archive_fovs),
            "n_h5ad_populated_fovs": len(h5ad_fovs_by_section[section]),
            "cell_label_fovs_without_h5ad_obs": sorted(
                set(archive_fovs) - set(h5ad_fovs_by_section[section])
            ),
            "n_mask_ids_total": sum(row["n_mask_labels"] for row in section_fov_rows),
            "n_mask_ids_missing_h5ad": sum(
                row["n_mask_only_labels"] for row in section_fov_rows
            ),
            "n_h5ad_ids_missing_mask": sum(
                row["n_h5ad_cells_without_mask_label"] for row in section_fov_rows
            ),
        }
        if metadata is None:
            mask_alignment["csv_available_for_mask_comparison"] = False
        else:
            csv_fovs = set(metadata["fov"].astype(int).tolist())
            csv_cell_count = int(len(metadata))
            csv_ids_in_mask = sum(
                row["n_metadata_csv_ids_in_mask"] or 0 for row in section_fov_rows
            )
            csv_centroids_tested = sum(
                row["n_metadata_centroids_tested"] or 0 for row in section_fov_rows
            )
            csv_centroids_matched = sum(
                row["n_metadata_centroids_exact_pixel_match"] or 0
                for row in section_fov_rows
            )
            mask_alignment.update({
                "csv_available_for_mask_comparison": True,
                "n_csv_fovs_without_cell_label_mask": len(csv_fovs - set(archive_fovs)),
                "n_cell_label_fovs_without_csv_rows": len(set(archive_fovs) - csv_fovs),
                "n_csv_cell_keys": csv_cell_count,
                "n_csv_cell_keys_present_in_masks": int(csv_ids_in_mask),
                "n_csv_cell_keys_missing_from_masks": int(csv_cell_count - csv_ids_in_mask),
                "csv_key_coverage_by_cell_masks": (
                    float(csv_ids_in_mask / csv_cell_count) if csv_cell_count else 0.0
                ),
                "n_mask_cell_keys_without_csv": sum(
                    row["n_mask_ids_without_metadata_csv"] or 0 for row in section_fov_rows
                ),
                "mask_key_coverage_by_csv": (
                    float(csv_ids_in_mask / mask_alignment["n_mask_ids_total"])
                    if mask_alignment["n_mask_ids_total"] else None
                ),
                "n_csv_centroids_exact_pixel_match": int(csv_centroids_matched),
                "n_csv_centroids_tested": int(csv_centroids_tested),
                "csv_centroid_pixel_match_fraction": (
                    float(csv_centroids_matched / csv_centroids_tested)
                    if csv_centroids_tested else None
                ),
            })
        metadata_checks[section]["archive_mask_alignment"] = mask_alignment

    anatomy, aggregated = _aggregate_anatomy(cell_frames, fov_stats)
    for section in SECTIONS:
        contact_rows.extend(_section_rollup(contact_rows, section))
    contact_table = pd.DataFrame(contact_rows)
    expected_fovs = sum(len(archive_fovs_by_section[section]) for section in SECTIONS)
    if len(fov_stats) != expected_fovs or len({
        (row["section"], row["fov"]) for row in fov_stats
    }) != expected_fovs:
        raise AssertionError("Not every archived target FOV was profiled exactly once.")
    if anatomy.empty or contact_table.empty:
        raise AssertionError("Expected non-empty anatomy and contact outputs.")

    obs_area_summary = {}
    for section, group in obs.groupby("sample_id", observed=True, sort=True):
        values = group["Area"].dropna()
        obs_area_summary[section] = {
            "n_cells": int(len(group)),
            "mean_Area_px2": float(values.mean()) if len(values) else None,
            "median_Area_px2": float(values.median()) if len(values) else None,
        }
    u4a_area = obs_area_summary["U4-a"]["median_Area_px2"]
    u4b_area = obs_area_summary["U4-b"]["median_Area_px2"]
    obs_area_shift = float(u4a_area / u4b_area) if u4b_area else None

    total_cells = sum(row["n_h5ad_cells"] for row in fov_stats)
    total_matches = sum(row["n_exact_centroid_matches"] for row in fov_stats)
    summary = {
        "schema_version": "1",
        "inputs": {
            "zip_path": str(ZIP_PATH.relative_to(ROOT)),
            "zip_bytes": ZIP_PATH.stat().st_size,
            "h5ad_path": str(H5AD_PATH.relative_to(ROOT)),
            **h5ad_info,
            "cell_label_fov_shape_px": [3648, 5472],
            "cell_label_dtype": "uint16",
            "compartment_label_dtype": "uint8",
        },
        "scope": {
            "sections": list(SECTIONS),
            "all_archive_fovs_used_for_mask_and_metadata_alignment": True,
            "all_h5ad_populated_fovs_used_for_compartment_area": True,
            "representative_fovs_used_for_contacts_solidity": representative_fovs,
            "archive_mask_fov_ids_by_section": archive_fovs_by_section,
            "h5ad_populated_fov_ids_by_section": h5ad_fovs_by_section,
            "representative_fov_selection": (
                "Predeclared spread across populated FOV IDs; U5-a FOV 15 included "
                "because it was the coordinator's prior alignment check."
            ),
        },
        "alignment": {
            "coordinate_transform": (
                "x_px=round(CenterX_local_px); image_y_px=H-1-round(CenterY_local_px); "
                "pixel centers use NumPy round-to-even."
            ),
            "n_h5ad_cells_tested": int(total_cells),
            "n_exact_centroid_pixel_matches": int(total_matches),
            "centroid_exact_pixel_match_fraction": float(total_matches / total_cells),
            "per_fov": fov_stats,
            "known_pixel_mismatch_examples": alignment_examples,
            "metadata_csv_checks": metadata_checks,
            "mask_id_criterion": (
                "For each FOV, compare unique nonzero CellLabels IDs with h5ad "
                "(fov, parsed cell_ID) keys; report extra and absent IDs separately."
            ),
        },
        "compartment_anatomy": {
            "pixel_area_um2": PIXEL_AREA_UM2,
            "class_definitions": COMPARTMENT_NAMES,
            "per_cell_type_csv": str(ANATOMY_OUT.relative_to(ROOT)),
            "section_qc": aggregated["section_qc"],
            "h5ad_Area_px2_by_section": obs_area_summary,
            "U4-a_vs_U4-b_h5ad_median_Area_px2_ratio": obs_area_shift,
            "U4-a_vs_U4-b_mean_component_area_ratios_by_cell_type": _u4a_u4b_ratios(anatomy),
            "compartment_interpretation": (
                "Compartments 1/2/3 are counted only inside each nonzero CellLabels ID. "
                "Compartment 0 inside a cell ID and nonzero compartments outside a cell "
                "ID are reported separately."
            ),
            "anatomy_csv_rows": anatomy.to_dict("records"),
        },
        "contact_comparison": {
            "csv": str(CONTACT_OUT.relative_to(ROOT)),
            "physical_contact_definition": (
                "Unique annotated cell-ID pairs sharing one or more 4-neighbor pixel "
                "edges in CellLabels; each shared edge contributes 0.18 um of border."
            ),
            "centroid_graph_definition": (
                "Unweighted undirected Euclidean centroid pairs at distance <=20 um, "
                "using local pixel coordinates scaled by 0.18 um/px."
            ),
            "large_cell_definition": (
                "At least one endpoint has CellLabels pixel area >= the FOV-specific "
                "75th percentile among h5ad cells."
            ),
            "small_cell_definition": (
                "Both endpoints have CellLabels pixel area below the FOV-specific "
                "median among h5ad cells."
            ),
            "metrics": contact_table.to_dict("records"),
        },
        "runtime_seconds": round(time.perf_counter() - started, 3),
        "execution_constraints": {
            "zip_extracted_to_disk": False,
            "backed_h5ad_X_accessed": False,
            "gpu_requested_or_used": False,
            "models_trained": False,
            "dependencies_installed": False,
        },
        "limitations": [
            "U4-a_metadata_file.csv is absent from SMI_raw.zip and was not found locally, so direct CSV comparison for U4-a is unavailable.",
            "A nonzero mask label can exist without an h5ad observation, and the supplied metadata CSVs can contain rows absent from h5ad; these are reported rather than silently treated as exact full-set equality.",
            "Pixel touching is a segmentation-derived physical adjacency proxy, not evidence of molecular signaling.",
            "Four-neighbor contact omits diagonal-only pixel adjacency.",
            "Solidity and centroid-vs-contact metrics use three representative FOVs per section; compartment area uses h5ad-populated FOVs, while mask/metadata alignment scans all archived FOVs.",
            "Six archive FOVs have segmentation masks but no h5ad cells; they are included in mask/metadata alignment and mask QC, but not cell-type area summaries.",
        ],
    }

    SUMMARY_OUT.write_text(
        json.dumps(_native(summary), indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    anatomy.to_csv(ANATOMY_OUT, index=False)
    contact_table.to_csv(CONTACT_OUT, index=False)
    print(
        f"Audited {total_cells:,} h5ad cells across {len(fov_stats)} archived FOVs; "
        f"centroid pixel match {total_matches:,}/{total_cells:,} "
        f"({100 * total_matches / total_cells:.4f}%)."
    )
    print(f"Wrote {SUMMARY_OUT.relative_to(ROOT)}")
    print(f"Wrote {ANATOMY_OUT.relative_to(ROOT)}")
    print(f"Wrote {CONTACT_OUT.relative_to(ROOT)}")
    print(f"Runtime: {summary['runtime_seconds']:.1f} s")


if __name__ == "__main__":
    main()
