"""G0 observational measurement audit. Run from repo root with the project Python."""

from __future__ import annotations

import hashlib
import json
import platform
import tempfile
from pathlib import Path
from importlib.metadata import version

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/phase1_g0"
XEN = ROOT / "data/raw/10x_xenium_breast"
PD = ROOT / "results/pdac"
P3 = PD / "phase3"
RAW = ROOT / "data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad"
B, P = "breast_xenium_2fov_n1", "pdac_cosmx_16sec_13tum"
FOCAL = set(
    """CXCL12 CXCR4 CD274 PDCD1 CD86 CTLA4 PTN SDC4 TGFB1 TGFBR1 TGFBR2
LAG3 HAVCR2 TIGIT IDO1 IL10 FOXP3 CD3D CD3E CD8A CD4 CD68 CD163 C1QA SPP1 FAP
COL1A1 EPCAM KRT8 KRT19""".split()
)
MARKERS = {
    "T_cell": ["CD3E", "CD3G", "TRAC"],
    "other_immune": ["PTPRC", "CD68", "CD163", "CD79A"],
    "epithelial_ductal_tumor": ["EPCAM", "KRT8"],
    "CAF_fibroblast": ["LUM"],
    "endothelial": ["PECAM1", "VWF"],
}
IMMUNE = ["T_cell", "other_immune", "myeloid", "B_plasma", "mast"]
TUMOR = "epithelial_ductal_tumor"
FILES = [
    "h1_gene_detection_table.csv",
    "h1_celltype_and_tcell_counts.csv",
    "h1_not_testable_stratification.csv",
    "g0_data_manifest_verified.json",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_ids(ids):
    ids = pd.Index(ids)
    require(
        len(ids) > 0
        and ids.is_unique
        and not ids.hasnans
        and all(str(i).strip() for i in ids),
        "empty, missing or duplicate cell IDs",
    )


def validate_cells(ids, coords, unit):
    validate_ids(ids)
    require(unit in ("microns", "um", "µm"), "coordinates must be in micrometres")
    require(
        coords.shape == (len(ids), 2) and np.isfinite(coords).all(),
        "invalid coordinates",
    )


def predictor_matrix(counts, genes, held_out):
    """Remove target columns before calculating even the library totals."""
    require(len(set(genes)) == len(genes) == counts.shape[1], "ambiguous gene mapping")
    x = np.asarray(counts, dtype=float)[:, [g not in held_out for g in genes]]
    require(
        x.shape[1] > 0 and np.isfinite(x).all() and (x >= 0).all(), "invalid predictors"
    )
    return np.log1p(1e4 * x / np.maximum(x.sum(axis=1, keepdims=True), 1))


def classify(left, right, t_cells, single=False):
    pair = (left, right)
    if any(g is None or not g["panel_present"] for g in pair):
        reason = "panel_absent"
    elif min(g["detection_rate"] for g in pair) < 0.01:
        reason = "extreme_sparsity_lt_1pct"
    elif any(g.get("near_background", False) for g in pair):
        reason = "near_background_negprobe"
    elif t_cells < 25:
        reason = "insufficient_t_cells_lt_25"
    elif t_cells < 100:
        reason = "insufficient_t_cells_lt_100_low_power"
    elif single:
        reason = "single_patient_n1_no_pop_inference"
    else:
        return "TESTABLE", "testable_meets_g0_floor"
    return "NOT_TESTABLE", reason


def disks(coords, labels):
    """Cell-centred closed disks, including the anchor. Counts on observed support."""
    tree = cKDTree(coords)
    out = {"disk_radius_um": 65, "n_disks": len(coords)}
    for name, types in {
        "t_cell": ["T_cell"],
        "immune": IMMUNE,
        "tumor": [TUMOR],
    }.items():
        mask = np.isin(labels, types)
        nums = cKDTree(coords[mask]).query_ball_point(tree.data, 65, return_length=True)
        for key, val in zip(
            ["min", "p10", "p25", "median", "p75", "p90"],
            np.quantile(nums, [0, 0.1, 0.25, 0.5, 0.75, 0.9]),
        ):
            out[f"disk_{name}_{key}"] = float(val)
        out[f"disk_{name}_fraction_zero"] = float((nums == 0).mean())
        for k in [5, 10, 25]:
            out[f"disk_{name}_fraction_lt_{k}"] = float((nums < k).mean())
    return out


def abundance(cohort, section, tumour, treatment, labels, coords=None):
    sizes = pd.Series(labels).value_counts().to_dict()
    t = sizes.get("T_cell", 0)
    return dict(
        cohort=cohort,
        section_or_scope=section,
        tumour_id=tumour,
        treatment_status=treatment,
        n_cells=len(labels),
        t_cell_count=t,
        t_cell_fraction=t / len(labels),
        immune_count=sum(sizes.get(k, 0) for k in IMMUNE),
        tumor_count=sizes.get(TUMOR, 0),
        caf_count=sizes.get("CAF_fibroblast", 0),
        proxy_labels=cohort == B,
        **{"n_" + k: v for k, v in sizes.items()},
        **(disks(coords, labels) if coords is not None else {}),
    )


def breast(track, manifest, genes):
    import zarr

    cells = pd.read_csv(track(XEN / "cells.csv.gz"))
    coords = cells[["x_centroid", "y_centroid"]].to_numpy()
    exp = json.loads(track(XEN / "experiment.xenium").read_text())
    panel = json.loads(track(XEN / "gene_panel.json").read_text())["payload"]["targets"]
    reference = {
        t["type"]["data"]["name"]: t["type"]["data"]["id"]
        for t in panel
        if t["type"]["descriptor"] == "gene"
    }
    with zarr.ZipStore(str(track(XEN / "cells.zarr.zip")), mode="r") as store:
        z = zarr.open_group(store, mode="r")
        validate_cells(cells.cell_id, coords, z.attrs["spatial_units"])
        delta = float(np.abs(z["cell_summary"][:, :2] - coords).max())
        require(delta < 1e-6, "centroid unit or order mismatch")
    with h5py.File(track(XEN / "cell_feature_matrix.h5"), "r") as f:
        m = f["matrix"]
        require(
            np.array_equal(m["barcodes"].asstr()[:], cells.cell_id), "barcode mismatch"
        )
        base = m["features/feature_type"].asstr()[:] == "Gene Expression"
        names = m["features/name"].asstr()[:][base]
        ids = m["features/id"].asstr()[:][base]
        require(
            len(names)
            == len(reference)
            == len(set(ids))
            == exp["panel_num_targets_predesigned"]
            == 280
            and dict(zip(names, ids)) == reference,
            "gene panel mismatch",
        )
        counts = (
            csc_matrix(
                (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]
            )
            .T[:, base]
            .toarray()
        )
    require(
        len(cells) == exp["num_cells"]
        and np.issubdtype(counts.dtype, np.integer)
        and (counts >= 0).all()
        and np.array_equal(counts.sum(1), cells.transcript_counts),
        "count mismatch",
    )
    x = pd.DataFrame(counts, columns=names)
    # Require unambiguous major-lineage evidence. T evidence also counts as immune.
    hits = {k: x[v].gt(0).any(axis=1).to_numpy() for k, v in MARKERS.items()}
    hits["other_immune"] &= ~hits["T_cell"]
    labels = np.select(list(hits.values()), list(hits), default="unknown")
    labels[np.sum(list(hits.values()), axis=0) > 1] = "ambiguous"
    for gene in sorted(set(names) | genes):
        row = dict(
            cohort=B,
            section_or_scope="2FOV",
            gene=gene,
            panel_present=gene in x,
            n_cells=len(x),
        )
        if gene in x:
            v = x[gene].to_numpy(dtype=float)
            row.update(
                n_detected=int((v > 0).sum()),
                detection_rate=float((v > 0).mean()),
                mean_raw=float(v.mean()),
                mean_log1p=float(np.log1p(v).mean()),
            )
        manifest["_genes"].append(row)
    rates = x.gt(0).mean()
    manifest[B] = dict(
        n_cells=len(x),
        n_genes=len(names),
        n_specimens=1,
        unit="um",
        centroid_max_abs_error_um=delta,
        unit_evidence="CSV matched cells.zarr microns",
        panel=exp["panel_design_id"],
        transcripts=int(counts.sum()),
        markers=MARKERS,
        annotation="Any positive marker. T supersedes other immune. Cross-lineage hits ambiguous. Epithelial and LUM are tumour and CAF proxies only.",
        panel_detection_summary=rates.describe().to_dict(),
        genes_lt_1pct=int((rates < 0.01).sum()),
        genes_zero=int((rates == 0).sum()),
        mean_raw=float(counts.mean()),
        mean_log1p=float(np.log1p(counts.astype(float)).mean()),
    )
    result = abundance(B, "2FOV", None, None, labels, coords)
    broad = np.select(list(hits.values()), list(hits), default="unknown")
    result["any_t_marker_count"] = int(hits["T_cell"].sum())
    result["any_immune_marker_count"] = int(
        (hits["T_cell"] | hits["other_immune"]).sum()
    )
    for key, value in disks(coords, broad).items():
        if key.startswith(("disk_t_cell_", "disk_immune_")):
            result["any_marker_" + key] = value
    manifest[B][
        "sensitivity"
    ] = "Any T or immune marker includes mixed-lineage cells. No validation as true T cells."
    return result


def pdac(track, manifest, genes):
    info = pd.read_csv(track(P3 / "cross_section_section_info.csv")).set_index(
        "section", verify_integrity=True
    )
    folds = pd.read_csv(
        track(ROOT / "model_dev/results/phase1/folds.csv"), dtype=str
    ).set_index("section", verify_integrity=True)
    require(
        set(info.index) == set(folds.index)
        and len(info) == 16
        and folds.tumour.nunique() == 13
        and folds.groupby("tumour").fold.nunique().max() == 1,
        "invalid tumour map",
    )
    bg = pd.read_csv(track(P3 / "background_check_detection_vs_negprobes.csv"))
    summary = pd.read_csv(track(P3 / "background_check_summary_by_gene.csv")).set_index(
        "gene"
    )
    u5 = pd.read_csv(
        track(P3 / "mendeley_pdac_smi__U5-a_gene_detection_counts.csv")
    ).set_index("gene", verify_integrity=True)
    present = set(u5.index[u5.on_panel])
    absent = set(u5.index[~u5.on_panel])
    subset = set(
        pd.read_csv(track(ROOT / "model_dev/results/phase0/gene_set.csv")).gene
    )
    panel = json.loads(
        track(ROOT / "model_dev/results/phase0/panel_intersection.json").read_text()
    )
    require(panel["G_subset_of_intersection"] and not subset & absent, "panel conflict")
    require(
        set(bg.gene) == present
        and set(bg.section) == set(info.index)
        and len(bg) == 16 * len(present)
        and not bg.duplicated(["section", "gene"]).any()
        and bg.detection_rate.between(0, 1).all()
        and np.array_equal(bg.near_background, bg.fold_over_negprobe_max < 2),
        "background grid",
    )
    require(
        np.allclose(
            bg.groupby("gene").detection_rate.median(),
            summary.sort_index().median_detection_rate,
        )
        and np.array_equal(
            bg.groupby("gene").near_background.sum(),
            summary.sort_index().n_sections_near_background,
        ),
        "background summary mismatch",
    )
    raw_status = "blocked_cloudflare_manual_download_required"
    if RAW.exists():
        import anndata

        ad = anndata.read_h5ad(track(RAW), backed="r")
        try:
            base = set(ad.var_names[ad.var.probe_type == "Base"])
            require(
                present <= base
                and not absent & base
                and len(base) == panel["n_mendeley_base"]
                and ad.obs.sample_id.value_counts().to_dict()
                == info.n_cells_before_qc.to_dict(),
                "raw cohort differs",
            )
            absent |= genes - base
            subset |= base
            raw_status = "present_metadata_verified_derived_statistics_retained"
        finally:
            ad.file.close()
    manifest[P] = dict(
        n_cells=int(info.n_cells_after_qc.sum()),
        n_sections=len(info),
        n_tumours=folds.tumour.nunique(),
        n_genes=int(panel["n_mendeley_base"]),
        raw_meta_data_final_h5ad=raw_status,
        unit="um",
        unit_evidence="U5-a crop x_um/y_um and producer pdac_loaders.py 0.18 um/px. Raw pixel calibration not independently remeasured.",
        detection_source="Phase3 section aggregates. Blank mean_log1p is unavailable from means. Unknown panel status is blank. Panel subset supported by phase0 gene_set.",
        background="Detection below twice section maximum negative-probe detection",
        crop_n_cells=8000,
    )
    out = []
    for section, r in info.iterrows():
        folder = PD / "phaseB/sections"
        labels = pd.read_csv(
            track(folder / f"{section}_labels.csv.gz"),
            usecols=["cell_id", "section", "marker", "treatment_status"],
        )
        consensus = pd.read_csv(
            track(folder / f"{section}_consensus_labels.csv.gz"),
            usecols=["cell_id", "section", "T_group"],
        )
        for table in (labels, consensus):
            validate_ids(table.cell_id)
            require(table.section.eq(section).all(), "section mismatch")
        require(
            len(labels) == r.n_cells_after_qc
            and set(labels.cell_id) == set(consensus.cell_id)
            and labels.treatment_status.eq(r.treatment_status).all()
            and labels.marker.notna().all()
            and r.n_genes_after_qc == panel["n_mendeley_base"],
            "label mismatch",
        )
        for name, n in labels.marker.value_counts().items():
            require(r["n_" + name] == n, "cell count mismatch")
        tumour = folds.at[section, "tumour"]
        row = abundance(P, section, tumour, r.treatment_status, labels.marker)
        row["consensus_t_cell_count"] = int(consensus.T_group.eq("consensus_T").sum())
        out.append(row)
        if section == "U5-a":
            crop = pd.read_csv(track(PD / "phase4/benchmark_crop_cells.csv"))
            coords = crop[["x_um", "y_um"]].to_numpy()
            validate_cells(crop.cell_id, coords, "um")
            require(
                len(crop) == 8000
                and np.array_equal(
                    labels.set_index("cell_id").loc[crop.cell_id, "marker"],
                    crop.cell_type_marker,
                ),
                "crop linkage",
            )
            cropped = abundance(
                P,
                "U5-a_crop",
                tumour,
                r.treatment_status,
                crop.cell_type_marker,
                coords,
            )
            cropped["consensus_t_cell_count"] = int(
                consensus.set_index("cell_id")
                .loc[crop.cell_id, "T_group"]
                .eq("consensus_T")
                .sum()
            )
            out.append(cropped)
        rates = bg[bg.section == section].set_index("gene")
        for gene in sorted(genes):
            on = True if gene in present | subset else False if gene in absent else None
            entry = dict(
                cohort=P,
                section_or_scope=section,
                gene=gene,
                panel_present=on,
                n_cells=len(labels),
            )
            if gene in rates.index:
                v = rates.loc[gene]
                detected = round(v.detection_rate * len(labels))
                require(
                    abs(detected / len(labels) - v.detection_rate) < 1e-7,
                    "nonintegral detections",
                )
                if section == "U5-a":
                    require(
                        detected == u5.at[gene, "n_cells_detected"],
                        "U5 detection mismatch",
                    )
                entry.update(
                    n_detected=detected,
                    detection_rate=v.detection_rate,
                    mean_raw=v.mean_count,
                    negprobe_max_detection_rate=v.negprobe_max_detection_rate,
                    fold_over_negprobe_max=v.fold_over_negprobe_max,
                    near_background=bool(v.near_background),
                )
            manifest["_genes"].append(entry)
    return out


def build():
    paths = set()

    def track(path):
        paths.add(path)
        return path

    for path in [
        Path(__file__).resolve(),
        ROOT / "src/pdac/pdac_loaders.py",
        ROOT / "src/pdac/phase4a_ours_and_squidpy.py",
        ROOT / "src/pdac/phase3f_background_check.py",
        ROOT / "tests/test_phase1_g0.py",
    ]:
        track(path)
    catalogue = pd.read_csv(track(P3 / "background_flag_per_axis.csv"))
    axes = sorted(
        set(zip(catalogue.ligand, catalogue.receptor))
        | {("PTN", "SDC4"), ("CXCL13", "CXCR5")}
    )
    genes = FOCAL | {g for pair in axes for g in pair}
    manifest = dict(
        seed=42,
        python=platform.python_version(),
        packages={k: version(k) for k in ["numpy", "scipy", "pandas", "zarr", "h5py"]},
        _genes=[],
        focal_genes=sorted(FOCAL),
        axes=len(axes),
        disk_policy="Every observed cell centre, inclusive 65 um, self included, overlapping, edge truncated. Descriptive only. Crop is part of U5-a.",
        status_policy="First failing screen: absent, detection <1%, <2x max negative probe, T <25, T <100, single patient. G0 floors are not power estimates. No disk filtering.",
        scope="Full sections only for axes. No crop gene extrapolation. Section marker counts primary. Consensus counts for sensitivity.",
        mean_log1p_definition="Average of log(1 + raw gene count) over all cells, including zeros.",
    )
    cells = [breast(track, manifest, genes)] + pdac(track, manifest, genes)
    data = manifest.pop("_genes")
    lookup = {}
    for d in data:
        d["focal"] = d["gene"] in FOCAL
        d["measurement_available"] = "detection_rate" in d
        if d["measurement_available"]:
            d["zero_fraction"] = 1 - d["detection_rate"]
        lookup[d["section_or_scope"], d["gene"]] = d
    screens = []
    for c in cells:
        section = c["section_or_scope"]
        if section == "U5-a_crop":
            continue
        for l, r in axes:
            a, b = lookup[section, l], lookup[section, r]
            require(
                all(
                    g["panel_present"] is False or g["measurement_available"]
                    for g in [a, b]
                ),
                "unknown axis",
            )
            status, reason = classify(a, b, c["t_cell_count"], c["cohort"] == B)
            sensitivity = {}
            if c["cohort"] == P:
                alt = c["consensus_t_cell_count"]
                sensitivity["consensus_status"], sensitivity["consensus_reason"] = (
                    classify(a, b, alt)
                )
            screens.append(
                dict(
                    **sensitivity,
                    cohort=c["cohort"],
                    section_or_scope=section,
                    axis_name=l + "-" + r,
                    ligand=l,
                    receptor=r,
                    status=status,
                    primary_reason=reason,
                    t_cell_count=c["t_cell_count"],
                    ligand_detection_rate=a.get("detection_rate"),
                    receptor_detection_rate=b.get("detection_rate"),
                    single_specimen=c["cohort"] == B,
                    low_t_cell_support=c["t_cell_count"] < 100,
                    near_background=(
                        any(g.get("near_background", False) for g in (a, b))
                        if c["cohort"] == P
                        and a["panel_present"]
                        and b["panel_present"]
                        else None
                    ),
                )
            )
    manifest["input_sha256"] = {
        p.relative_to(ROOT).as_posix(): sha(p) for p in sorted(paths)
    }
    return [pd.DataFrame(t) for t in (data, cells, screens)], manifest


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    tables, manifest = build()
    gene, cell, test = tables
    measured = gene[gene.measurement_available]
    require(
        len(cell) == 18
        and len(test) == 17 * manifest["axes"]
        and gene.query("cohort==@B and measurement_available").shape[0] == 280,
        "scope incomplete",
    )
    require(
        measured["panel_present"].eq(True).all()
        and measured.detection_rate.between(0, 1).all()
        and np.isfinite(measured[["mean_raw", "zero_fraction", "n_detected"]])
        .all()
        .all()
        and np.allclose(measured.n_detected / measured.n_cells, measured.detection_rate)
        and np.allclose(measured.detection_rate + measured.zero_fraction, 1),
        "invalid measurements",
    )
    require(
        test.status.isin(["TESTABLE", "NOT_TESTABLE"]).all()
        and test.primary_reason.notna().all(),
        "invalid screening",
    )
    keys = [["gene"], [], ["axis_name"]]
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        stage = Path(tmp)
        for name, df, more in zip(FILES, tables, keys):
            key = ["cohort", "section_or_scope"] + more
            require(
                not df.empty
                and not df.duplicated(key).any()
                and not df[key].isna().any().any(),
                "invalid table keys",
            )
            require(
                not np.isinf(df.select_dtypes("number").to_numpy()).any(),
                "nonfinite output",
            )
            df.to_csv(stage / name, index=False)
            require(pd.read_csv(stage / name).shape == df.shape, "CSV roundtrip")
        manifest["output_sha256"] = {name: sha(stage / name) for name in FILES[:-1]}
        (stage / FILES[-1]).write_text(
            json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        for name in FILES:
            if (OUT / name).exists() and sha(OUT / name) != sha(stage / name):
                raise FileExistsError(f"Refusing to replace {name}")
        for name in FILES:
            if not (OUT / name).exists():
                (OUT / name).hardlink_to(stage / name)
        print(tables[2].groupby(["cohort", "primary_reason"]).size().to_string())
        print("Verified rows:", [len(t) for t in tables])


if __name__ == "__main__":
    main()
