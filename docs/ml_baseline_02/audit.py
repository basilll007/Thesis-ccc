"""Read-only local evidence inventory. No fitting, downloads or deserialization of models."""
import csv
import gzip
import hashlib
import json
import math
import os
import platform
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
hashes = {}


def read(name):
    data = (ROOT / name).read_bytes()
    hashes[name] = hashlib.sha256(data).hexdigest()
    return data.decode("utf-8-sig")


def rows(name):
    return list(csv.DictReader(read(name).splitlines()))


def scan():
    candidates, tables, errors = [], [], []
    for directory, dirs, files in os.walk(ROOT, onerror=lambda e: errors.append(str(e))):
        dirs[:] = sorted(d for d in dirs if d not in {
            ".git", ".venv", "node_modules", "TinyTeX", "__pycache__"})
        for item in dirs + sorted(files):
            path = Path(directory) / item
            key = str(path.relative_to(ROOT).as_posix())
            name = item.lower()
            if name.endswith((".h5", ".h5ad", ".hdf5", ".mtx", ".mtx.gz", ".zarr",
                              ".zarr.zip", ".parquet", ".loom", ".xenium", ".ome.tif",
                              ".zip", ".tar.gz", ".tar")) or name.startswith(
                                  ("cells.", "cell_feature_matrix", "cell_boundaries",
                                   "nucleus_boundaries", "gene_panel", "transcripts.")):
                candidates.append(key)
            if name.endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz")):
                try:
                    with (gzip.open if name.endswith(".gz") else open)(path, "rt",
                            encoding="utf-8-sig") as f:
                        fields = set(f.readline().lower().replace('"', '').strip()
                                     .replace("\t", ",").split(","))
                    if fields & {"x_centroid", "x_um", "cell_id", "x_location", "barcode"}:
                        tables.append(key)
                except (OSError, UnicodeError) as exc:
                    errors.append([key, str(exc)])
    return candidates, tables, errors


def main():
    candidates, tables, errors = scan()
    crop = rows("results/pdac/phase4/benchmark_crop_cells.csv")
    folds = rows("model_dev/results/phase1/folds.csv")
    meta = rows("results/pdac/v3_phase5/verified_sample_metadata.csv")
    diag = rows("results/cd274_pdcd1_detection_diagnostic.csv")
    fov = json.loads(read("results/cross_fov_replication/cross_fov_summary.json"))
    manifest = json.loads(read("results/baseline_20261226/manifest.json"))
    for name in ("src/pipeline.py", "src/run_cross_fov_replication.py", "logs/prototype.log",
                 "src/download_data.py", "results/gene_detection_diagnostic.csv",
                 "results/lr_pair_coverage_summary.csv", "src/baseline/train_niche_baseline.py",
                 "experiments/cellgemma/panel_compatibility_audit.json"):
        read(name)
    nodes = rows("results/spatial_pcst/pcst_subnetwork_nodes.csv")
    read("src/run_spatial_pcst_optimization.py")
    pairs = [(float(r["x_centroid"]), float(r["y_centroid"])) for r in nodes]
    from collections import Counter
    pcst = dict(rows=len(nodes), distinct_ids=len({r["cell_id"] for r in nodes}),
                empty_ids=sum(not r["cell_id"].strip() for r in nodes),
                distinct_xy=len(set(pairs)), nonfinite=sum(not all(map(math.isfinite, xy))
                for xy in pairs), labels=Counter(r["cell_type"] for r in nodes))
    slides = {}
    for path in sorted((ROOT / "results/pdac/v3_phase4/slides").glob("*_labels.csv.gz")):
        ids, xy = set(), set()
        missing = invalid = absent = n = 0
        with gzip.open(path, "rt") as f:
            for row in csv.DictReader(f):
                n += 1
                ids.add(row["cell_id"])
                missing += not row["cell_id"].strip()
                pair = (float(row["x_px"]), float(row["y_px"]))
                invalid += not all(map(math.isfinite, pair))
                xy.add(pair)
                absent += not row["marker"].strip()
        slides[path.stem] = dict(rows=n, repeated_id=n-len(ids), missing_id=missing,
                                 nonfinite=invalid, repeated_xy=n-len(xy), blank_marker=absent)
    print(json.dumps(dict(pcst=pcst, slides=slides,
        python=platform.python_version(), data_directory=(ROOT / "data").exists(),
        candidates=candidates, cell_like_headers=tables, errors=errors,
        crop_rows=len(crop), crop_unique_ids=len({r["cell_id"] for r in crop}),
        crop_empty_ids=sum(not r["cell_id"].strip() for r in crop),
        crop_nonfinite=sum(not all(math.isfinite(float(r[k])) for k in ("x_um", "y_um"))
                           for r in crop),
        crop_distinct_xy=len({(float(r["x_um"]), float(r["y_um"])) for r in crop}),
        sections=len({r["section"] for r in folds}), tumours=len({r["tumour"] for r in folds}),
        tumour_fold_pairs=len({(r["tumour"], r["fold"]) for r in folds}),
        metadata_rows=len(meta), modalities=sorted({r["data_modality"] for r in meta}),
        historical_detection=[r for r in diag if r["cell_type"] == "ALL"],
        historical_regions=fov["fov_profiles"], example_target=manifest["target"],
        evidence_sha256=hashes), indent=2))


if __name__ == "__main__":
    main()
