"""GSE311609 breast only. Explicit --download retrieves 76 files. Default audits offline."""

import argparse
import gzip
import hashlib
import json
import re
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.sparse import csc_matrix

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/gse311609_breast_xenium"
OUT = ROOT / "results/phase1_g0_gse311609"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE311609&targ=gsm&form=text&view=brief"
COHORT = "GSE311609_breast_xenium"
SUFFIXES = (
    "cell_feature_matrix.h5",
    "cells.parquet.gz",
    "cell_boundaries.parquet.gz",
    "nucleus_boundaries.parquet.gz",
)
SECTIONS = [
    "B17",
    "B16",
    "B15",
    "B14",
    "B2",
    "B13",
    "B12",
    "B11",
    "B10",
    "B4",
    "B9",
    "B8",
    "B7",
    "B6",
    "B3",
    "B5",
    "B1_1",
    "B1_2",
    "B1_3",
]
MAP = {f"GSM{9509156+i}": (s.split("_")[0], s) for i, s in enumerate(SECTIONS)}
S = "CD274 CTLA4 LAG3 HAVCR2 TIGIT FOXP3 CD86 MRC1 PDCD1".split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for buf in iter(lambda: f.read(1048576), b""):
            h.update(buf)
    return h.hexdigest()


def expected(gsm, suffix):
    patient, section = MAP[gsm]
    filename = f"{gsm}_breast_breast_{patient}_{section}_{suffix}"
    return dict(
        cohort=COHORT,
        gsm=gsm,
        patient_id=patient,
        section_id=section,
        kind=suffix,
        path=f"{gsm}_{patient}_{section}/{filename}",
        url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9509nnn/{gsm}/suppl/{filename}",
    )


def discover(text):
    rows = []
    for block in re.split(r"(?m)^\^SAMPLE = ", text)[1:]:
        gsm = block.splitlines()[0].strip()
        if gsm not in MAP:
            continue
        require(re.search(r"(?im)^!Sample_title = .*breast", block), gsm)
        urls = [
            u.strip().replace("ftp://", "https://")
            for u in re.findall(r"(?m)^!Sample_supplementary_file = (.*)", block)
        ]
        for suffix in SUFFIXES:
            row = expected(gsm, suffix)
            require(urls.count(row["url"]) == 1, row["url"])
            rows.append(row)
    require(
        len(set(r["url"] for r in rows)) == len(rows) == 76, "incomplete GEO listing"
    )
    return sorted(rows, key=lambda r: (r["gsm"], SUFFIXES.index(r["kind"])))


def verify(rows, root):
    require(
        len(rows) == 76 and len({r["url"] for r in rows}) == 76, "manifest coverage"
    )
    for row in rows:
        require(row["gsm"] in MAP and row["kind"] in SUFFIXES, "foreign accession")
        require(
            all(row[k] == v for k, v in expected(row["gsm"], row["kind"]).items()),
            "foreign cohort or path",
        )
        p = root / row["path"]
        require(
            p.stat().st_size == row["bytes"] > 0 and sha(p) == row["sha256"],
            f"checksum mismatch {p.name}",
        )


def fetch(row):
    p = RAW / row["path"]
    p.parent.mkdir(parents=True, exist_ok=True)
    part = p.with_suffix(p.suffix + ".part")
    if not p.exists():
        subprocess.run(
            [
                "curl",
                "-fsS",
                "--proto",
                "=https",
                "--retry",
                "4",
                "--retry-all-errors",
                "--max-time",
                "180",
                "-o",
                str(part),
                row["url"],
            ],
            check=True,
        )
        if row["kind"].endswith("h5"):
            with h5py.File(part) as f:
                require("matrix" in f, "bad matrix")
        else:
            with gzip.open(part) as f:
                require(pq.ParquetFile(f).metadata.num_rows > 0, "bad parquet")
        part.rename(p)
    print(p.name, p.stat().st_size, flush=True)
    return dict(row, bytes=p.stat().st_size, sha256=sha(p))


def download():
    RAW.mkdir(exist_ok=True, parents=True)
    manifest = RAW / "MANIFEST_SHA256.json"
    if manifest.exists():
        verify(json.loads(manifest.read_text()), RAW)
        return
    listing = subprocess.check_output(["curl", "-fsSL", "--retry", "3", GEO], text=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(fetch, discover(listing)))
    verify(rows, RAW)
    with manifest.open("x") as f:
        json.dump(rows, f, indent=2)


AXES = """TGFB1-TGFBR1 TGFB1-TGFBR2 EGF-EGFR FGF2-FGFR1 VEGFA-KDR CXCL12-CXCR4
CCL2-CCR2 CCL5-CCR5 CXCL9-CXCR3 CXCL10-CXCR3 TNF-TNFRSF1A IFNG-IFNGR1 IL6-IL6R
IL1B-IL1R1 HGF-MET PDGFB-PDGFRA PDGFB-PDGFRB JAG1-NOTCH1 CD274-PDCD1 MIF-CD74
CD86-CTLA4 CD80-CTLA4 CD80-CD28 CD86-CD28 PDCD1LG2-PDCD1 LGALS9-HAVCR2 SPP1-CD44
FN1-ITGB1 CCL19-CCR7 CCL21-CCR7 CXCL12-ACKR3 PTN-SDC4 CXCL13-CXCR5""".split()
FOCUS = set(S) | {g for axis in AXES for g in axis.split("-")}
UNITS_SOURCE = "https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-understanding-outputs"
NAMES = [
    "gse311609_cohort_manifest.csv",
    "gse311609_h1_gene_detection_by_section.csv",
    "gse311609_h1_lr_axis_testability.csv",
    "G0b_SUMMARY.json",
]


def load_parquet(p):
    with gzip.open(p) as f:
        return pq.read_table(f).to_pandas()


def areas(v):
    require(np.isfinite(v).all() and (v > 0).all(), "invalid areas")
    return dict(
        zip(
            [
                "min_area_um2",
                "p10_area_um2",
                "median_area_um2",
                "p90_area_um2",
                "max_area_um2",
            ],
            np.quantile(v, [0, 0.1, 0.5, 0.9, 1]).tolist(),
        )
    )


def boundary_check(path, cells):
    vertices = load_parquet(path)
    require(
        not vertices.cell_id.isna().any()
        and np.isfinite(vertices[["vertex_x", "vertex_y"]]).all().all(),
        "invalid boundary",
    )
    bounds = vertices.groupby("cell_id", sort=False).agg(
        xmin=("vertex_x", "min"),
        xmax=("vertex_x", "max"),
        ymin=("vertex_y", "min"),
        ymax=("vertex_y", "max"),
        n=("vertex_x", "size"),
    )
    require(
        bounds.index.isin(cells.index).all() and bounds.n.min() >= 3,
        "unknown cell or incomplete boundary",
    )
    if "nucleus_boundaries" in path.name:
        return {"n_nucleus_boundary_ids": len(bounds)}
    require(len(bounds) == len(cells), "missing cell polygons")
    c = cells.loc[bounds.index]
    match = c.x_centroid.between(bounds.xmin, bounds.xmax) & c.y_centroid.between(
        bounds.ymin, bounds.ymax
    )
    require(match.mean() > 0.95, "centroid and boundary coordinate frame mismatch")
    return {
        "n_cell_boundary_ids": len(bounds),
        "centroid_in_cell_bbox_fraction": float(match.mean()),
    }


def section(gsm, root):
    def path(suffix):
        return root / expected(gsm, suffix)["path"]

    patient, section_id = MAP[gsm]
    meta = dict(cohort=COHORT, gsm=gsm, patient_id=patient, section_id=section_id)
    c = load_parquet(path(SUFFIXES[1])).set_index("cell_id", verify_integrity=True)
    require(
        len(c) > 0 and not c.index.hasnans and (c.index.str.strip() != "").all(),
        "invalid cell keys",
    )
    coords = c[["x_centroid", "y_centroid"]]
    require(np.isfinite(coords).all().all(), "invalid centroids")
    with h5py.File(path(SUFFIXES[0])) as f:
        m = f["matrix"]
        ids = pd.Index(m["barcodes"].asstr()[:])
        require(
            ids.is_unique and len(ids) == len(c) and ids.isin(c.index).all(),
            "barcode mismatch",
        )
        idx = m["features/feature_type"].asstr()[:] == "Gene Expression"
        names = m["features/name"].asstr()[:][idx]
        ensembl = m["features/id"].asstr()[:][idx]
        panel = dict(zip(names.tolist(), ensembl.tolist()))
        require(
            len(panel) == len(names) == len(set(ensembl)) > 0
            and all(panel)
            and all(panel.values()),
            "invalid gene mapping",
        )
        matrix = csc_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]
        )
        matrix.check_format(full_check=True)
        require(
            np.issubdtype(matrix.dtype, np.integer) and (matrix.data >= 0).all(),
            "invalid counts",
        )
        x = matrix[idx, :].tocsr()
        x.sum_duplicates()
        x.eliminate_zeros()
        require(
            np.array_equal(
                np.asarray(x.sum(axis=0)).ravel(), c.loc[ids, "transcript_counts"]
            ),
            "cell transcript totals disagree",
        )
        hits = dict(zip(names, np.diff(x.indptr)))
        totals = dict(zip(names, np.asarray(x.sum(axis=1)).ravel()))
    stats = dict(
        **meta,
        n_cells=len(c),
        n_genes=len(panel),
        coordinate_units="um",
        area_units="um2",
        x_min_um=float(c.x_centroid.min()),
        x_max_um=float(c.x_centroid.max()),
        y_min_um=float(c.y_centroid.min()),
        y_max_um=float(c.y_centroid.max()),
        n_duplicate_centroids=int(coords.duplicated().sum()),
        n_transcripts=int(c.transcript_counts.sum()),
        **areas(c.cell_area),
        **boundary_check(path(SUFFIXES[2]), c),
        **boundary_check(path(SUFFIXES[3]), c),
    )
    records = []
    for gene in sorted(set(panel) | FOCUS):
        row = dict(
            **meta,
            gene=gene,
            gene_id=panel.get(gene),
            on_panel=gene in panel,
            n_cells=len(c),
            s_gene=gene in S,
            lr_gene=any(gene in a.split("-") for a in AXES),
        )
        if gene in panel:
            rate = float(hits[gene] / len(c))
            row.update(
                n_detected=int(hits[gene]),
                transcripts=int(totals[gene]),
                detection_rate=rate,
                zero_fraction=1 - rate,
                lt_1pct=rate < 0.01,
                lt_10pct=rate < 0.1,
            )
        records.append(row)
    return stats, records, panel, c.cell_area.to_numpy()


def cohort_check(df):
    require(set(df.cohort) == {COHORT}, "cross-cohort pooling")
    require(
        len(df) == len(MAP)
        and dict(zip(df.gsm, zip(df.patient_id, df.section_id))) == MAP,
        "invalid patient multiplicity or section mapping",
    )


def screen(genes):
    """Use cells within patient, then equal patient weight. No cross-patient pooling."""
    require(set(genes.cohort) == {COHORT}, "cross-cohort pooling")
    focal = genes[genes.gene.isin(FOCUS)]
    require(
        not focal.duplicated(["gene", "section_id"]).any()
        and len(focal) == len(FOCUS) * 19,
        "incomplete gene grid",
    )
    by = focal.groupby(["patient_id", "gene"]).agg(
        hits=("n_detected", "sum"),
        n=("n_cells", "sum"),
        measured=("on_panel", "all"),
        sections=("gsm", "nunique"),
    )
    by["rate"] = (by.hits / by.n).where(by.measured)
    rates = by.rate.unstack()
    require(len(rates) == 17, "invalid patient count")
    output = []
    for item in AXES + S:
        components = item.split("-")
        values = rates[components]
        limit = values.min(axis=1, skipna=False)
        for patient in [*rates.index, "ALL"]:
            pop = patient == "ALL"
            subset = limit if pop else limit.loc[[patient]]
            complete = bool(subset.notna().all())
            score = float(np.median(subset)) if complete else None
            status = "TESTABLE" if complete and score >= 0.01 else "NOT_TESTABLE"
            reason = (
                "panel_absent"
                if not complete
                else (
                    "extreme_sparsity_lt_1pct"
                    if score < 0.01
                    else "meets_detection_floor"
                )
            )

            def rate(gene):
                if not gene or not complete:
                    return None
                return float(
                    values[gene].median() if pop else values.loc[patient, gene]
                )

            output.append(
                dict(
                    cohort=COHORT,
                    scope="population" if pop else "patient",
                    patient_id=patient,
                    axis_name=item,
                    kind="S_gene" if item in S else "LR",
                    ligand=components[0] if item in AXES else None,
                    receptor=components[-1] if item in AXES else None,
                    first_gene_rate=rate(components[0]),
                    second_gene_rate=rate(components[1] if item in AXES else None),
                    panel_complete=complete,
                    limiting_detection_rate=score,
                    n_patients=len(subset),
                    n_patients_measured=int(subset.notna().sum()),
                    n_patients_ge_1pct=int(subset.ge(0.01).sum()),
                    n_patients_ge_10pct=int(subset.ge(0.1).sum()),
                    status=status,
                    primary_reason=reason,
                )
            )
    return pd.DataFrame(output), rates


def validate(cohort, genes, axes):
    cohort_check(cohort)
    for df, cols in [
        (
            cohort,
            "gsm patient_id section_id n_cells median_area_um2 n_genes x_min_um x_max_um y_min_um y_max_um",
        ),
        (genes, "gsm patient_id section_id gene on_panel n_cells"),
        (axes, "scope patient_id kind axis_name status primary_reason n_patients"),
    ]:
        names = cols.split()
        require(
            set(names) <= set(df)
            and not df[names].isna().any().any()
            and set(df.cohort) == {COHORT},
            "schema",
        )
        require(not np.isinf(df.select_dtypes("number").to_numpy()).any(), "nonfinite")
    require(
        {"n_detected", "detection_rate", "lt_1pct", "lt_10pct"} <= set(genes),
        "gene measurement schema",
    )
    measured = genes[genes.on_panel]
    require(
        not genes.duplicated(["gsm", "gene"]).any()
        and measured.groupby("gsm").size().to_dict()
        == cohort.set_index("gsm").n_genes.to_dict(),
        "panel size",
    )
    require(
        measured.detection_rate.between(0, 1).all()
        and np.allclose(measured.detection_rate, measured.n_detected / measured.n_cells)
        and measured.lt_1pct.eq(measured.detection_rate < 0.01).all()
        and measured.lt_10pct.eq(measured.detection_rate < 0.1).all()
        and genes.loc[
            ~genes.on_panel, ["n_detected", "detection_rate", "lt_1pct", "lt_10pct"]
        ]
        .isna()
        .all()
        .all(),
        "measurement schema",
    )
    require(
        len(axes) == 42 * 18
        and not axes.duplicated(["axis_name", "patient_id"]).any()
        and set(axes.axis_name) == set(AXES + S)
        and set(axes.patient_id) == set(cohort.patient_id) | {"ALL"}
        and axes.status.isin(["TESTABLE", "NOT_TESTABLE"]).all(),
        "screen schema",
    )


def audit():
    manifest = RAW / "MANIFEST_SHA256.json"
    rows = json.loads(manifest.read_text())
    verify(rows, RAW)
    records, sections, panels = [], [], []
    area_by = {}
    for gsm, (patient, sid) in MAP.items():
        stats, data, panel, area = section(gsm, RAW)
        sections.append(stats)
        records.extend(data)
        panels.append(panel)
        area_by.setdefault(patient, []).append(area)
        print(gsm, sid, len(area), len(panel), flush=True)
    for gene in set.union(*(set(p) for p in panels)):
        require(
            len({p[gene] for p in panels if gene in p}) == 1, "unstable gene ID " + gene
        )
    common = set.intersection(*(set(p) for p in panels))
    cohort = pd.DataFrame(sections)
    cohort_check(cohort)
    genes = pd.DataFrame(records)
    axes, rates = screen(genes)
    validate(cohort, genes, axes)
    highlighted = {}
    for gene in sorted(set(S) | {"TGFB1", "CXCL12", "CXCR4"}):
        v = rates[gene].dropna()
        highlighted[gene] = dict(
            n_measured=len(v),
            n_ge_1pct=int((v >= 0.01).sum()),
            n_ge_10pct=int((v >= 0.1).sum()),
            min_median_max_rate=(
                np.quantile(v, [0, 0.5, 1]).tolist() if len(v) else None
            ),
        )
    pop = axes[axes.scope == "population"]
    summary = dict(
        cohort=COHORT,
        geo=GEO,
        files=len(rows),
        bytes=sum(r["bytes"] for r in rows),
        manifest_sha256=sha(manifest),
        script_sha256=sha(Path(__file__)),
        n_cells=int(cohort.n_cells.sum()),
        n_sections=len(sections),
        n_patients=len(area_by),
        n_genes_intersection=len(common),
        n_genes_union=len(set.union(*(set(p) for p in panels))),
        identical_panels=all(p == panels[0] for p in panels),
        s_present=sorted(set(S) & common),
        s_absent=sorted(set(S) - common),
        complete_lr_axes=[a for a in AXES if set(a.split("-")) <= common],
        population_pass=pop.loc[pop.status == "TESTABLE", "axis_name"].tolist(),
        patient_area={
            patient: dict(
                n_sections=len(parts),
                n_cells=sum(map(len, parts)),
                **areas(np.concatenate(parts)),
            )
            for patient, parts in area_by.items()
        },
        patient_detection=highlighted,
        coordinate_source=UNITS_SOURCE,
        units="Xenium cell summary fields in um and um2 per vendor schema. Centroid alignment checked against boundary boxes. No independent image calibration.",
        screening="All cells before QC. Patient detection is positive cells divided by observed cells, combining B1 sections within B1. Require each component on all sections. Pair rate is minimum of component rates. Population summary uses median of 17 patient-level limiting rates, threshold >=0.01. A descriptive screen only, without cell-type restriction, background calibration, power or spatial coexpression inference.",
        versions=dict(
            pandas=pd.__version__, numpy=np.__version__, h5py=h5py.__version__
        ),
    )
    OUT.mkdir(exist_ok=True, parents=True)
    outputs = {
        k: df.to_csv(index=False, lineterminator="\n").encode()
        for k, df in zip(NAMES, [cohort, genes, axes])
    }
    summary["output_sha256"] = {
        k: hashlib.sha256(v).hexdigest() for k, v in outputs.items()
    }
    outputs[NAMES[-1]] = (
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n"
    ).encode()
    for k, v in outputs.items():
        if (OUT / k).exists() and (OUT / k).read_bytes() != v:
            raise FileExistsError(k)
    for k, v in outputs.items():
        if not (OUT / k).exists():
            with (OUT / k).open("xb") as f:
                f.write(v)
    print(json.dumps(highlighted, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    if parser.parse_args().download:
        download()
    audit()
