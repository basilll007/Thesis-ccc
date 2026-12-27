"""E3_REAL: patient-grouped ML baselines on BOTH real multi-patient cohorts, strictly separate.

Cohort 1  GSE311609 breast Xenium : 17 patients / 19 sections. Targets S_suppression (1A), E_exclusion (1B).
Cohort 2  PDAC CosMx              : 13 tumours / 16 sections. Targets E_exclusion (2A), is_immune_desert (2B).
                                     S_suppression is formally NOT_TESTABLE (10 anchors, 1 tumour) and is NOT fitted.

Three feature sets per target, so Stage E4 gets the spatial stop-rule delta:
  technical   : n_cells, total_area_um2, median_cell_area_um2, anchor_library_size, section_median_area
                (+ slide_arm for PDAC, per the E1d batch finding)
  non_spatial : masked log1p-normalised expression of the ANCHOR CELL itself   + technical
  spatial     : masked log1p-normalised expression of the 65 um NEIGHBOURHOOD  + anchor + technical

Masking is identical across feature sets, so the spatial minus non-spatial delta is attributable to
spatial content and not to a normalisation difference.

Run:  .venv/bin/python -I src/phase1/run_e3_real_cohorts.py [--smoke]
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src" / "phase1"))

import e3_traditional_ml_baselines as E3  # noqa: E402
import e1_continuous_es_and_power as LOCKED  # noqa: E402
import g0_gse311609_intake as intake  # noqa: E402

OUT = ROOT / "results" / "phase1_e3"
BREAST_ANCHORS = ROOT / "results/phase1_gse311609/e1_gse311609_19sec_es_anchors.csv.gz"
PDAC_ANCHORS = ROOT / "results/phase1_e1/e1_pdac_full_16sec_es_anchors.csv.gz"
PDAC_H5AD = ROOT / "data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad"

SEED = 42
RADIUS = 65.0
CAP_PER_PATIENT = 2000

S_GENES = list(LOCKED.S_GENES)
TYPING_GENES = sorted({g for v in LOCKED.TYPING.values() for g in v})
# Canonical PDAC T/tumour markers to mask for the E target (supplied by the coordinator).
PDAC_TYPING = ["CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD4", "TRAC", "EPCAM", "KRT7",
               "KRT8", "KRT18", "KRT19", "KRT5", "KRT6A", "KRT14", "KRT17", "MUC1", "CEACAM6"]

TECHNICAL = ["n_cells", "total_area_um2", "median_cell_area_um2",
             "anchor_library_size", "section_median_area"]


def cap(frame: pd.DataFrame, patients: pd.Series, n: int, seed: int = SEED) -> np.ndarray:
    """Deterministic per-patient cap. Returns positional indices to keep."""
    rng = np.random.default_rng(seed)
    keep = []
    for p in sorted(patients.unique()):
        idx = np.flatnonzero((patients == p).to_numpy())
        keep.append(idx if len(idx) <= n else rng.choice(idx, size=n, replace=False))
    return np.sort(np.concatenate(keep))


# --------------------------------------------------------------------- breast loading

def load_breast_section(gsm: str):
    def path(k):
        return intake.RAW / intake.expected(gsm, intake.SUFFIXES[k])["path"]

    cells = intake.load_parquet(path(1)).set_index("cell_id", verify_integrity=True)
    with h5py.File(path(0)) as f:
        m = f["matrix"]
        ids = m["barcodes"].asstr()[:]
        cells = cells.loc[ids]
        names = m["features/name"].asstr()[:]
        gene = m["features/feature_type"].asstr()[:] == "Gene Expression"
        mat = sparse.csc_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
        raw = pd.DataFrame(mat[gene].T.toarray(), columns=names[gene], index=cells.index)
    raw = raw.loc[:, ~raw.columns.duplicated()]
    return cells, raw


def breast_features(anchors: pd.DataFrame) -> tuple[pd.DataFrame, list[str], list[str]]:
    """Per-anchor technical + anchor-own raw counts + 65 um neighbourhood summed raw counts."""
    parts = []
    for gsm, sub in anchors.groupby("gsm", sort=True):
        cells, raw = load_breast_section(gsm)
        xy = cells[["x_centroid", "y_centroid"]].to_numpy(float)
        area = cells["cell_area"].to_numpy(float)
        tree = cKDTree(xy)
        pos = pd.Series(np.arange(len(cells)), index=cells.index)
        ai = pos.reindex(sub.anchor_cell_id.astype(str)).to_numpy()
        if np.isnan(ai).any():
            raise ValueError(f"{gsm}: anchor_cell_id not found in cells")
        ai = ai.astype(int)
        counts = raw.to_numpy(dtype=np.int32)
        lib = counts.sum(axis=1)

        nb_lists = tree.query_ball_point(xy[ai], RADIUS)
        nbr = np.zeros((len(ai), counts.shape[1]), dtype=np.int64)
        tot_area = np.zeros(len(ai))
        med_area = np.zeros(len(ai))
        for k, nb in enumerate(nb_lists):
            nb = np.asarray(nb, dtype=int)
            nbr[k] = counts[nb].sum(axis=0)
            tot_area[k] = area[nb].sum()
            med_area[k] = np.median(area[nb])
        part = pd.DataFrame(index=sub.index)
        part["n_cells"] = sub.n_cells.to_numpy(float)
        part["total_area_um2"] = tot_area
        part["median_cell_area_um2"] = med_area
        part["anchor_library_size"] = lib[ai].astype(float)
        part["section_median_area"] = float(np.median(area))
        anchor_raw = pd.DataFrame(counts[ai], columns=raw.columns, index=sub.index)
        nbr_raw = pd.DataFrame(nbr, columns=raw.columns, index=sub.index)
        parts.append((part, anchor_raw, nbr_raw))
        print(f"  {gsm}: {len(sub)} anchors", flush=True)
        del cells, raw, counts, nbr
    tech = pd.concat([p[0] for p in parts])
    a_raw = pd.concat([p[1] for p in parts])
    n_raw = pd.concat([p[2] for p in parts])
    return tech, a_raw, n_raw


# ----------------------------------------------------------------------- pdac loading

def pdac_features(anchors: pd.DataFrame):
    import anndata as ad_mod
    adata = ad_mod.read_h5ad(PDAC_H5AD, backed="r")
    genes = list(adata.var_names)
    base = (adata.var["probe_type"].astype(str) == "Base").to_numpy()
    base_cols = [genes[j] for j in np.flatnonzero(base)]
    parts = []
    for sec, sub in anchors.groupby("section", sort=True):
        m = (adata.obs["sample_id"].astype(str) == sec).to_numpy()
        s = adata[m]
        o = s.obs
        xy = np.c_[o["CenterX_global_px"].to_numpy(float),
                   o["CenterY_global_px"].to_numpy(float)] * LOCKED.COSMX_UM_PER_PX
        area = o["Area"].to_numpy(float) * (LOCKED.COSMX_UM_PER_PX ** 2)
        M = sparse.csc_matrix(s.to_memory().X)
        counts = np.asarray(M[:, np.flatnonzero(base)].todense()).astype(np.int32)
        lib = counts.sum(axis=1)
        tree = cKDTree(xy)
        ai = sub.anchor_cell_index.to_numpy(int)
        nb_lists = tree.query_ball_point(xy[ai], RADIUS)
        nbr = np.zeros((len(ai), counts.shape[1]), dtype=np.int64)
        tot_area = np.zeros(len(ai)); med_area = np.zeros(len(ai))
        for k, nb in enumerate(nb_lists):
            nb = np.asarray(nb, dtype=int)
            nbr[k] = counts[nb].sum(axis=0)
            tot_area[k] = area[nb].sum()
            med_area[k] = np.median(area[nb])
        part = pd.DataFrame(index=sub.index)
        part["n_cells"] = sub.n_cells.to_numpy(float)
        part["total_area_um2"] = tot_area
        part["median_cell_area_um2"] = med_area
        part["anchor_library_size"] = lib[ai].astype(float)
        part["section_median_area"] = float(np.median(area))
        part["slide_arm"] = 1.0 if "-a" in sec else 0.0      # E1d batch safeguard
        parts.append((part,
                      pd.DataFrame(counts[ai], columns=base_cols, index=sub.index),
                      pd.DataFrame(nbr, columns=base_cols, index=sub.index)))
        print(f"  {sec}: {len(sub)} anchors", flush=True)
        del counts, nbr, M
    adata.file.close()
    return (pd.concat([p[0] for p in parts]), pd.concat([p[1] for p in parts]),
            pd.concat([p[2] for p in parts]))


# ------------------------------------------------------------------------- evaluation

def run_target(tag, cohort, task, target, patients, tech, a_raw, n_raw, held_out,
               technical_cols, outdir, note=""):
    """Run the 6-model ladder on technical / non_spatial / spatial feature sets."""
    a_log = E3.masked_log_counts(a_raw, held_out)
    n_log = E3.masked_log_counts(n_raw, held_out)
    a_log.columns = [f"anchor_{c}" for c in a_log.columns]
    n_log.columns = [f"nbr_{c}" for c in n_log.columns]

    support_hash = E3.digest({"tag": tag, "n": int(len(tech)),
                              "patients": sorted(patients.unique().tolist()),
                              "held_out": sorted(held_out)})
    results = {}
    sets = {
        "technical": (pd.DataFrame(index=tech.index), technical_cols),
        "non_spatial": (a_log, technical_cols),
        "spatial": (pd.concat([a_log, n_log], axis=1), technical_cols),
    }
    for name, (feat, tcols) in sets.items():
        frame = pd.concat([feat, tech[tcols]], axis=1)
        frame.index = frame.index.astype(str)
        if name == "technical":
            # evaluate() demands a non-empty 'features' group; use the first technical
            # column as the feature group and the rest as technical, so the row is a
            # genuine technical-only baseline with no molecular input.
            features = [tcols[0]]
            technical = tcols[1:]
        else:
            features = list(feat.columns)
            technical = list(tcols)
        deps = {}
        for c in features + technical:
            if c.startswith("anchor_"):
                deps[c] = [c[len("anchor_"):], "library_size"]
            elif c.startswith("nbr_"):
                deps[c] = [c[len("nbr_"):], "library_size", "neighbourhood_65um"]
            else:
                deps[c] = ["segmentation", "qc"]
        cfg = E3.Config(task=task, cohort=cohort, target_version=tag,
                        support_hash=support_hash, seed=SEED)
        outdir.mkdir(parents=True, exist_ok=True)
        try:
            res = E3.evaluate(frame, target.to_numpy(float), patients.astype(str).to_numpy(),
                              features=features, technical=technical, dependencies=deps,
                              forbidden=held_out, cfg=cfg)
            # Use the library's own writer so metrics/oof/patients land as real CSVs
            # (E4's stop rule consumes the per-patient OOF vectors directly).
            run_dir = outdir / f"{tag}__{name}"
            run_dir.mkdir(parents=True, exist_ok=True)
            manifest = E3.save_run(res, run_dir, f"run_e3_real_cohorts.py {tag} {name}")
            summary = {
                "run_dir": str(manifest.parent.relative_to(ROOT)),
                "pooled": {m: {k: float(v) for k, v in
                               res["metrics"].query("model == @m and fold == 'pooled'")
                               .set_index("metric").value.items()}
                           for m in cfg.models},
                "comparisons": res["comparisons"],
            }
            results[name] = summary
            print(f"    [{name}] ok -> {manifest.parent.name}", flush=True)
        except Exception as exc:  # report, never silently skip
            results[name] = {"error": f"{type(exc).__name__}: {exc}"}
            print(f"    [{name}] FAILED {type(exc).__name__}: {exc}", flush=True)
    (outdir / f"{tag}_summary.json").write_text(
        json.dumps({"tag": tag, "cohort": cohort, "task": task, "note": note,
                    "n_anchors": int(len(tech)), "n_patients": int(patients.nunique()),
                    "anchors_per_patient": patients.value_counts().sort_index().to_dict(),
                    "held_out_genes": sorted(held_out),
                    "support_hash": support_hash,
                    "results": results}, indent=2, default=str) + "\n")
    return results


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="tiny subset, validates wiring only")
    ap.add_argument("--cohort", choices=["breast", "pdac", "both"], default="both")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    if args.cohort in ("breast", "both"):
        print("== COHORT 1: GSE311609 breast ==", flush=True)
        an = pd.read_csv(BREAST_ANCHORS, low_memory=False)
        an = an[an.radius_um == RADIUS]
        an.index = (an.section_id.astype(str) + ":" + an.anchor_cell_id.astype(str))
        a1 = an[(an.testable_status == "TESTABLE") & (~an.edge_truncated.astype(bool))].copy()
        print(f"1A full: {len(a1)} anchors, {a1.patient_id.nunique()} patients", flush=True)
        if args.smoke:
            a1 = a1.iloc[cap(a1, a1.patient_id, 30)]
        sel = cap(a1, a1.patient_id, CAP_PER_PATIENT)
        a1c = a1.iloc[sel]
        print(f"1A capped: {len(a1c)} anchors (cap {CAP_PER_PATIENT}/patient)", flush=True)
        tech, a_raw, n_raw = breast_features(a1c)
        run_target("target1A_S_suppression", "gse311609_breast", "continuous",
                   a1c.S_suppression, a1c.patient_id, tech, a_raw, n_raw,
                   S_GENES, TECHNICAL, OUT / "gse311609_breast",
                   note=f"full {len(a1)} anchors capped to {len(a1c)} at {CAP_PER_PATIENT}/patient, seed {SEED}")

        b1 = an[(~an.edge_truncated.astype(bool)) & (~an.no_compartment_support.astype(bool))
                & an.E_exclusion.notna()].copy()
        print(f"1B full: {len(b1)} anchors, {b1.patient_id.nunique()} patients", flush=True)
        if args.smoke:
            b1 = b1.iloc[cap(b1, b1.patient_id, 30)]
        b1c = b1.iloc[cap(b1, b1.patient_id, CAP_PER_PATIENT)]
        print(f"1B capped: {len(b1c)} anchors", flush=True)
        tech, a_raw, n_raw = breast_features(b1c)
        run_target("target1B_E_exclusion", "gse311609_breast", "continuous",
                   b1c.E_exclusion, b1c.patient_id, tech, a_raw, n_raw,
                   S_GENES + TYPING_GENES, TECHNICAL, OUT / "gse311609_breast",
                   note=f"full {len(b1)} anchors capped to {len(b1c)}, seed {SEED}")

    if args.cohort in ("pdac", "both"):
        print("== COHORT 2: PDAC CosMx ==", flush=True)
        pn = pd.read_csv(PDAC_ANCHORS, dtype={"tumour": str}, low_memory=False)
        pn = pn[pn.radius_um == RADIUS].copy()
        pn.index = (pn.section.astype(str) + ":" + pn.anchor_cell_index.astype(str))
        valid = pn[~pn.no_compartment_support.astype(bool) & pn.E_exclusion.notna()].copy()
        print(f"2A full: {len(valid)} anchors, {valid.tumour.nunique()} tumours", flush=True)
        if args.smoke:
            valid = valid.iloc[cap(valid, valid.tumour, 30)]
        vc = valid.iloc[cap(valid, valid.tumour, CAP_PER_PATIENT)]
        tech, a_raw, n_raw = pdac_features(vc)
        tcols = TECHNICAL + ["slide_arm"]
        run_target("target2A_E_exclusion", "pdac_cosmx", "continuous",
                   vc.E_exclusion, vc.tumour, tech, a_raw, n_raw,
                   S_GENES + PDAC_TYPING, tcols, OUT / "pdac_cosmx",
                   note=f"full {len(valid)} capped to {len(vc)}; slide_arm in technical (E1d)")
        run_target("target2B_is_immune_desert", "pdac_cosmx", "binary",
                   vc.is_immune_desert.astype(int), vc.tumour, tech, a_raw, n_raw,
                   S_GENES + PDAC_TYPING, tcols, OUT / "pdac_cosmx",
                   note="binary n_T<5; same support as 2A")

        (OUT / "pdac_cosmx").mkdir(parents=True, exist_ok=True)
        (OUT / "pdac_cosmx" / "target2_S_suppression_NOT_TESTABLE.json").write_text(json.dumps({
            "target": "S_suppression", "cohort": "pdac_cosmx", "status": "NOT_TESTABLE",
            "reason": ("Only 10 r=65um anchors clear the eligibility floor and all 10 belong to a "
                       "single tumour (011). A patient-grouped model cannot be fitted on one "
                       "patient; no model was fitted and no score is reported."),
            "n_testable_anchors": 10, "n_tumours_with_testable": 1,
            "source": "results/phase1_e1/e1_pdac_full_13tumour_summary.json"}, indent=2) + "\n")

    print("done")


if __name__ == "__main__":
    main()
