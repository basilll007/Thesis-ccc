"""Synthetic multi-tumour verification for the E1b full-PDAC path.

Builds a fake CosMx-like h5ad (16 sections / 13 tumours, 3 of them duplicated) and runs
pdac_full_es() against it in a TEMP directory. Never touches results/phase1_e1/.

Run:  .venv/bin/python -I src/phase1/test_e1b_synthetic.py
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e1_continuous_es_and_power as E  # noqa: E402

RNG = np.random.default_rng(0)
# Use the REAL 16-section / 13-tumour crosswalk so the synthetic exercises the same
# folds.csv mapping path the real data takes (3 tumours contribute 2 sections each).
_F = pd.read_csv(E.ROOT / "model_dev/results/phase1/folds.csv", dtype=str)
PAIRS = [(t, s) for s, t in zip(_F.section, _F.tumour)]


def build(path: Path, n_per_section=600, t_frac=0.117):
    genes = ["EPCAM", "KRT8", "CD3E", "CD8A", "ACTA2", "PDGFRB", "ITGAX", "C1QA", "CD163",
             "CXCL12", "CXCR4", "PTN", "SDC4"] + E.S_GENES
    rows, meta = [], []
    for tum, sec in PAIRS:
        n = n_per_section
        # Two spatial regimes so E has something real to measure.
        excluded = (abs(hash(tum)) % 2) == 0
        x = RNG.uniform(0, 400, n)
        y = RNG.uniform(0, 400, n)
        r = np.hypot(x - 200, y - 200)
        is_tum = r < 140
        ct = np.where(is_tum, "Malignant", "CAF").astype(object)
        # T cells: in the stromal rim when "excluded", spread through the nest otherwise.
        n_T = int(n * t_frac)
        if excluded:
            cand = np.flatnonzero(r > 150)
        else:
            cand = np.flatnonzero(r < 200)
        pick = RNG.choice(cand, size=min(n_T, len(cand)), replace=False)
        ct[pick] = RNG.choice(["CD8+ T", "CD4+ T", "Treg"], size=len(pick))
        # A few QC-failed cells, as in the real annotation.
        ct[RNG.choice(n, size=max(1, n // 50), replace=False)] = "Noise"
        X = RNG.poisson(0.4, size=(n, len(genes))).astype(np.float32)
        rows.append(sp.csr_matrix(X))
        meta.append(pd.DataFrame({
            # Real verified schema: pixel coordinates, Area in px^2, sample_id as section.
            "sample_id": sec, "donor": tum, "annotation_majortypes": ct,
            "CenterX_global_px": x / 0.18, "CenterY_global_px": y / 0.18,
            "Area": RNG.integers(2000, 9000, n),
            "Mean.PanCK": np.where(ct == "Malignant", RNG.normal(40, 8, n), RNG.normal(8, 3, n)).clip(0),
            "Mean.CD3": np.where(np.isin(ct, ["CD8+ T", "CD4+ T", "Treg"]),
                                 RNG.normal(90, 15, n), RNG.normal(15, 5, n)).clip(0),
            "Mean.CD45": RNG.normal(50, 10, n).clip(0),
            "Mean.DAPI": RNG.normal(30, 6, n).clip(0),
            "Mean.MembraneStain": RNG.normal(1200, 200, n).clip(0),
        }))
    obs = pd.concat(meta, ignore_index=True)
    obs.index = [f"c{i}" for i in range(len(obs))]
    var = pd.DataFrame({"probe_type": "Base"}, index=pd.Index(genes, name=None))
    a = ad.AnnData(X=sp.vstack(rows).tocsr(), obs=obs, var=var)
    a.write_h5ad(path)
    return a.shape


def main() -> None:
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        h5 = td / "raw_meta_data_final.h5ad"
        shape = build(h5)
        print(f"synthetic h5ad: {shape[0]} cells x {shape[1]} genes, "
              f"{len(PAIRS)} sections, {len({t for t, _ in PAIRS})} tumours")

        before = sorted(p.name for p in E.OUT.iterdir()) if E.OUT.exists() else []
        summary = E.pdac_full_es(np.random.default_rng(42), td, h5, breast_median_area=83.04)
        after = sorted(p.name for p in E.OUT.iterdir()) if E.OUT.exists() else []

        checks = {
            "results/phase1_e1 untouched": before == after,
            "16 sections parsed": summary["n_sections"] == 16,
            "13 tumours parsed": summary["n_tumours"] == 13,
            "no unmapped sections": summary["unmapped_sections"] == [],
            "output csv.gz written": (td / "e1_pdac_full_16sec_es_anchors.csv.gz").exists(),
            "summary json written": (td / "e1_pdac_full_13tumour_summary.json").exists(),
        }
        df = pd.read_csv(td / "e1_pdac_full_16sec_es_anchors.csv.gz")
        checks["is_immune_desert column present"] = "is_immune_desert" in df.columns
        checks["S_resid column present"] = "S_resid" in df.columns
        checks["no_compartment_support column present"] = "no_compartment_support" in df.columns
        checks["E is NaN exactly where no compartment support"] = bool(
            (df.E_exclusion.isna() == df.no_compartment_support).all())
        checks["every no-support row is NOT_TESTABLE"] = bool(
            (df[df.no_compartment_support].testable_status == "NOT_TESTABLE").all())
        checks["desert flag is orthogonal to testable_status"] = bool(
            df.is_immune_desert.nunique() > 1)
        ok = df[df.S_resid.notna()]
        checks["S_resid decorrelated from log1p(n_cells)"] = bool(
            abs(np.corrcoef(ok.S_resid, np.log1p(ok.n_cells))[0, 1]) < 1e-6)
        checks["intratumoral AND stromal T both nonzero"] = bool(
            df.n_T_intratumoral.sum() > 0 and df.n_T_peritumoral.sum() > 0)

        boots = summary["patient_level_independence"]
        r65 = boots[str(float(E.PRIMARY_R))]
        checks["patient-level bootstrap resamples tumours"] = (
            r65["E_vs_S"].get("resampling_unit") == "tumour"
            or r65["E_vs_S"]["status"] == "NOT_TESTABLE")
        checks["bootstrap uses <=13 clusters, never 16 sections"] = (
            r65["E_vs_S"].get("n_groups", 0) <= 13)
        checks["both E~S and E~S_resid reported"] = set(r65) == {"E_vs_S", "E_vs_S_resid"}

        for k, v in checks.items():
            print(f"  [{'PASS' if v else 'FAIL'}] {k}")
        print("\nbootstrap @ r=65 (sparse-T scenario):", json.dumps(r65, indent=2)[:400])

        # Second scenario: T-dense tissue so anchors clear the 25-T floor and the
        # EVALUATED bootstrap branch is genuinely exercised rather than short-circuited.
        h5d = td / "dense.h5ad"
        build(h5d, n_per_section=2600, t_frac=0.34)
        dense_dir = td / "dense"
        dense_dir.mkdir()
        ds = E.pdac_full_es(np.random.default_rng(42), dense_dir, h5d, breast_median_area=83.04)
        d65 = ds["patient_level_independence"][str(float(E.PRIMARY_R))]
        dchecks = {
            "dense: bootstrap actually EVALUATED": d65["E_vs_S"]["status"] == "EVALUATED",
            "dense: resampling unit is tumour": d65["E_vs_S"].get("resampling_unit") == "tumour",
            "dense: n_groups == 13 tumours (not 16 sections)": d65["E_vs_S"].get("n_groups") == 13,
            "dense: CI is finite": all(np.isfinite([d65["E_vs_S"]["ci95_low"], d65["E_vs_S"]["ci95_high"]])),
            "dense: S_resid bootstrap also EVALUATED": d65["E_vs_S_resid"]["status"] == "EVALUATED",
            "dense: some anchors TESTABLE": ds["anchor_counts_by_radius"][str(float(E.PRIMARY_R))]["TESTABLE"] > 0,
        }
        print("\ndense scenario:")
        for k, v in dchecks.items():
            print(f"  [{'PASS' if v else 'FAIL'}] {k}")
        print("\nbootstrap @ r=65 (dense):", json.dumps(d65, indent=2)[:700])
        checks.update(dchecks)
        n_fail = sum(1 for v in checks.values() if not v)
        print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed")
        sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
