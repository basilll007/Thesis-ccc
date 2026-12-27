"""Independent Phase 1 audit. Read scientific inputs only. Exit 1 on failed checks."""

import hashlib
import json
import re
import subprocess
import sys
from functools import lru_cache
from itertools import product
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.baseline.schemas import validate_manifest

DOC = ROOT / "docs/phase1_design"
OUT = DOC / "freebuff_qa"
G0, E1, E2 = [ROOT / "results" / ("phase1_" + stage) for stage in ("g0", "e1", "e2")]
RAW = ROOT / "data/raw/10x_xenium_breast"
S = "CD274 CTLA4 LAG3 HAVCR2 TIGIT FOXP3 CD86 MRC1 PDCD1".split()
checks = []
hashes = {}


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def track(p):
    key = p.relative_to(ROOT).as_posix()
    hashes.setdefault(key, digest(p))
    return p


def check(name, ok, detail):
    checks.append(dict(name=name, status="PASS" if ok else "FAIL", detail=str(detail)))


def frame(path, required="", **kwargs):
    d = pd.read_csv(track(path), **kwargs)
    if (
        d.empty
        or d.columns.duplicated().any()
        or np.isinf(d.select_dtypes("number")).any().any()
    ):
        raise ValueError(f"Invalid numeric data or headers in {path.name}")
    if required and d[required.split()].isna().any().any():
        raise ValueError(f"Required fields missing in {path.name}")
    return d


def read_json(p):
    def finite(value):
        if not np.isfinite(float(value)):
            raise ValueError("Nonfinite JSON")
        return float(value)

    return json.loads(track(p).read_text(), parse_constant=finite, parse_float=finite)


def hygiene():
    lines = [
        l for l in track(ROOT / "FINDINGS.md").read_text().splitlines() if "C17" in l
    ]
    check(
        "C17 withdrawal",
        lines and all("withdrawn" in l.lower() for l in lines),
        f"{len(lines)} C17 lines",
    )
    f = ROOT / "results/baseline_20261226/manifest.json"
    m = validate_manifest(track(f))
    track(f.parent / m["metrics_file"])
    check(
        "Smoke test and manifest schema", m.get("smoke_test_only") is True, m["purpose"]
    )


def g0():
    m = read_json(G0 / "g0_data_manifest_verified.json")
    files = {
        **{ROOT / k: v for k, v in m["input_sha256"].items()},
        **{G0 / k: v for k, v in m["output_sha256"].items()},
    }
    bad = [p.name for p, v in files.items() if digest(track(p)) != v]
    check("G0 provenance", not bad, f"{len(files)} digests, differences {bad}")
    g = frame(
        G0 / "h1_gene_detection_table.csv",
        "gene cohort section_or_scope measurement_available",
    )
    c = frame(
        G0 / "h1_celltype_and_tcell_counts.csv",
        "n_cells t_cell_count cohort section_or_scope",
    )
    a = frame(
        G0 / "h1_not_testable_stratification.csv",
        "cohort section_or_scope axis_name status primary_reason",
    )
    cols = ["n_detected", "detection_rate", "zero_fraction", "mean_raw"]
    ok = g[g.measurement_available]
    check(
        "G0 measurement schema",
        not ok[cols].isna().any().any()
        and g[~g.measurement_available][cols].isna().all().all()
        and np.allclose(ok.n_detected / ok.n_cells, ok.detection_rate)
        and np.allclose(ok.detection_rate + ok.zero_fraction, 1)
        and g[g.focal].groupby("section_or_scope").gene.nunique().eq(30).all()
        and not g.duplicated(["section_or_scope", "gene"]).any(),
        f"{len(g)} gene rows",
    )
    full = c[c.section_or_scope != "U5-a_crop"]
    check(
        "G0 population and axis keys",
        len(c) == 18
        and full.n_cells.sum() == 717493 + 7275
        and len(a) == 561
        and a.groupby("section_or_scope").axis_name.nunique().eq(33).all()
        and set(a.section_or_scope) == set(full.section_or_scope)
        and (
            a.status.eq("TESTABLE") == a.primary_reason.eq("testable_meets_g0_floor")
        ).all(),
        f"{len(c)} scopes, {len(a)} screens",
    )
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-m",
            "unittest",
            "discover",
            "-s",
            "tests",
            "-p",
            "test_phase1_g0.py",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    check(
        "G0 unittest rerun",
        proc.returncode == 0 and "Ran 8 tests" in proc.stderr,
        proc.stderr.strip().replace("\n", " "),
    )


def sensitivity():
    a = frame(
        E1 / "e1_pdac_one_section_per_tumour_sensitivity.csv",
        "annotation null selection n_tumours n_sig_q05 frac_z_positive median_ratio_z median_ratio_obs",
    )
    h = frame(
        ROOT / "results/pdac/v3_phase1/headline_by_null.csv", dtype={"tumour": str}
    )
    h = h.query(
        "sender=='CAF_fibroblast' and receiver=='T_cell' and ligand=='CXCL12' and receptor=='CXCR4'"
    )
    f = frame(ROOT / "model_dev/results/phase1/folds.csv", "section tumour", dtype=str)
    groups = f.groupby("tumour").section.apply(list).to_dict()
    expected = {}
    for (ann, null), sub in h.groupby(["annotation", "null"]):
        if (
            sub.set_index("section", verify_integrity=True).tumour.to_dict()
            != f.set_index("section").tumour.to_dict()
        ):
            raise ValueError("Tumour ID mismatch")
        if sub[["ratio_q_bh", "ratio_z", "ratio_obs"]].isna().any().any():
            raise ValueError("Missing input sensitivity statistics")
        for combo in product(*groups.values()):
            selected = sub[sub.section.isin(combo)]
            key = "|".join(
                f"{t}:{s}" for t, s in zip(groups, combo) if len(groups[t]) > 1
            )
            expected[ann, null, key] = [
                selected.tumour.nunique(),
                (selected.ratio_q_bh < 0.05).sum(),
                (selected.ratio_z > 0).mean(),
                selected.ratio_z.median(),
                selected.ratio_obs.median(),
            ]
    actual = a.set_index(["annotation", "null", "selection"], verify_integrity=True)
    cols = [
        "n_tumours",
        "n_sig_q05",
        "frac_z_positive",
        "median_ratio_z",
        "median_ratio_obs",
    ]
    failures = [
        k
        for k, v in expected.items()
        if k not in actual.index
        or not np.allclose(
            actual.loc[k, cols].values.astype(float), v, rtol=0, atol=0.00005001
        )
    ]
    check(
        "One section per tumour",
        len(expected) == len(actual) == 120
        and not failures
        and a.n_tumours.eq(13).all(),
        f"{len(actual)} rows, {len(failures)} mismatches across 8 selections × 15 strata",
    )


@lru_cache(maxsize=1)
def breast_inputs():
    with h5py.File(track(RAW / "cell_feature_matrix.h5")) as f:
        m = f["matrix"]
        base = m["features/feature_type"].asstr()[:] == "Gene Expression"
        x = csc_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]
        ).T[:, base]
        counts = pd.DataFrame(x.toarray(), columns=m["features/name"].asstr()[:][base])
        cells = frame(RAW / "cells.csv.gz", "cell_id x_centroid y_centroid")
        check(
            "Matrix alignment",
            np.array_equal(cells.cell_id, m["barcodes"].asstr()[:])
            and cells.cell_id.is_unique,
            counts.shape,
        )
    return counts, cells


def plan():
    text = track(DOC / "PRE_REGISTERED_ANALYSIS_PLAN.md").read_text()
    x, _ = breast_inputs()
    n = int((x.PDCD1 > 0).sum())
    total = int(x.PDCD1.sum())
    statements = re.findall(
        r"PDCD1[^.\n]{0,90}?(\d+) (?:positive )?cells[^.\n]{0,70}?(\d+) transcripts",
        text,
        re.I,
    )
    amendment = text.partition("### A1.3")[2].partition("###")[0]
    statements += re.findall(
        r"(\d+) cells of 7,275[^\n]{0,40}?(\d+) transcripts", amendment
    )
    check(
        "PDCD1 cells versus transcripts",
        bool(statements) and tuple(map(int, statements[-1])) == (n, total),
        f"Raw matrix {n} positive cells, {total} transcripts. Plan statements {statements}",
    )
    check(
        "Preregistered marker sets",
        all(
            re.search(r"\b" + g + r"\b", text.split("**S genes**")[1].split("\n")[0])
            for g in S
        )
        and not any(
            re.search(
                r"\b" + g + r"\b", text.split("**Typing genes**")[1].split("\n")[0]
            )
            for g in S
        ),
        "Nine S genes distinct from typing genes",
    )


def anchors():
    x, cells = breast_inputs()
    info = read_json(E1 / "e1_independence_and_summary.json")
    source = track(ROOT / "src/phase1/e1_continuous_es_and_power.py").read_text()
    panel = info["panel"]
    active = [g for g in S if (x[g] > 0).mean() >= 0.01]
    check(
        "S inclusion",
        set(active) == set(panel["S_genes_informative"])
        and set(S) - set(active) == set(panel["S_genes_dropped_low_detection"]),
        active,
    )
    for breast in (True, False):
        name = "Breast" if breast else "PDAC"
        file = (
            "e1_breast_xenium_es_anchors.csv"
            if breast
            else "e1_pdac_u5a_crop_geometric_e.csv"
        )
        d = frame(
            E1 / file,
            "anchor_cell_index radius_um n_cells n_T n_T_intratumoral n_T_peritumoral area_tumour_um2 area_stromal_um2 d_nearest_T_um tissue_coverage S_suppression n_informative_S_genes testable_status category",
        )
        check(
            name + " anchor schema",
            set(d.radius_um) == {30, 65, 100}
            and not d.duplicated(["anchor_cell_index", "radius_um"]).any()
            and d.groupby("anchor_cell_index").size().eq(3).all()
            and d.n_T.eq(d.n_T_intratumoral + d.n_T_peritumoral).all()
            and np.allclose(
                d.E_exclusion,
                np.log2((d.rho_T_peritumoral + 1e-6) / (d.rho_T_intratumoral + 1e-6)),
                equal_nan=True,
            ),
            f"{len(d)} anchor-radius rows",
        )
        check(
            name + " compartment identifiability",
            d.n_T_intratumoral.gt(0).any()
            and d.n_T_peritumoral.gt(0).any()
            and not re.search(r"n_T_in\s*=.*m_T\s*&\s*m_tum\)", source),
            f"{(d.n_T_intratumoral>0).sum()} rows with intratumour T, {(d.n_T_peritumoral>0).sum()} with peritumour T. Cell identity alone cannot define compartment.",
        )
        empty = (d.area_tumour_um2 <= 0) | (d.area_stromal_um2 <= 0)
        check(
            name + " undefined density guard",
            d.E_exclusion.isna().equals(empty)
            and d.rho_T_intratumoral.isna().equals(d.area_tumour_um2 <= 0)
            and d.rho_T_peritumoral.isna().equals(d.area_stromal_um2 <= 0)
            and d.no_compartment_support.equals(empty),
            f"{empty.sum()} rows must be flagged with missing E",
        )
        eligible = (d.n_T >= 25) & (d.n_informative_S_genes > 0) & ~empty
        check(
            name + " routing",
            (d.testable_status.eq("TESTABLE") == eligible).all()
            and d.loc[~eligible, "category"].eq("NOT_TESTABLE").all(),
            f"{eligible.sum()} eligible, {len(d)-eligible.sum()} retained as NOT_TESTABLE",
        )
        if not breast:
            token = "NOT_AVAILABLE_PENDING_H5AD"
            full_csv = E1 / "e1_pdac_full_16sec_es_anchors.csv.gz"
            full_json = E1 / "e1_pdac_full_13tumour_summary.json"
            full_available = full_csv.is_file() and full_json.is_file()
            check(
                "No fabricated PDAC S",
                d.S_suppression.eq(token).all()
                and d.S_status.eq(token).all()
                and d.n_informative_S_genes.eq(0).all()
                and not d.columns.str.startswith("S_raw_").any()
                and (
                    info["pdac_full_es_status"] == "AVAILABLE"
                    if full_available
                    else info["pdac_full_es_status"] == token
                ),
                "Crop S placeholder retained. Full status checked against both full-cohort outputs.",
            )
            continue
        primary = d[
            (d.radius_um == 65)
            & eligible
            & ~d.edge_truncated
            & (d.area_tumour_um2 > 0)
            & (d.area_stromal_um2 > 0)
        ]
        rho = primary.E_exclusion.corr(primary.S_suppression, method="spearman")
        reported = info["H2_0_independence_breast_r65"]
        check(
            "Primary 65 um supported estimate",
            reported["n_testable_anchors"] == len(primary)
            and abs(reported["spearman_rho"] - rho) <= 0.000051,
            f"Both areas positive in {len(primary)} non-edge eligible anchors, rho {rho:.4f}. Summary reports {reported['n_testable_anchors']} and {reported['spearman_rho']}.",
        )
        coords = cells[["x_centroid", "y_centroid"]].to_numpy()
        tree = cKDTree(coords)
        # Independent disk aggregate from untouched integer counts. No E1 functions imported.
        sf = x.drop(columns=S).sum(axis=1).to_numpy()
        y = x[active].to_numpy(dtype=float)
        errors = 0
        for radius, sub in d.groupby("radius_um"):
            disks = tree.query_ball_point(
                coords[sub.anchor_cell_index.to_numpy()], radius
            )
            raw = np.array([y[nb].sum(0) / sf[nb].sum() for nb in disks])
            stored = sub[["S_raw_" + g for g in active]].to_numpy(float)
            errors += int(
                (~np.isclose(raw, stored, rtol=1e-6, atol=1e-10)).any(axis=1).sum()
            )
            z = (stored - stored.mean(0)) / stored.std(0)
            check(
                f"S composite {radius:g} um",
                np.allclose(z.mean(1), sub.S_suppression, atol=1e-6),
                f"{len(sub)} anchors",
            )
        check(
            "Nine-gene pre-transform mask",
            errors == 0 and "s_set = set(informative)" not in source,
            f"{errors}/{len(d)} rows differ from independently excluding all nine S genes including CD274 and PDCD1",
        )


def geometry():
    x, c = breast_inputs()
    t = x[["CD3E", "CD8A"]].sum(axis=1).to_numpy() > 0
    tumour = (x[["EPCAM", "KRT8"]].sum(axis=1).to_numpy() > 0) & ~t
    crop = frame(
        ROOT / "results/pdac/phase4/benchmark_crop_cells.csv",
        "x_um y_um cell_type_marker",
    )
    for name, xy, tc, tu, file in [
        (
            "Breast",
            c[["x_centroid", "y_centroid"]].to_numpy(),
            t,
            tumour,
            "e1_breast_xenium_es_anchors.csv",
        ),
        (
            "PDAC",
            crop[["x_um", "y_um"]].to_numpy(),
            crop.cell_type_marker.eq("T_cell").to_numpy(),
            crop.cell_type_marker.eq("epithelial_ductal_tumor").to_numpy(),
            "e1_pdac_u5a_crop_geometric_e.csv",
        ),
    ]:
        d = frame(E1 / file)
        tree = cKDTree(xy)
        idx = tree.query(xy, k=7)[1]
        if not np.array_equal(idx[:, 0], np.arange(len(xy))):
            raise ValueError("Cannot guarantee self exclusion")
        inside = tu[idx[:, 1:]].sum(axis=1) >= 3
        interface = np.flatnonzero(tu & (cKDTree(xy[~tu]).query(xy)[0] <= 20))
        errors = 0
        for r, sub in d.groupby("radius_um"):
            ix = sub.anchor_cell_index.to_numpy()
            if not np.array_equal(np.sort(ix), interface):
                raise ValueError("Interface mismatch")
            for mask, col in [
                (tc & inside, "n_T_intratumoral"),
                (tc & ~inside, "n_T_peritumoral"),
            ]:
                expected = cKDTree(xy[mask]).query_ball_point(
                    xy[ix], r, return_length=True
                )
                errors += int((sub[col] != expected).sum())
        check(
            name + " independent 6-neighbour reconstruction",
            errors == 0,
            f"{len(interface)} interface anchors, {errors} count discrepancies",
        )
        empty = (d.area_tumour_um2 <= 0) | (d.area_stromal_um2 <= 0)
        risky = empty & d.testable_status.eq("TESTABLE") & ~d.edge_truncated
        check(
            name + " positive area for primary analysis",
            not risky.any(),
            f"{empty.sum()} rows lack one compartment, {risky.sum()} eligible non-edge rows affected. An absent compartment has undefined density.",
        )


def power():
    d = frame(E1 / "h1_power_mde_curves.csv", "source")
    pooled = d[d.source == "empirical_v3_pooled"]
    ref = frame(
        ROOT / "results/pdac/v3_phase2/calibration_deliverable.csv", "null score"
    ).set_index(["null", "score"])
    correct = True
    for row in pooled.itertuples():
        val = ref.loc[row.null, row.score]
        correct &= (
            abs(row.power - val[f"proximity_f{row.effect_f}"]) <= 0.000051
            and abs(row.zonation_fpr - val[f"zonation_f{row.effect_f}"]) <= 0.000051
        )
    joint = (
        (pooled.power >= 0.8) & (pooled.zonation_fpr <= 0.1) & (pooled.effect_f <= 1.5)
    )
    check(
        "Pooled power and zonation",
        correct
        and len(pooled) == 80
        and not pooled.duplicated(["null", "score", "effect_f"]).any()
        and pooled.meets_locked_criterion.eq(joint).all(),
        f"{joint.sum()} of 80 joint passes, {int((pooled.effect_f<=1.5).sum())} within effect ceiling",
    )
    extra = (
        d.loc[d.source != "empirical_v3_pooled", "meets_locked_criterion"]
        .eq(True)
        .sum()
    )
    check(
        "No unsupported joint flags",
        extra == 0,
        f"{extra} nonpooled positive adequacy flags",
    )
    required = {
        "analytical": "n_T detection_rate mde_fold_change expected_positive_cells n_eff",
        "empirical_v3_by_section": "section null score power effect_f",
        "empirical_v3_pooled": "null score effect_f power zonation_fpr meets_locked_criterion",
        "observed_breast_panel": "gene detection_rate mde_fold_change_at_65um",
    }
    for name, cols in required.items():
        sub = d[d.source == name]
        check(
            name + " fields",
            len(sub) > 0
            and set(cols.split()) <= set(sub)
            and not sub[cols.split()].isna().any().any(),
            f"{len(sub)} rows",
        )


def highlight_counts(node):
    """Accept both ROI schemas without treating missing data as an empty map."""
    counts = node.get("highlight_expr", node.get("highlight_expr_raw_counts"))
    if not isinstance(counts, dict) or node.get("highlight_expr_raw_counts", counts) != counts:
        raise ValueError("Missing, malformed or conflicting ROI expression maps")
    return counts


def e2():
    files = sorted(p for p in E2.glob("*") if p.is_file())
    if not files:
        checks.append(
            dict(name="E2", status="PENDING", detail="No output files at audit time.")
        )
        return
    from scipy.stats import false_discovery_control

    expected = [
        "e2_graph_topology_sensitivity.csv",
        "e2_breast_lr_scale_ladder_verdicts.csv",
        "e2_pdac_v3_consolidated_verdicts.csv",
        "e2_roi_biological_graphs.json",
    ]
    missing = [f for f in expected if not (E2 / f).is_file()]
    if missing:
        checks.append(dict(name="E2", status="PENDING", detail=f"Awaiting {missing}"))
        return
    track(ROOT / "src/phase1/e2_scale_ladder_lr_and_graphs.py")
    topology = frame(
        E2 / expected[0],
        "cohort graph n_cells n_directed_edges n_undirected_edges n_cross_fov_edges max_edge_distance_um cap_um",
    )
    check(
        "E2 topology",
        len(topology) == 16
        and topology.groupby("cohort").graph.nunique().eq(8).all()
        and topology.n_cross_fov_edges.eq(0).all()
        and (topology.max_edge_distance_um <= topology.cap_um + 1e-6).all()
        and topology.n_directed_edges.eq(2 * topology.n_undirected_edges).all(),
        f"{len(topology)} cohort-graph rows",
    )
    lr = frame(
        E2 / expected[1],
        "fov_name graph sender receiver ligand receptor null_mode verdict n_perms",
    )
    keys = "fov_name graph sender receiver ligand receptor".split()
    grouped = lr.groupby(keys)
    check(
        "E2 complete null families",
        lr.n_perms.ge(200).all()
        and lr.graph.nunique() == 8
        and lr[["ligand", "receptor"]].drop_duplicates().shape[0] == 4
        and grouped.null_mode.nunique().eq(3).all()
        and grouped.verdict.nunique().eq(1).all()
        and not lr.duplicated(keys + ["null_mode"]).any(),
        f"{len(lr)} null rows and {len(grouped)} distinct comparisons",
    )
    for mode, sub in lr.groupby("null_mode"):
        valid = True
        for metric in ["comp", "matched_exact", "edge", "ratio"]:
            p = sub[metric + "_p_plus1"]
            q = sub[metric + "_q_bh"]
            valid &= (
                p.isna().equals(q.isna())
                and p.notna().any()
                and p.dropna().between(0, 1).all()
                and np.allclose(false_discovery_control(p.dropna()), q.dropna())
            )
        check("E2 BH " + mode, valid, "Recalculated four families independently")
    pdac = frame(
        E2 / expected[2], "record_type source_file verdict", dtype={"tumour": str}
    )
    multi = pdac[pdac.record_type == "multi_tumour_v3"]
    ref = frame(
        ROOT / "results/pdac/v3_phase1/tumour_level_headline_by_null.csv",
        dtype={"tumour": str},
    )
    ref = ref.query(
        "annotation=='author_mapped' and null in ['global','block200'] and score in ['E','M','Q']"
    )
    joined = multi.merge(ref, on=["tumour", "null", "score"], validate="1:1")
    check(
        "E2 PDAC provenance",
        len(joined) == len(multi) == 78
        and multi.tumour.nunique() == 13
        and np.allclose(joined.tumour_q_bh_x, joined.tumour_q_bh_y)
        and np.allclose(joined.statistic_observed, joined.tumour_mean_obs),
        f"{len(joined)} matched tumour rows. Fisher aggregation inherits repeated-section dependence.",
    )
    rois = read_json(E2 / expected[3])["rois"]
    if len(rois) != 3 or len({roi["roi_name"] for roi in rois}) != 3:
        raise ValueError("Expected three distinct ROI exports")
    counts, cells = breast_inputs()
    counts = counts.set_axis(cells.cell_id)
    genes = sorted("CD274 CD86 CTLA4 CXCL12 CXCR4 PDCD1 PTN SDC4".split())
    for roi in rois:
        nodes = roi["nodes"]
        ids = [n["cell_id"] for n in nodes]
        valid = len(set(ids)) == len(ids) and bool(nodes)
        highlights = [highlight_counts(n) for n in nodes]
        if "pdac" in roi["cohort"]:
            valid &= not any(highlights)
        else:
            valid &= highlights == counts.loc[ids, genes].to_dict("records")
        for edge in roi["edges"]:
            i, j = edge["source_node_index"], edge["target_node_index"]
            dist = np.hypot(
                nodes[i]["x_um"] - nodes[j]["x_um"], nodes[i]["y_um"] - nodes[j]["y_um"]
            )
            valid &= (
                i != j
                and ids[i] == edge["source_cell_id"]
                and ids[j] == edge["target_cell_id"]
                and abs(dist - edge["distance_um"]) < 1e-5
                and dist <= 65.00001
            )
        check(
            roi["roi_name"],
            valid,
            f"{len(ids)} node expression maps, {len(roi['edges'])} distance and endpoint checks",
        )


def main():
    for test in [hygiene, g0, plan, anchors, geometry, power, sensitivity, e2]:
        try:
            test()
        except Exception as exc:
            check(test.__name__, False, f"{type(exc).__name__} {exc}")
    changed = [k for k, v in hashes.items() if digest(ROOT / k) != v]
    check("Stable input snapshot", not changed, f"Changed during QA {changed}")
    failed = sum(c["status"] == "FAIL" for c in checks)
    pending = sum(c["status"] == "PENDING" for c in checks)
    state = "HOLD" if failed else "PENDING" if pending else "PASS"
    summary = dict(
        status=state,
        failed=failed,
        pending=pending,
        passed=len(checks) - failed - pending,
        checks=checks,
        input_sha256=hashes,
    )
    OUT.mkdir(exist_ok=True)
    lines = [
        "# Phase 1 fallback QA",
        "",
        f"**{state}** · {summary['passed']} passed, {failed} failed, {pending} pending.",
        "",
        "Codex reviewed Claude’s E1 and reran its own G0 tests. This is a fallback review, not an independent second author for G0.",
        "",
        "Run `.venv/bin/python -B src/phase1/qa_verify_phase1.py` from the repository root. Exit 1 signals failed checks. Pending evidence does not constitute clearance.",
        "",
        "## Original E1 findings before amendment",
        "",
        "Exclusive labels forced zero intratumour T counts in 10,974 breast and 9,060 PDAC rows. Omitting CD274 and PDCD1 from the exclusion set changed the expected normalization in 4,235 breast rows. The plan confused five PDCD1-positive cells with six transcripts. Nine nonpooled flags lacked joint evidence. These findings were sent to Claude and Antigravity.",
        "",
        "## Current checks",
        "",
        "|Status|Check|Evidence|",
        "|---|---|---|",
    ]
    for c in checks:
        lines.append(
            "|"
            + "|".join(
                c[k].replace("|", "/").replace("\n", " ")
                for k in ("status", "name", "detail")
            )
            + "|"
        )
    lines += [
        "",
        "## Interpretation limits",
        "",
        "The initial corrected geometry still assigned a density of zero when a compartment had no area. This affected 20 eligible non-edge rows, one at 65 µm. Retain the rows in the ledger and exclude undefined contrasts from estimation.",
        "",
        "Desert status should be reported independently of the 25-cell floor. Audit density confounding before interpreting S. Overlap multiplicity is a sensitivity assumption, not a validated effective sample size. The locked formula describes anchor counts, while the analytical table scales T-cell counts. Separate those estimands before publication.",
        "",
        "The six-neighbour compartment is a spatial proxy. It remains sensitive to marker calls and tissue edges. Single-specimen anchor counts do not supply patient replication. Treat transferred T-cell floors as screening rules. Panel detectability, anchor eligibility and calibrated joint power answer different questions.",
        "",
        "Input hashes are in qa_summary.json.",
    ]
    (OUT / "PHASE1_QA_REPORT.md").write_text("\n".join(lines) + "\n")
    (OUT / "qa_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    print("\n".join(line for line in lines if not line.startswith("|PASS")))
    return int(bool(failed))


if __name__ == "__main__":
    sys.exit(main())
