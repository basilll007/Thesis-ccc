"""Breast GSE311609 only. Run with python -B -m src.phase1.e1_e2_gse311609_breast."""

import gc
import gzip
import json
import resource
import sys
import time
from pathlib import Path

import h5py
import numba as nb
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.spatial import cKDTree, Delaunay
from threadpoolctl import threadpool_limits

from src.phase1 import g0_gse311609_intake as intake
from src.phase1 import e1_continuous_es_and_power as locked

OUT = intake.ROOT / "results/phase1_gse311609"
CACHE = OUT / "checkpoints"
RADII = np.array([20.0, 30.0, 40.0, 65.0, 100.0, 150.0])
SCALES = [f"radius_{int(r)}um" for r in RADII] + [
    "delaunay_capped_20um",
    "knn6_capped_50um",
]
TYPES = ["other", "tumour", "tcell", "stromal", "myeloid"]
AXES = [
    "CXCL12-CXCR4",
    "PTN-SDC4",
    "CD86-CTLA4",
    "CD80-CTLA4",
    "CD274-PDCD1",
    "PDCD1LG2-PDCD1",
]
SEND = np.array([3, 3, 4, 4, 1, 4])
RECV = np.array([2, 1, 2, 2, 2, 2])
NULLS = ["label_perm", "block200"]
N = 200
SEED = 42
S = locked.S_GENES
require = intake.require
nb.set_num_threads(min(4, nb.config.NUMBA_NUM_THREADS))


def peak():
    return round(
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        / (1024**2 if sys.platform == "darwin" else 1024)
    )


def load(gsm):
    def path(k):
        return intake.RAW / intake.expected(gsm, intake.SUFFIXES[k])["path"]

    cells = intake.load_parquet(path(1)).set_index("cell_id", verify_integrity=True)
    with h5py.File(path(0)) as f:
        m = f["matrix"]
        ids = m["barcodes"].asstr()[:]
        require(len(cells) == len(ids) == len(set(ids)), "barcode coverage")
        cells = cells.loc[ids]
        names = m["features/name"].asstr()[:]
        gene = m["features/feature_type"].asstr()[:] == "Gene Expression"
        keep = gene & ~np.isin(names, S)
        require(
            len(set(names[gene]) & set(S)) == 9 and not set(names[keep]) & set(S),
            "target leak",
        )
        matrix = sparse.csc_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]
        )
        # Mask the full S set before any transformation. S_raw uses the locked disk ratio.
        sf = np.asarray(matrix[keep].sum(0)).ravel()
        selected = gene & np.isin(
            names,
            list(
                set(
                    sum(locked.TYPING.values(), [])
                    + S
                    + sum([a.split("-") for a in AXES], [])
                )
            ),
        )
        x = pd.DataFrame(
            matrix[selected].T.toarray(), columns=names[selected], index=cells.index
        )
        require(
            np.array_equal(
                sf + x[S].sum(axis=1).values, cells.transcript_counts.values
            ),
            "size factors",
        )
    labels = locked.label_cells(x)
    lab = pd.Categorical(labels, categories=TYPES).codes.copy()
    xy = np.ascontiguousarray(cells[["x_centroid", "y_centroid"]].values)
    return cells, xy, x, lab, sf


def shuffle_labels(lab, xy, seed, n=N):
    rng = np.random.default_rng(seed)
    out = np.empty((2 * n + 1, len(lab)), dtype=np.int8)
    out[0] = lab
    tile = np.floor((xy - xy.min(0)) / 200).astype(np.int64)
    code = tile[:, 0] * (tile[:, 1].max() + 1) + tile[:, 1]
    order = np.argsort(code, kind="stable")
    starts = np.r_[0, np.flatnonzero(np.diff(code[order])) + 1, len(order)]
    for j in range(n):
        out[j + 1] = rng.permutation(lab)
    # Fisher-Yates shuffles independently inside each tile.
    within(out[n + 1 :], lab, order, starts, int(rng.integers(2**31)))
    return out


@nb.njit
def within(out, lab, order, starts, seed):
    np.random.seed(seed)
    for row in out:
        row[:] = lab
        for k in range(len(starts) - 1):
            lo = starts[k]
            for j in range(starts[k + 1] - 1, lo, -1):
                a = order[j]
                b = order[np.random.randint(lo, j + 1)]
                row[a], row[b] = row[b], row[a]


def small_graphs(xy, tree):
    tri = Delaunay(xy)
    p, i = tri.vertex_neighbor_vertices
    a = np.repeat(np.arange(len(xy)), np.diff(p))
    keep = np.sum((xy[a] - xy[i]) ** 2, axis=1) <= 400
    d = sparse.csr_matrix(
        (np.ones(keep.sum(), np.uint8), (a[keep], i[keep])), shape=(len(xy),) * 2
    )
    dist, idx = tree.query(xy, k=7)
    require(np.array_equal(idx[:, 0], np.arange(len(xy))), "self index")
    a, b = np.nonzero(dist[:, 1:] <= 50)
    k = sparse.csr_matrix(
        (np.ones(len(a), np.uint8), (a, idx[a, b + 1])), shape=d.shape
    )
    return d, k.maximum(k.T).tocsr(), idx[:, 1:]


@nb.njit
def pack(xy, start, ptr, cols, offsets, neighbors):
    for j in range(len(ptr) - 1):
        i = j + start
        cnt = np.zeros(6, np.int64)
        for h in range(ptr[j], ptr[j + 1]):
            v = cols[h]
            if v == i:
                continue
            d = (xy[i, 0] - xy[v, 0]) ** 2 + (xy[i, 1] - xy[v, 1]) ** 2
            r = 0
            while r < 5 and d > RADII[r] ** 2:
                r += 1
            cnt[r] += 1
        offsets[i, 1:7] = offsets[i, 0] + np.cumsum(cnt)
        cur = offsets[i, :6].copy()
        for h in range(ptr[j], ptr[j + 1]):
            v = cols[h]
            if v == i:
                continue
            d = (xy[i, 0] - xy[v, 0]) ** 2 + (xy[i, 1] - xy[v, 1]) ** 2
            r = 0
            while r < 5 and d > RADII[r] ** 2:
                r += 1
            neighbors[cur[r]] = v
            cur[r] += 1


def graph(xy):
    tree = cKDTree(xy)
    delaunay, knn, idx = small_graphs(xy, tree)
    lengths = tree.query_ball_point(xy, 150, return_length=True) - 1
    sizes = np.stack((lengths, np.diff(delaunay.indptr), np.diff(knn.indptr)), axis=1)
    offsets = np.zeros((len(xy), 9), np.int64)
    offsets[:, 8] = sizes.sum(1).cumsum()
    offsets[:, 7] = offsets[:, 8] - sizes[:, 2]
    offsets[1:, 0] = offsets[:-1, 8]
    require(offsets[-1, 8] * 4 < 1_500_000_000, "graph exceeds streaming budget")
    neighbors = np.empty(offsets[-1, 8], np.int32)
    for start in range(0, len(xy), 1024):
        rows = tree.query_ball_point(xy[start : start + 1024], 150, return_sorted=False)
        ptr = np.r_[0, np.cumsum([len(x) for x in rows])]
        cols = np.concatenate(rows).astype(np.int32)
        pack(xy, start, ptr, cols, offsets, neighbors)
    require(np.array_equal(offsets[:, 6] - offsets[:, 0], lengths), "radius graph")
    for k, mat in [(6, delaunay), (7, knn)]:
        for j in range(len(xy)):
            neighbors[offsets[j, k] : offsets[j, k + 1]] = mat.indices[
                mat.indptr[j] : mat.indptr[j + 1]
            ]
    return offsets, neighbors, idx


@nb.njit(parallel=True)
def perm_stats(labels, off, nbors, expr):
    """Traverse T receivers and stromal PTN senders. All six radii share one pass."""
    results = np.zeros((len(labels), 8, 6, 3), np.float64)
    for draw in nb.prange(len(labels)):
        lab = labels[draw]
        count = np.zeros(5, np.int64)
        ls = np.zeros(6)
        rs = np.zeros(6)
        for i in range(len(lab)):
            typ = lab[i]
            count[typ] += 1
            for a in range(6):
                if typ == SEND[a]:
                    ls[a] += expr[i, 2 * a]
                if typ == RECV[a]:
                    rs[a] += expr[i, 2 * a + 1]
            if typ == 2:
                for r in range(8):
                    st = 0
                    my = 0
                    tu = 0
                    for h in range(off[i, r], off[i, r + 1]):
                        j = nbors[h]
                        t = lab[j]
                        st += t == 3
                        my += t == 4
                        tu += t == 1
                    results[draw, r, 0, 0] += st
                    results[draw, r, 2, 0] += my
                    results[draw, r, 4, 0] += tu
                for a in range(6):
                    rec = expr[i, 2 * a + 1]
                    if a == 1 or rec == 0:
                        continue
                    for r in range(8):
                        total = 0
                        for h in range(off[i, r], off[i, r + 1]):
                            j = nbors[h]
                            total += expr[j, 2 * a] * (lab[j] == SEND[a])
                        results[draw, r, a, 1] += total * rec
            elif typ == 3:
                for r in range(8):
                    total = 0
                    edges = 0
                    for h in range(off[i, r], off[i, r + 1]):
                        j = nbors[h]
                        edges += lab[j] == 1
                        total += expr[j, 3] * (lab[j] == 1)
                    results[draw, r, 1, 0] += edges
                    results[draw, r, 1, 1] += total * expr[i, 2]
        for r in range(8):
            results[draw, r, 3, 0] = results[draw, r, 2, 0]
            results[draw, r, 5, 0] = results[draw, r, 2, 0]
            for a in range(6):
                results[draw, r, a, 2] = (
                    ls[a] * rs[a] / max(1, count[SEND[a]] * count[RECV[a]])
                )
    return results


def statistics(labels, off, nbors, x):
    expr = np.ascontiguousarray(
        x[sum([a.split("-") for a in AXES], [])].values, dtype=np.int32
    )
    result = perm_stats(labels, off, nbors, expr)
    result[:, :6, :, :2] = np.cumsum(result[:, :6, :, :2], axis=1)
    return result


@nb.njit
def aggregate(anchors, off, neighbors, values):
    out = np.empty((6, len(anchors), values.shape[1]))
    for j, i in enumerate(anchors):
        sums = values[i].copy()
        for k in range(6):
            for h in range(off[i, k], off[i, k + 1]):
                v = neighbors[h]
                for l in range(len(sums)):
                    sums[l] += values[v, l]
            out[k, j] = sums
    return out


def residual(s, n):
    z = np.log1p(n)
    z = z - z.mean()
    y = s - s.mean()
    return y - z * (z @ y / (z @ z)) if z @ z > 0 else y


def anchors_for(gsm, cells, xy, x, lab, sf, off, neighbors, idx, active):
    patient, section = intake.MAP[gsm]
    tumor = lab == 1
    t = lab == 2
    inside = tumor[idx].sum(1) >= 3
    anchors = np.flatnonzero(tumor & (cKDTree(xy[~tumor]).query(xy)[0] <= 20))
    area = cells.cell_area.to_numpy()
    values = np.column_stack(
        [
            np.ones(len(t)),
            t & inside,
            t & ~inside,
            area * inside,
            area * ~inside,
            sf,
            x[active].values,
        ]
    )
    acc = aggregate(anchors, off, neighbors, np.ascontiguousarray(values))
    nearest = cKDTree(xy[t]).query(xy[anchors])[0]
    for r, v in zip(RADII, acc):
        n, ti, to, ai, ao, den = v[:, :6].T
        require((den > 0).all(), "empty denominator")
        lack = (ai <= 0) | (ao <= 0)
        with np.errstate(invalid="ignore", divide="ignore"):
            E = np.log2((to / ao + locked.EPS) / (ti / ai + locked.EPS))
        E[lack] = np.nan
        raw = v[:, 6:] / den[:, None]
        sd = raw.std(0)
        s = ((raw - raw.mean(0)) / np.where(sd == 0, 1, sd)).mean(1)
        cov = (ai + ao) / (np.pi * r * r)
        status = (ti + to >= 25) & ~lack
        yield pd.DataFrame(
            dict(
                patient_id=patient,
                section_id=section,
                gsm=gsm,
                anchor_cell_id=cells.index[anchors],
                anchor_cell_index=anchors,
                radius_um=int(r),
                n_cells=n.astype(int),
                n_T=(ti + to).astype(int),
                n_T_intratumoral=ti.astype(int),
                n_T_peritumoral=to.astype(int),
                area_tumour_um2=ai,
                area_stromal_um2=ao,
                tissue_coverage=cov,
                edge_truncated=cov < np.quantile(cov, 0.05),
                d_nearest_T_um=np.minimum(nearest, r),
                d_nearest_T_censored=nearest > r,
                is_immune_desert=ti + to < 5,
                no_compartment_support=lack,
                E_exclusion=E,
                S_suppression=s,
                S_resid=residual(s, n),
                n_informative_S_genes=len(active),
                testable_status=np.where(status, "TESTABLE", "NOT_TESTABLE"),
                not_testable_reason=np.select(
                    [lack & (ti + to < 25), lack, ti + to < 25],
                    [
                        "no_compartment_support & n_T<25",
                        "no_compartment_support",
                        "n_T<25",
                    ],
                    default="",
                ),
            )
        )


def gates():
    a = pd.read_csv(intake.OUT / intake.NAMES[2])
    require(set(a.cohort) == {intake.COHORT}, "cohort")
    good = a[a.status.eq("TESTABLE")]
    overall = set(good[good.patient_id == "ALL"].axis_name)
    return {
        p: [
            g
            for g in S
            if g in overall and g in set(good[good.patient_id == p].axis_name)
        ]
        for p, _ in intake.MAP.values()
    }


def compute(gsm, active):
    patient, section = intake.MAP[gsm]
    base = CACHE / gsm
    if base.with_suffix(".npz").exists() and base.with_suffix(".csv.gz").exists():
        return
    start = time.time()
    cells, xy, x, lab, sf = load(gsm)
    require(len(active) > 0, "no informative S")
    off, neighbors, idx = graph(xy)
    print(section, "graph", len(neighbors), peak(), flush=True)
    with gzip.GzipFile(
        filename=str(base) + ".partial", mode="wb", compresslevel=1, mtime=0
    ) as f:
        for k, df in enumerate(
            anchors_for(gsm, cells, xy, x, lab, sf, off, neighbors, idx, active)
        ):
            df.to_csv(
                f, index=False, header=k == 0, float_format="%.12g", chunksize=5000
            )
    del df
    labels = shuffle_labels(lab, xy, np.random.SeedSequence([SEED, int(gsm[3:])]))
    scores = statistics(labels, off, neighbors, x)
    det = np.array(
        [
            [
                np.sum((lab == SEND[a]) & (x[l].values > 0)),
                np.sum((lab == RECV[a]) & (x[r].values > 0)),
            ]
            for a, (l, r) in enumerate(i.split("-") for i in AXES)
        ]
    )
    with open(str(base) + ".temp", "wb") as f:
        np.savez(
            f,
            scores=scores,
            det=det,
            active=active,
            n_cells=len(cells),
            types=np.bincount(lab, minlength=5),
        )
    base.with_suffix(".partial").replace(base.with_suffix(".csv.gz"))
    base.with_suffix(".temp").replace(base.with_suffix(".npz"))
    print(
        section,
        "complete seconds",
        round(time.time() - start, 1),
        "peak MiB",
        peak(),
        flush=True,
    )


def run_sections():
    CACHE.mkdir(exist_ok=True, parents=True)
    intake.verify(
        json.loads((intake.RAW / "MANIFEST_SHA256.json").read_text()), intake.RAW
    )
    active = gates()
    with threadpool_limits(limits=1, user_api="blas"):
        for gsm, (patient, _) in intake.MAP.items():
            compute(gsm, active[patient])
            gc.collect()


def rank_basis(v, g, k):
    """Per-anchor centered midrank contributions of each patient, including ties.

    Multiplying this matrix by patient multiplicities gives exact centered
    ranks after literal cluster resampling, without expanding duplicate rows.
    """
    _, codes = np.unique(v, return_inverse=True)
    count = np.zeros((codes.max() + 1, k))
    np.add.at(count, (codes, g), 1)
    mid = np.cumsum(count, axis=0) - 0.5 * count - 0.5 * count.sum(0)
    return mid[codes]


def pooled_bootstrap(x, y, g, mult):
    k = mult.shape[1]
    a = rank_basis(x, g, k)
    b = rank_basis(y, g, k)
    sums = np.zeros((3, len(mult)))
    for i in np.unique(g):
        u = a[g == i]
        v = b[g == i]
        for j, m in enumerate([u.T @ v, u.T @ u, v.T @ v]):
            sums[j] += mult[:, i] * np.sum((mult @ m) * mult, axis=1)
    den = np.sqrt(np.maximum(0, sums[1] * sums[2]))
    return np.divide(sums[0], den, out=np.full(len(mult), np.nan), where=den > 0)


def ci(v):
    valid = v[1:][np.isfinite(v[1:])]
    lo, hi = np.percentile(valid, [2.5, 97.5]) if len(valid) else (None, None)
    return dict(
        rho=float(v[0]) if np.isfinite(v[0]) else None,
        ci95_low=lo,
        ci95_high=hi,
        valid_draws=len(valid),
        excludes_zero=bool(len(valid) and (lo > 0 or hi < 0)),
    )


def association(data, mult):
    # data has one tuple per patient, concatenating every eligible B1 anchor.
    counts = [len(d) for d in data]
    if sum(counts) < 2:
        return dict(
            status="NOT_TESTABLE", n_contributing_patients=sum(n > 0 for n in counts)
        )
    g = np.repeat(np.arange(len(data)), counts)
    x, y = np.concatenate(data).T
    effects = []
    for d in data:
        effects.append(
            float(stats.spearmanr(d[:, 0], d[:, 1]).statistic)
            if len(d) > 1 and (np.ptp(d, axis=0) > 0).all()
            else np.nan
        )
    good = np.isfinite(effects)
    weight = mult[:, good].sum(1)
    macro = np.divide(
        mult[:, good] @ np.array(effects)[good],
        weight,
        out=np.full(len(mult), np.nan),
        where=weight > 0,
    )
    pooled = pooled_bootstrap(x, y, g, mult)
    return dict(
        n_anchors=len(x),
        n_contributing_patients=sum(n > 0 for n in counts),
        n_patients_with_defined_rho=int(good.sum()),
        equal_patient=ci(macro),
        pooled=ci(pooled),
        by_patient={
            f"B{i+1}": v if np.isfinite(v) else None for i, v in enumerate(effects)
        },
    )


def summarize_anchors():
    cols = [
        "gsm",
        "patient_id",
        "section_id",
        "anchor_cell_index",
        "n_informative_S_genes",
        "radius_um",
        "E_exclusion",
        "S_suppression",
        "S_resid",
        "testable_status",
        "edge_truncated",
        "no_compartment_support",
        "is_immune_desert",
        "n_T",
        "n_cells",
    ]
    patients = [f"B{i}" for i in range(1, 18)]
    table = {p: {"sections": [], "radii": {}, "n_cells": 0} for p in patients}
    samples = {int(r): {p: [] for p in patients} for r in RADII}
    counts = []
    approved = gates()
    for gsm, (p, sid) in intake.MAP.items():
        row = table[p]
        row["sections"].append(sid)
        with np.load(CACHE / (gsm + ".npz")) as z:
            row["n_cells"] += int(z["n_cells"])
            row["S_included"] = z["active"].tolist()
            require(row["S_included"] == approved[p], "checkpoint gene mismatch")
            row["S_dropped"] = sorted(set(S) - set(row["S_included"]))
        d = pd.read_csv(
            CACHE / (gsm + ".csv.gz"), usecols=cols, float_precision="round_trip"
        )
        require(
            d.gsm.eq(gsm).all() and d.patient_id.eq(p).all() and d.section_id.eq(sid).all()
            and d.n_informative_S_genes.eq(len(approved[p])).all()
            and set(d.radius_um) == set(RADII)
            and not d.duplicated(["radius_um", "anchor_cell_index"]).any()
            and d.groupby("anchor_cell_index").size().eq(6).all()
            and d.is_immune_desert.eq(d.n_T < 5).all(),
            "invalid section checkpoint",
        )
        for r, sub in d.groupby("radius_um"):
            eligible = sub.testable_status.eq("TESTABLE")
            keep = eligible & ~sub.edge_truncated
            require(
                sub.E_exclusion.isna().equals(sub.no_compartment_support)
                and eligible.equals((sub.n_T >= 25) & ~sub.no_compartment_support),
                "eligibility mismatch",
            )
            require(
                np.isfinite(sub[["S_suppression", "S_resid"]]).all().all(), "invalid S"
            )
            require(abs(np.log1p(sub.n_cells) @ sub.S_resid) < 1e-4, "residual OLS")
            samples[r][p].append(
                sub.loc[keep, ["E_exclusion", "S_suppression", "S_resid"]].values
            )
            counts.append(
                dict(
                    patient_id=p,
                    radius=int(r),
                    anchors=len(sub),
                    testable=int(eligible.sum()),
                    primary=int(keep.sum()),
                    desert=int(sub.is_immune_desert.sum()),
                    no_support=int(sub.no_compartment_support.sum()),
                    edge=int(sub.edge_truncated.sum()),
                )
            )
    df = pd.DataFrame(counts).groupby(["radius", "patient_id"]).sum()
    mult = np.vstack(
        [
            np.ones((1, 17), int),
            np.random.default_rng(SEED).multinomial(17, np.ones(17) / 17, size=2000),
        ]
    )
    radii = {}
    for r, by in samples.items():
        f = df.loc[r]
        totals = {k: int(v) for k, v in f.sum().items()}
        report = dict(
            **totals,
            testable_fraction=totals["testable"] / totals["anchors"],
            mean_patient_testable_fraction=float((f.testable / f.anchors).mean()),
        )
        for p in patients:
            table[p]["radii"][str(r)] = {k: int(v) for k, v in f.loc[p].items()}
            table[p]["radii"][str(r)]["testable_fraction"] = float(
                f.loc[p, "testable"] / f.loc[p, "anchors"]
            )
        for j, key in [(1, "E_vs_S"), (2, "E_vs_S_resid")]:
            rho = association(
                [np.concatenate(by[p])[:, [0, j]] for p in patients], mult
            )
            for p, v in rho.pop("by_patient", {}).items():
                table[p]["radii"][str(r)][key] = v
            report[key] = rho
        radii[str(r)] = report
    return table, radii


def distributions(scores):
    # shape draws x graph x axis x metric. Different types, so M_exact has no self pairs.
    counts, total, m = scores.transpose(3, 0, 1, 2)
    e = np.divide(total, counts, out=np.zeros_like(total), where=counts > 0)
    e[0][counts[0] == 0] = np.nan
    q = np.divide(e, m, out=np.full_like(e, np.nan), where=m > 0)
    return np.stack([m, e, q], axis=-1)


def null_summary(a):
    obs = a[0]
    vals = a[1:][np.isfinite(a[1:])]
    mean = np.mean(vals) if len(vals) else np.nan
    sd = np.std(vals, ddof=1) if len(vals) > 1 else np.nan
    z = (obs - mean) / sd if sd > 1e-12 else np.nan
    p = (
        (1 + int((vals >= obs).sum())) / (1 + len(vals))
        if np.isfinite(obs) and len(vals)
        else np.nan
    )
    return obs, mean, sd, z, p, len(vals)


def classify(row):
    if row["reason"]:
        return "NOT_TESTABLE"
    if row["Q_obs"] > 1 and row["Q_block200_q"] < 0.05 and row["Q_label_perm_q"] < 0.05:
        return "SUPPORTED"
    if row["Q_label_perm_q"] < 0.05 and row["Q_block200_q"] >= 0.05:
        return "EXPLAINED_BY_ZONATION"
    if (
        min(row["M_label_perm_q"], row["edge_label_perm_q"]) < 0.05
        and min(row["Q_label_perm_q"], row["Q_block200_q"]) >= 0.05
    ):
        return "EXPLAINED_BY_ABUNDANCE"
    return "NO_SIGNAL"


def lr_family(patient, sections, states, passes):
    # One equal-section mean per draw. B1 never contributes three independent tests.
    dist = np.mean([s["dist"] for s in states], axis=0)
    count = np.sum([s["counts"] for s in states], axis=0)
    det = np.sum([s["det"] for s in states], axis=0)
    out = []
    for r, scale in enumerate(SCALES):
        for a, axis in enumerate(AXES):
            row = dict(
                patient_id=patient,
                section_id="|".join(sections),
                n_sections=len(sections),
                axis=axis,
                sender=TYPES[SEND[a]],
                receiver=TYPES[RECV[a]],
                graph=scale,
                n_edges=int(count[r, a]),
                sender_positive=int(det[a, 0]),
                receiver_positive=int(det[a, 1]),
                n_perm=N,
                seed=SEED,
            )
            reason = []
            if axis not in passes:
                reason.append("below_1pct")
            if min(s["counts"][r, a] for s in states) < 10:
                reason.append("few_edges")
            if any(s["det"][a].min() == 0 for s in states):
                reason.append("no_type_specific_detection")
            for j, metric in enumerate(["M", "edge", "Q"]):
                data = dist[:, r, a, j]
                row[metric + "_obs"] = data[0]
                for k, mode in enumerate(NULLS):
                    values = np.r_[data[0], data[1 + k * N : 1 + (k + 1) * N]]
                    obs, mean, sd, z, p, n = null_summary(values)
                    prefix = metric + "_" + mode + "_"
                    for key, v in zip(
                        ["mean", "sd", "z", "p", "valid"], [mean, sd, z, p, n]
                    ):
                        row[prefix + key] = v
                    if metric == "Q" and (n < N or not np.isfinite(z)):
                        reason.append("undefined_or_degenerate_null")
            row["reason"] = "|".join(sorted(set(reason)))
            out.append(row)
    for metric in ["M", "edge", "Q"]:
        keys = [metric + "_" + n for n in NULLS]
        p = [
            row[key + "_p"] if np.isfinite(row[key + "_p"]) else 1.0
            for row in out
            for key in keys
        ]
        q = stats.false_discovery_control(p).reshape(len(out), 2)
        for i, row in enumerate(out):
            for j, key in enumerate(keys):
                row[key + "_q"] = q[i, j]
    for row in out:
        row["verdict"] = classify(row)
        row["consistent_30_65_100"] = all(
            next(
                z["Q_obs"]
                for z in out
                if z["axis"] == row["axis"] and z["graph"] == f"radius_{r}um"
            )
            > 1
            for r in [30, 65, 100]
        )
        if row["verdict"] == "SUPPORTED" and not row["consistent_30_65_100"]:
            row.update(verdict="NOT_TESTABLE", reason="scale_inconsistent")
    return out


def lr_tables():
    section_rows = []
    patient_rows = []
    group = {}
    detection = pd.read_csv(intake.OUT / intake.NAMES[1])
    gates = pd.read_csv(intake.OUT / intake.NAMES[2])
    for gsm, (patient, section) in intake.MAP.items():
        with np.load(CACHE / (gsm + ".npz")) as z:
            scores = z["scores"]
            require(
                scores.shape == (401, 8, 6, 3) and np.isfinite(scores).all(),
                "null tensor",
            )
            state = dict(
                dist=distributions(scores), counts=scores[0, :, :, 0], det=z["det"]
            )
        group.setdefault(patient, []).append((section, state))
        measured = set(
            detection.loc[
                (detection.gsm == gsm) & (detection.detection_rate >= 0.01), "gene"
            ]
        )
        allowed = {a for a in AXES if set(a.split("-")) <= measured}
        section_rows.extend(lr_family(patient, [section], [state], allowed))
    for patient, parts in group.items():
        allowed = set(
            gates.loc[
                (gates.patient_id == patient) & (gates.status == "TESTABLE"),
                "axis_name",
            ]
        )
        sections, states = zip(*parts)
        patient_rows.extend(lr_family(patient, sections, states, allowed))
    for rows, n, key in [
        (section_rows, 19, "section_id"),
        (patient_rows, 17, "patient_id"),
    ]:
        frame = pd.DataFrame(rows)
        require(
            len(frame) == 48 * n
            and frame[key].nunique() == n
            and not frame.duplicated([key, "graph", "axis"]).any(),
            "LR grid",
        )
        require(
            not np.isinf(frame.select_dtypes("number")).any().any(),
            "infinite LR output",
        )
        require(
            frame.loc[
                frame.verdict != "NOT_TESTABLE",
                ["Q_obs", "Q_block200_q", "Q_label_perm_q"],
            ]
            .notna()
            .all()
            .all(),
            "invalid verdict",
        )
    return pd.DataFrame(section_rows), pd.DataFrame(patient_rows)


def roi():
    """Use largest section, closest to median E among non-edge infiltrated candidates."""
    cohort = pd.read_csv(intake.OUT / intake.NAMES[0])
    gsm = cohort.loc[cohort.n_cells.idxmax(), "gsm"]
    patient, section = intake.MAP[gsm]
    cells, xy, x, lab, _ = load(gsm)
    d = pd.read_csv(CACHE / (gsm + ".csv.gz"))
    ok = d[(d.radius_um == 65) & (d.testable_status == "TESTABLE") & ~d.edge_truncated]
    pool = ok[ok.E_exclusion <= 0]
    if pool.empty:
        pool = ok
    require(len(pool) > 0, "no eligible ROI")
    selected = pool.loc[(pool.E_exclusion - pool.E_exclusion.median()).abs().idxmin()]
    center = xy[int(selected.anchor_cell_index)]
    inds = np.flatnonzero((np.abs(xy - center) <= 130).all(1))
    keys = cells.index[inds]
    polygons = []
    for kind in intake.SUFFIXES[2:]:
        vertices = intake.load_parquet(intake.RAW / intake.expected(gsm, kind)["path"])
        v = vertices[vertices.cell_id.isin(keys)]
        polygons.append(
            {
                cid: p[["vertex_x", "vertex_y"]].values.tolist()
                for cid, p in v.groupby("cell_id", sort=False)
            }
        )
        del vertices
    nodes = []
    for i in inds:
        cid = cells.index[i]
        require(cid in polygons[0], "no polygon")
        nodes.append(
            dict(
                cell_id=cid,
                x_um=xy[i, 0],
                y_um=xy[i, 1],
                cell_area_um2=float(cells.cell_area.iloc[i]),
                cell_type=TYPES[lab[i]],
                highlight_expr={g: int(x[g].iloc[i]) for g in ["CXCL12", "CXCR4"]},
                cell_boundary=polygons[0][cid],
                nucleus_boundary=polygons[1].get(cid, []),
            )
        )
    edges = []
    for i, j in sorted(cKDTree(xy[inds]).query_pairs(65)):
        distance = float(np.linalg.norm(xy[inds[i]] - xy[inds[j]]))
        edges.append(
            dict(
                source_node_index=i,
                target_node_index=j,
                distance_um=distance,
                edge_class="proximity_le20" if distance <= 20 else "context_20_65",
            )
        )
    return dict(
        cohort=intake.COHORT,
        gsm=gsm,
        patient_id=patient,
        section_id=section,
        coordinate_units="um",
        center_um=center.tolist(),
        width_um=260,
        anchor_cell_id=selected.anchor_cell_id,
        anchor_E=float(selected.E_exclusion),
        anchor_n_T=int(selected.n_T),
        nodes=nodes,
        edges=edges,
        selection="Largest section. Central E among testable non-edge 65 um interface anchors with E<=0 if available. No LR selection.",
        caveat="Observed raw counts, expression-derived labels, supplied visualization polygons. Edges denote centroid proximity only. Single illustrative ROI.",
    )


def output_file(name, write):
    dest = OUT / name
    tmp = CACHE / (name + ".tmp")
    write(tmp)
    if dest.exists():
        require(intake.sha(tmp) == intake.sha(dest), "refuse overwrite " + name)
        tmp.unlink()
    else:
        tmp.rename(dest)
    return intake.sha(dest)


def combine(path):
    import shutil

    with path.open("wb") as stream, gzip.GzipFile(
        filename="", fileobj=stream, mode="wb", mtime=0, compresslevel=1
    ) as out:
        for j, gsm in enumerate(intake.MAP):
            with gzip.open(CACHE / (gsm + ".csv.gz"), "rb") as f:
                if j:
                    f.readline()
                shutil.copyfileobj(f, out, length=1048576)


def finish():
    with threadpool_limits(limits=1, user_api="blas"):
        patients, summary = summarize_anchors()
        require(
            len(patients) == 17
            and sum(p["n_cells"] for p in patients.values()) == 1749131,
            "cohort size",
        )
        sec, pat = lr_tables()
        graph_data = roi()
    artifacts = {}
    for name, writer in [
        ("e1_gse311609_19sec_es_anchors.csv.gz", combine),
        (
            "e2_gse311609_lr_scale_ladder_by_section.csv",
            lambda p: sec.to_csv(p, index=False),
        ),
        ("e2_gse311609_lr_patient_verdicts.csv", lambda p: pat.to_csv(p, index=False)),
        (
            "gse311609_roi_biological_graph.json",
            lambda p: p.write_text(json.dumps(graph_data, allow_nan=False)),
        ),
    ]:
        artifacts[name] = output_file(name, writer)
    detection = json.loads((intake.OUT / intake.NAMES[3]).read_text())
    require(
        detection["manifest_sha256"] == intake.sha(intake.RAW / "MANIFEST_SHA256.json"),
        "changed G0b manifest",
    )
    metadata = dict(
        H1_patient_detection=detection["patient_detection"],
        cohort=intake.COHORT,
        n_cells=1749131,
        n_patients=17,
        n_sections=19,
        seed=SEED,
        bootstrap_draws=2000,
        permutations_per_null=N,
        primary_radius_um=65,
        by_patient=patients,
        by_radius=summary,
        patient_axis_graph_verdict_counts=pat.verdict.value_counts().to_dict(),
        by_axis=pd.crosstab(pat.axis, pat.verdict).to_dict(orient="index"),
        roi=dict(
            patient=graph_data["patient_id"],
            nodes=len(graph_data["nodes"]),
            edges=len(graph_data["edges"]),
        ),
        input_manifest_sha256=intake.sha(intake.RAW / "MANIFEST_SHA256.json"),
        output_sha256=artifacts,
        implementation_sha256=intake.sha(Path(__file__)),
        versions=dict(
            numpy=np.__version__, pandas=pd.__version__, numba=nb.__version__
        ),
        methods=dict(
            E="Locked typing and six-neighbour proxy. Tumour anchors within 20 um of another type. True cell areas. Nonpositive compartment area makes E undefined. Desert n_T<5 independent of testability.",
            S="Exclude all nine genes before size factor. Use genes meeting 1% patient and cohort floors. Sum raw gene counts divided by summed non-S counts per disk. Z-score within section and radius, then mean. OLS on log1p(n_cells) across all anchors for S_resid.",
            H2="Eligible anchors have n_T>=25 and both compartments. Exclude bottom 5% coverage per section/radius from correlation only. 2000 percentile draws of 17 patients, retaining all sections and anchors. Equal mean over defined within-patient Spearman correlations and pooled Spearman with midranks recomputed per draw. No contribution from patients without eligible anchors.",
            LR="Raw directed product mean over qualifying edges. Matched M is product of sender and receiver means, types disjoint. Q=edge/M. Undirected graphs expanded both ways, capped symmetric union kNN. Exchange labels globally and within 200 um tiles anchored at section minima. Section-specific seed sequence (42, numeric GSM). B1 section statistics averaged equally per draw. Add-one upper tails, BH per score over 6 axes x 8 graphs x 2 nulls within each patient or section. Undefined p enters BH as 1.",
            verdict="Require >=1% component detection at the tested scope (patient or section), >=10 edges and positive type-specific expression in every contributing section, all 200 Q draws defined and nondegenerate. Supported requires both Q q<.05, Q>1 and consistent Q>1 at 30,65,100. Zonation if only global Q survives. Abundance if global M or edge survives and neither Q does. Otherwise no signal.",
            genes="Patient-specific composites include cohort-pass genes meeting the within-patient floor. S_dropped is reported per patient. No log1p of S gene counts in the locked ratio. Log1p applies to the density covariate.",
            limitations="Exploratory RNA associations only. Incomplete detection, overlapping disks, expression-derived typing, segmentation spillover, and 200-draw resolution limit interpretation. A CI spanning zero cannot prove independence. Patient-specific S gene sets differ. No functional or causal inference. No assay-specific power calibration.",
        ),
    )
    output_file(
        "e1_gse311609_17patient_summary.json",
        lambda p: p.write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n"),
    )
    print(
        summary["65"],
        metadata["patient_axis_graph_verdict_counts"],
        metadata["roi"],
        peak(),
    )


if __name__ == "__main__":
    run_sections()
    finish()
