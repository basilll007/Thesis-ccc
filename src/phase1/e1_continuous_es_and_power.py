"""E1: continuous geometric Exclusion (E), disjoint molecular Suppression (S), and H1 power/MDE curves.

Implements docs/phase1_design/PRE_REGISTERED_ANALYSIS_PLAN.md exactly. Deterministic, seed 42, CPU only.

Never filters out low-T anchors: they are routed to NOT_TESTABLE and reported.
Never fabricates PDAC molecular S: it is marked NOT_AVAILABLE_PENDING_H5AD until the h5ad exists.

Run:  .venv/bin/python -I src/phase1/e1_continuous_es_and_power.py
"""

from __future__ import annotations

import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "phase1_e1"
BREAST = ROOT / "data/raw/10x_xenium_breast"
PDAC_CROP = ROOT / "results/pdac/phase4/benchmark_crop_cells.csv"
PDAC_H5AD = ROOT / "data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad"
CALIB_TABLE = ROOT / "results/pdac/v3_phase2/calibration_table.csv"
CALIB_DELIV = ROOT / "results/pdac/v3_phase2/calibration_deliverable.csv"
HEADLINE = ROOT / "results/pdac/v3_phase1/headline_by_null.csv"

SEED = 42
RADII = (30.0, 65.0, 100.0)
PRIMARY_R = 65.0
CONTACT_UM = 20.0           # one cell diameter (measured median 10.3 um)
T_FLOOR = 25                # v3 empirical detection floor (transfer assumption, declared)
DESERT_T = 5
MIN_DETECTION = 0.01        # gene informative threshold for the S composite
EPS = 1e-6
BLOCK_UM = 200.0            # spatial block bootstrap block size
N_BOOT = 2000

# Locked disjoint gene sets (plan 1.2). No gene appears in both.
TYPING = {
    "tumour": ["EPCAM", "KRT8"],
    "tcell": ["CD3E", "CD8A"],
    "stromal": ["ACTA2", "PDGFRB"],
    "myeloid": ["ITGAX", "C1QA", "CD163"],
}
S_GENES = ["CD274", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "FOXP3", "CD86", "MRC1", "PDCD1"]
PATHWAYS = {
    "CXCL12-CXCR4": ["CXCL12", "CXCR4"],
    "PTN-SDC4": ["PTN", "SDC4"],
    "CD86-CTLA4": ["CD86", "CTLA4"],
    "CD274-PDCD1": ["CD274", "PDCD1"],
    "TGFB-axis": ["TGFB1", "TGFBR1", "TGFBR2"],
}


# --------------------------------------------------------------------------- H1

def mde_fold(n: np.ndarray, lam: float) -> np.ndarray:
    """Minimum detectable fold change, Poisson variance-stabilised, alpha=0.05 two-sided, power 0.80."""
    z = stats.norm.ppf(0.975) + stats.norm.ppf(0.80)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(n * lam > 0, (1.0 + z / np.sqrt(n * lam)) ** 2, np.inf)


def h1_curves(detection: pd.DataFrame, design_effects: dict[float, float]) -> pd.DataFrame:
    """Analytical MDE/n_eff curves plus empirical v3 simulation power, in one table.

    meets_locked_criterion is reserved STRICTLY for pooled rows where BOTH power and
    zonation FPR are measured and effect <= 1.5x. Rows that evaluate only one side carry
    the partial flags meets_mde_le_1p5 / meets_power_ge_0p8 and leave the joint flag NA.
    """
    de65 = design_effects.get(PRIMARY_R, np.nan)
    rows = []
    n_T = [5, 10, 25, 50, 100, 250, 500, 1000]
    rates = [0.001, 0.01, 0.05, 0.10, 0.25, 0.50]
    for n, lam in product(n_T, rates):
        f = float(mde_fold(np.array([n]), lam)[0])
        n_eff = n / de65 if np.isfinite(de65) and de65 > 0 else np.nan
        f_eff = float(mde_fold(np.array([n_eff]), lam)[0]) if np.isfinite(n_eff) else np.nan
        rows.append({
            "source": "analytical", "null": "", "score": "", "effect_f": "",
            "n_T": n, "detection_rate": lam,
            "mde_fold_change": round(f, 4) if np.isfinite(f) else np.inf,
            "design_effect_r65": round(de65, 4) if np.isfinite(de65) else "",
            "n_eff": round(n_eff, 4) if np.isfinite(n_eff) else "",
            "mde_fold_change_at_n_eff": round(f_eff, 4) if np.isfinite(f_eff) else "",
            "expected_positive_cells": round(n * lam, 3),
            "meets_mde_le_1p5": bool(np.isfinite(f) and f <= 1.5),
            "meets_power_ge_0p8": "",
            "meets_locked_criterion": "",      # NA: zonation FPR not evaluated analytically
            "power": "", "zonation_fpr": "",
        })
    analytical = pd.DataFrame(rows)

    # Empirical: v3 pooled deliverable (power vs zonation FPR per score x null x effect).
    d = pd.read_csv(CALIB_DELIV)
    emp = []
    for _, r in d.iterrows():
        for f in ("1.1", "1.25", "1.5", "2.0"):
            power = r.get(f"proximity_f{f}", np.nan)
            fpr = r.get(f"zonation_f{f}", np.nan)
            # Locked H1 adequacy: power >= 0.80 AND zonation FPR <= 0.10 AND effect <= 1.5x.
            joint = bool(power >= 0.80 and fpr <= 0.10 and float(f) <= 1.5)
            emp.append({
                "source": "empirical_v3_pooled", "null": r["null"], "score": r["score"],
                "effect_f": f, "n_T": "", "detection_rate": "",
                "mde_fold_change": "", "expected_positive_cells": "",
                "meets_mde_le_1p5": "", "meets_power_ge_0p8": bool(power >= 0.80),
                "meets_locked_criterion": joint,
                "power": round(float(power), 4), "zonation_fpr": round(float(fpr), 4),
            })
    empirical = pd.DataFrame(emp)

    # Per-section empirical power at the ~25 T-cell floor, from the full calibration table.
    ct = pd.read_csv(CALIB_TABLE)
    ct = ct[(ct.scenario == "proximity") & (ct.score == "Q")]
    per_sec = (ct.groupby(["section", "null", "effect"], as_index=False)
                 .rate_p05.mean().rename(columns={"rate_p05": "power"}))
    per_sec["source"] = "empirical_v3_by_section"
    per_sec["score"] = "Q"
    per_sec["effect_f"] = per_sec.effect.astype(str)
    per_sec["meets_power_ge_0p8"] = per_sec.power >= 0.80
    per_sec["meets_locked_criterion"] = ""     # NA: zonation FPR not evaluated per section
    per_sec = per_sec[["source", "section", "null", "score", "effect_f", "power",
                       "meets_power_ge_0p8", "meets_locked_criterion"]]

    # Observed per-gene detection on the real breast panel, joined to its own MDE at the measured n_T.
    det = detection.copy()
    det["source"] = "observed_breast_panel"
    det["mde_fold_change_at_65um"] = [
        round(float(mde_fold(np.array([9.34]), max(dr, 1e-9))[0]), 4) for dr in det.detection_rate
    ]
    det["meets_power_ge_0p8"] = ""
    det["meets_locked_criterion"] = ""      # NA: observed panel rows evaluate neither side
    out = pd.concat([analytical, empirical, per_sec, det], ignore_index=True, sort=False)
    return out


# ------------------------------------------------------------------- neighbourhoods

def label_cells(expr: pd.DataFrame) -> pd.Series:
    """Coarse marker-threshold cell types. Expression-derived: the declared residual circularity."""
    tum = expr[TYPING["tumour"]].sum(axis=1) > 0
    tcl = expr[TYPING["tcell"]].sum(axis=1) > 0
    mye = expr[TYPING["myeloid"]].sum(axis=1) > 0
    strm = expr[TYPING["stromal"]].sum(axis=1) > 0
    lab = pd.Series("other", index=expr.index, dtype=object)
    lab[strm] = "stromal"
    lab[mye] = "myeloid"
    lab[tum] = "tumour"
    lab[tcl] = "tcell"          # T-cell call wins: it is the scarce, decisive label
    return lab


def spatial_compartment(xy: np.ndarray, labels: pd.Series, k: int = 6) -> np.ndarray:
    """Classify every cell as residing inside a tumour nest, independent of its OWN label.

    Amendment 1 / QA bug 1: tumour and T-cell labels are mutually exclusive, so a T cell can
    never satisfy `is_tumour`. Compartment must come from the surrounding tissue, not the
    focal identity. A cell is intratumoral if >= 50% of its k nearest NON-SELF neighbours are
    tumour cells, i.e. it physically sits within a tumour nest.
    """
    tree = cKDTree(xy)
    is_tum = (labels == "tumour").to_numpy()
    _, idx = tree.query(xy, k=k + 1)          # first hit is the cell itself
    nb = idx[:, 1:]
    return is_tum[nb].mean(axis=1) >= 0.5


def anchor_table(xy, labels, areas, radii, s_counts=None, size_factor=None, sgene_names=None,
                 intratumoral=None, protein=None):
    """Continuous E (geometry only) and, when expression is supplied, disjoint S, per anchor per radius."""
    tree = cKDTree(xy)
    is_tum = (labels == "tumour").to_numpy()
    is_T = (labels == "tcell").to_numpy()

    # Anchors: interface tumour cells (>=1 non-tumour neighbour within CONTACT_UM).
    anchors = []
    for i in np.flatnonzero(is_tum):
        nb = tree.query_ball_point(xy[i], CONTACT_UM)
        if any(not is_tum[j] for j in nb if j != i):
            anchors.append(i)
    anchors = np.array(anchors, dtype=int)

    # Nearest T distance is defined for every anchor regardless of radius.
    if is_T.sum() > 0:
        d_near, _ = cKDTree(xy[is_T]).query(xy[anchors], k=1)
    else:
        d_near = np.full(len(anchors), np.inf)

    rows = []
    for r in radii:
        nbrs = tree.query_ball_point(xy[anchors], r)
        for k, (ai, nb) in enumerate(zip(anchors, nbrs)):
            nb = np.asarray(nb, dtype=int)
            m_T = is_T[nb]
            # Compartment from surrounding tissue, NOT from the cell's own label (QA bug 1).
            m_in = intratumoral[nb]
            area_in = areas[nb][m_in].sum()
            area_out = areas[nb][~m_in].sum()
            n_T_in = int((m_T & m_in).sum())       # T cells sitting inside a tumour nest
            n_T_out = int((m_T & ~m_in).sum())     # T cells in stroma
            # Amendment 2: with an empty compartment the density is undefined, not zero.
            # Forcing it to 0 made E an artefact of eps again (same class as A1.1).
            no_support = (area_in <= 0) or (area_out <= 0)
            rho_in = n_T_in / area_in if area_in > 0 else np.nan
            rho_out = n_T_out / area_out if area_out > 0 else np.nan
            E_val = (np.nan if no_support
                     else float(np.log2((rho_out + EPS) / (rho_in + EPS))))
            n_T = int(m_T.sum())
            rec = {
                "anchor_cell_index": int(ai), "radius_um": r,
                "n_cells": int(len(nb)), "n_T": n_T,
                "n_T_intratumoral": n_T_in, "n_T_peritumoral": n_T_out,
                "area_tumour_um2": round(float(area_in), 2),
                "area_stromal_um2": round(float(area_out), 2),
                "rho_T_intratumoral": rho_in, "rho_T_peritumoral": rho_out,
                "E_exclusion": E_val, "no_compartment_support": bool(no_support),
                "d_nearest_T_um": float(min(d_near[k], r)),
                "d_nearest_T_censored": bool(d_near[k] > r),
                "tissue_coverage": float(areas[nb].sum() / (np.pi * r * r)),
            }
            if s_counts is not None:
                sf = size_factor[nb].sum()
                vals = (s_counts[nb].sum(axis=0) / sf) if sf > 0 else np.zeros(len(sgene_names))
                for g, v in zip(sgene_names, np.asarray(vals).ravel()):
                    rec[f"S_raw_{g}"] = float(v)
            if protein is not None:
                # Orthogonal, non-transcriptomic compartment means (E1c protein IF audit).
                for pname, pvals in protein.items():
                    v_in = pvals[nb][m_in]
                    v_out = pvals[nb][~m_in]
                    rec[f"prot_{pname}_intratumoral"] = float(v_in.mean()) if len(v_in) else np.nan
                    rec[f"prot_{pname}_peritumoral"] = float(v_out.mean()) if len(v_out) else np.nan
            rows.append(rec)
    return pd.DataFrame(rows), anchors


def finalise(df: pd.DataFrame, informative: list[str] | None) -> pd.DataFrame:
    """Composite S from informative genes only, NOT_TESTABLE routing, 5-way category."""
    df = df.copy()
    cov5 = df.groupby("radius_um").tissue_coverage.transform(lambda s: s.quantile(0.05))
    df["edge_truncated"] = df.tissue_coverage < cov5

    if informative:
        for r, sub in df.groupby("radius_um"):
            z = []
            for g in informative:
                col = sub[f"S_raw_{g}"]
                sd = col.std(ddof=0)
                z.append((col - col.mean()) / sd if sd > 0 else col * 0.0)
            df.loc[sub.index, "S_suppression"] = np.mean(z, axis=0)
        df["n_informative_S_genes"] = len(informative)
    else:
        df["S_suppression"] = np.nan
        df["n_informative_S_genes"] = 0

    insufficient_T = df.n_T < T_FLOOR
    no_S = df.n_informative_S_genes == 0
    no_comp = df.no_compartment_support.astype(bool)      # Amendment 2
    df["testable_status"] = np.where(
        insufficient_T | no_S | no_comp, "NOT_TESTABLE", "TESTABLE")
    reasons = []
    for iT, nS, nc in zip(insufficient_T, no_S, no_comp):
        r = []
        if iT:
            r.append(f"n_T<{T_FLOOR}")
        if nS:
            r.append("no_informative_S_genes")
        if nc:
            r.append("no_compartment_support")
        reasons.append(" & ".join(r))
    df["not_testable_reason"] = reasons

    # E1b item 1 (resolves A1.5): desert status is ORTHOGONAL to testability. The locked
    # category logic below is left byte-identical, so its Immune_Desert branch stays
    # provably dead; this column is the usable one.
    df["is_immune_desert"] = df.n_T < DESERT_T

    # E1b item 2 (addresses A1.6): S residualised on local density within section.
    df["S_resid"] = np.nan
    if "section" not in df.columns:
        df["section"] = "_single"
    for (_sec, _r), sub in df.groupby(["section", "radius_um"]):
        m = sub.S_suppression.notna() & (sub.n_cells > 0)
        if m.sum() < 3:
            continue
        x = np.log1p(sub.loc[m, "n_cells"].to_numpy(float))
        y = sub.loc[m, "S_suppression"].to_numpy(float)
        if np.std(x) == 0:
            df.loc[sub.index[m], "S_resid"] = y - y.mean()
            continue
        b1, b0 = np.polyfit(x, y, 1)
        df.loc[sub.index[m], "S_resid"] = y - (b0 + b1 * x)

    df["category"] = "NOT_TESTABLE"
    for r, sub in df.groupby("radius_um"):
        ok = sub[sub.testable_status == "TESTABLE"]
        if ok.empty:
            continue
        tE, tS = ok.E_exclusion.median(), ok.S_suppression.median()
        cat = np.where(ok.n_T < DESERT_T, "Immune_Desert",
              np.where((ok.E_exclusion > tE) & (ok.S_suppression <= tS), "Excluded",
              np.where((ok.E_exclusion <= tE) & (ok.S_suppression > tS), "Infiltrated_with_S",
              np.where((ok.E_exclusion <= tE) & (ok.S_suppression <= tS), "Infiltrated_no_S",
                       "Intermediate_Mixed"))))
        df.loc[ok.index, "category"] = cat
    return df


def block_bootstrap_rho(df: pd.DataFrame, xy: np.ndarray, anchors: np.ndarray, rng) -> dict:
    """Spearman rho(E,S) with 200 um spatial block bootstrap: respects spatial dependence."""
    ok = df[(df.testable_status == "TESTABLE") & df.S_suppression.notna() & df.E_exclusion.notna()]
    if len(ok) < 10:
        return {"status": "NOT_TESTABLE", "n_testable_anchors": int(len(ok)),
                "reason": "fewer than 10 testable anchors; H2.0 not evaluated"}
    pos = xy[anchors]
    idx = {a: i for i, a in enumerate(anchors)}
    p = pos[[idx[a] for a in ok.anchor_cell_index]]
    blocks = (p // BLOCK_UM).astype(int)
    keys = [tuple(b) for b in blocks]
    uniq = sorted(set(keys))
    by_block = {u: np.flatnonzero([k == u for k in keys]) for u in uniq}
    rho_obs = float(stats.spearmanr(ok.E_exclusion, ok.S_suppression).statistic)
    draws = []
    for _ in range(N_BOOT):
        pick = rng.choice(len(uniq), size=len(uniq), replace=True)
        sel = np.concatenate([by_block[uniq[i]] for i in pick])
        if len(sel) < 10:
            continue
        e, s = ok.E_exclusion.to_numpy()[sel], ok.S_suppression.to_numpy()[sel]
        if np.std(e) == 0 or np.std(s) == 0:
            continue
        draws.append(stats.spearmanr(e, s).statistic)
    draws = np.array([d for d in draws if np.isfinite(d)])
    lo, hi = (np.percentile(draws, [2.5, 97.5]) if len(draws) else (np.nan, np.nan))
    return {
        "status": "EVALUATED", "n_testable_anchors": int(len(ok)),
        "n_blocks": len(uniq), "n_valid_bootstrap": int(len(draws)),
        "spearman_rho": round(rho_obs, 4),
        "ci95_low": round(float(lo), 4), "ci95_high": round(float(hi), 4),
        "excludes_zero": bool(np.isfinite(lo) and (lo > 0 or hi < 0)),
        "inference_scope": "n=1 specimen, single-FOV-pair, EXPLORATORY ONLY; no population inference",
    }


# -------------------------------------------------------------------- sensitivity

def cluster_bootstrap_rho(df: pd.DataFrame, group: str, ycol: str, rng, n_boot: int = N_BOOT) -> dict:
    """Patient-level cluster bootstrap: resample TUMOURS, never sections or anchors.

    E1b item 5. Sections from one tumour are dependent; pooling them as independent is the
    pseudoreplication this whole study is trying to avoid.
    """
    ok = df[(df.testable_status == "TESTABLE") & df.E_exclusion.notna() & df[ycol].notna()]
    if ok.empty or ok[group].nunique() < 3:
        return {"status": "NOT_TESTABLE", "y": ycol,
                "n_testable_anchors": int(len(ok)),
                "n_groups": int(ok[group].nunique()) if len(ok) else 0,
                "reason": "fewer than 3 independent clusters; no patient-level inference possible"}
    groups = ok[group].unique()
    by_g = {g: ok.index[ok[group] == g].to_numpy() for g in groups}
    rho_obs = float(stats.spearmanr(ok.E_exclusion, ok[ycol]).statistic)
    draws = []
    for _ in range(n_boot):
        pick = rng.choice(len(groups), size=len(groups), replace=True)
        sel = np.concatenate([by_g[groups[i]] for i in pick])
        e = ok.E_exclusion.loc[sel].to_numpy()
        s = ok[ycol].loc[sel].to_numpy()
        if len(sel) < 10 or np.std(e) == 0 or np.std(s) == 0:
            continue
        draws.append(stats.spearmanr(e, s).statistic)
    draws = np.array([d for d in draws if np.isfinite(d)])
    lo, hi = (np.percentile(draws, [2.5, 97.5]) if len(draws) else (np.nan, np.nan))
    return {
        "status": "EVALUATED", "y": ycol,
        "n_testable_anchors": int(len(ok)), "n_groups": int(len(groups)),
        "resampling_unit": group, "n_valid_bootstrap": int(len(draws)),
        "spearman_rho": round(rho_obs, 4),
        "ci95_low": round(float(lo), 4), "ci95_high": round(float(hi), 4),
        "excludes_zero": bool(np.isfinite(lo) and (lo > 0 or hi < 0)),
    }


# --------------------------------------------------------------- full 16-section PDAC

COSMX_UM_PER_PX = 0.18      # empirically verified: regressing U5-a crop x_um on CenterX_global_px
                            # gives slope 0.18000000, intercept 0, max residual 2.3e-12 um.
                            # NOT the generic SMI default of 0.12028, which would be 50% wrong.
PDAC_TUMOUR_TYPES = {"Malignant"}
PDAC_TCELL_TYPES = {"CD8+ T", "CD4+ T", "Treg"}
PDAC_QC_FAIL_TYPES = {"Noise", "uninformative_EVEN"}
PROTEIN_CHANNELS = ["Mean.PanCK", "Mean.CD3", "Mean.CD45", "Mean.DAPI", "Mean.MembraneStain"]

SECTION_COLS = ["sample_id", "section", "Section", "sample", "Sample", "slide", "SlideID",
                "fov_section", "section_id"]
TUMOUR_COLS = ["tumour", "tumor", "Tumour", "Tumor", "patient", "Patient", "patient_id", "donor", "TumourID"]
TYPE_COLS = ["annotation_majortypes", "cell_type_marker", "cell_type", "celltype", "CellType",
             "cell_types", "annotation", "author_cell_type"]
X_COLS = ["x_um", "x_centroid", "x_slide_mm", "CenterX_global_px", "x", "x_global_px"]
Y_COLS = ["y_um", "y_centroid", "y_slide_mm", "CenterY_global_px", "y", "y_global_px"]


def _pick(cols, candidates, what):
    for c in candidates:
        if c in cols:
            return c
    raise KeyError(f"Could not find a {what} column. Tried {candidates}. Observed columns: {sorted(cols)}")


def pdac_full_es(rng, out_dir: Path, h5ad: Path, breast_median_area: float) -> dict:
    """Full 16-section / 13-tumour PDAC (E, S), streamed section-by-section with backed='r'.

    Memory-safe on 16 GB: only one section's dense S-gene block is ever materialised.
    """
    import anndata as ad_mod
    adata = ad_mod.read_h5ad(h5ad, backed="r")
    obs = adata.obs
    cols = set(obs.columns)
    sec_c = _pick(cols, SECTION_COLS, "section")
    typ_c = _pick(cols, TYPE_COLS, "cell type")
    x_c, y_c = _pick(cols, X_COLS, "x coordinate"), _pick(cols, Y_COLS, "y coordinate")
    try:
        tum_c = _pick(cols, TUMOUR_COLS, "tumour")
    except KeyError:
        tum_c = None

    genes = list(adata.var_names)
    # E1c: restrict to probe_type == 'Base'. Spike-in probes are NaN on slides lacking the
    # add-on panel and Negprob are negative controls; neither belongs in a size factor.
    if "probe_type" in adata.var.columns:
        base_mask = (adata.var["probe_type"].astype(str) == "Base").to_numpy()
    else:
        base_mask = np.ones(len(genes), dtype=bool)
    base_idx = set(np.flatnonzero(base_mask).tolist())
    s_present = [g for g in S_GENES if g in genes and genes.index(g) in base_idx]
    s_idx = [genes.index(g) for g in s_present]
    # Item 3: mask every S gene BEFORE size factors, and keep only Base probes.
    keep_idx = [j for j, g in enumerate(genes) if (j in base_idx) and (g not in set(S_GENES))]
    assert not (set(S_GENES) & {genes[j] for j in keep_idx}), "S gene leaked into size factor"
    assert all(base_mask[j] for j in keep_idx), "non-Base probe leaked into size factor"

    # Section -> tumour crosswalk. ALWAYS the repo folds file: obs['donor'] carries 16 values
    # and splits 011/011_2nd, 2626/2626_B, 2762/2762_2nd, which would silently reintroduce the
    # pseudoreplication this analysis exists to avoid.
    folds = pd.read_csv(ROOT / "model_dev/results/phase1/folds.csv", dtype=str)
    xwalk = dict(zip(folds.section, folds.tumour))
    tum_c = None

    frames, per_section = [], []
    for sec in obs[sec_c].astype(str).unique():
        mask = (obs[sec_c].astype(str) == sec).to_numpy()
        sub = adata[mask]
        sobs = sub.obs
        # Pixels -> micrometres with the empirically verified scale.
        xy = np.c_[sobs[x_c].to_numpy(float), sobs[y_c].to_numpy(float)] * COSMX_UM_PER_PX
        raw = sobs[typ_c].astype(str)
        labels = pd.Series(
            np.where(raw.isin(PDAC_TUMOUR_TYPES), "tumour",
                     np.where(raw.isin(PDAC_TCELL_TYPES), "tcell", "other")),
            index=sobs.index)
        M = sparse.csc_matrix(sub.to_memory().X)
        s_counts = np.asarray(M[:, s_idx].todense()) if s_idx else None
        size_factor = np.asarray(M[:, keep_idx].sum(axis=1)).ravel()
        # True per-cell area in um^2 from obs['Area'] (px^2), not a borrowed constant.
        if "Area" in sobs.columns:
            areas = sobs["Area"].to_numpy(float) * (COSMX_UM_PER_PX ** 2)
            area_src = "obs['Area'] * 0.18^2"
        else:
            areas = np.full(len(xy), breast_median_area)
            area_src = "breast median constant (obs['Area'] absent)"
        prot = {p: sobs[p].to_numpy(float) for p in PROTEIN_CHANNELS if p in sobs.columns}
        tbl, _ = anchor_table(xy, labels, areas, RADII, s_counts, size_factor, s_present,
                              intratumoral=spatial_compartment(xy, labels),
                              protein=prot or None)
        tbl["section"] = sec
        tbl["tumour"] = xwalk.get(sec, f"UNMAPPED_{sec}")
        tbl["coordinate_units"] = "um"
        frames.append(tbl)

        qc = raw.isin(PDAC_QC_FAIL_TYPES)
        rec = {"section": sec, "n_cells": int(mask.sum()),
               "n_T": int((labels == "tcell").sum()),
               "n_tumour": int((labels == "tumour").sum()),
               "n_qc_fail_cells": int(qc.sum()),
               "qc_fail_area_fraction": round(float(areas[qc.to_numpy()].sum() / areas.sum()), 6),
               "tumour": tbl["tumour"].iloc[0], "area_source": area_src,
               "median_cell_area_um2": round(float(np.median(areas)), 2),
               "size_factor_nan": int(np.isnan(size_factor).sum()),
               "size_factor_median": float(np.median(size_factor))}
        # Protein IF sanity: do the orthogonal stains agree with the transcriptomic labels?
        if "Mean.PanCK" in sobs.columns:
            pk = sobs["Mean.PanCK"].to_numpy(float)
            m = (labels == "tumour").to_numpy()
            rec["panck_malignant_over_other"] = round(
                float(pk[m].mean() / pk[~m].mean()), 4) if (~m).any() and pk[~m].mean() > 0 else np.nan
        if "Mean.CD3" in sobs.columns:
            cd3 = sobs["Mean.CD3"].to_numpy(float)
            m = (labels == "tcell").to_numpy()
            rec["cd3_T_over_nonT"] = round(
                float(cd3[m].mean() / cd3[~m].mean()), 4) if m.any() and cd3[~m].mean() > 0 else np.nan
        per_section.append(rec)
    adata.file.close()

    full = pd.concat(frames, ignore_index=True)
    informative = [g for g in s_present
                   if full[f"S_raw_{g}"].gt(0).mean() >= MIN_DETECTION] if s_present else []
    full = finalise(full, informative)

    # Orthogonal protein exclusion proxy: built ONLY from CD3 immunofluorescence intensity,
    # with no transcript input at all. This is the anti-circularity control.
    if {"prot_Mean.CD3_intratumoral", "prot_Mean.CD3_peritumoral"} <= set(full.columns):
        a_in = full["prot_Mean.CD3_intratumoral"].to_numpy(float)
        a_out = full["prot_Mean.CD3_peritumoral"].to_numpy(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            full["E_protein"] = np.log2((a_out + 1.0) / (a_in + 1.0))
        full.loc[full.no_compartment_support.astype(bool), "E_protein"] = np.nan
    full.insert(0, "dataset", "pdac_smi_full_16section")
    out_csv = out_dir / "e1_pdac_full_16sec_es_anchors.csv.gz"
    full.to_csv(out_csv, index=False, compression="gzip")

    unmapped = sorted({t for t in full.tumour.unique() if str(t).startswith("UNMAPPED_")})
    summary = {
        "source_h5ad": str(h5ad), "columns_used": {"section": sec_c, "tumour": tum_c or "folds.csv crosswalk",
                                                   "cell_type": typ_c, "x": x_c, "y": y_c},
        "n_sections": int(full.section.nunique()), "n_tumours": int(full.tumour.nunique()),
        "unmapped_sections": unmapped,
        "S_genes_present_in_cosmx": s_present,
        "S_genes_absent_from_cosmx": [g for g in S_GENES if g not in genes],
        "S_genes_informative": informative,
        "per_section": per_section,
        "anchor_counts_by_radius": {
            str(r): {"anchors": int(len(g)),
                     "TESTABLE": int((g.testable_status == "TESTABLE").sum()),
                     "testable_fraction": round(float((g.testable_status == "TESTABLE").mean()), 6),
                     "is_immune_desert": int(g.is_immune_desert.sum()),
                     "no_compartment_support": int(g.no_compartment_support.sum()),
                     "median_n_T": float(g.n_T.median())}
            for r, g in full.groupby("radius_um")},
        "patient_level_independence": {
            str(r): {
                "E_vs_S": cluster_bootstrap_rho(g, "tumour", "S_suppression", rng),
                "E_vs_S_resid": cluster_bootstrap_rho(g, "tumour", "S_resid", rng),
            } for r, g in full.groupby("radius_um")},
        "protein_if_audit": {
            "description": ("E_protein = log2((peritumoral Mean.CD3 + 1)/(intratumoral Mean.CD3 + 1)). "
                            "Built from immunofluorescence only, no transcripts: an orthogonal "
                            "anti-circularity control on the transcriptomic E."),
            "per_radius": {
                str(r): {
                    "E_transcriptomic_vs_E_protein": cluster_bootstrap_rho(
                        g.assign(S_suppression=g.get("E_protein")), "tumour", "S_suppression", rng),
                    "E_protein_vs_S": cluster_bootstrap_rho(
                        g.assign(E_exclusion=g.get("E_protein")), "tumour", "S_suppression", rng),
                    "E_protein_vs_S_resid": cluster_bootstrap_rho(
                        g.assign(E_exclusion=g.get("E_protein")), "tumour", "S_resid", rng),
                } for r, g in full.groupby("radius_um")} if "E_protein" in full.columns else {},
        },
        "per_tumour": (full[full.testable_status == "TESTABLE"]
                       .groupby(["tumour", "radius_um"])
                       .agg(n_anchors=("n_T", "size"), median_E=("E_exclusion", "median"),
                            median_S=("S_suppression", "median"), median_S_resid=("S_resid", "median"))
                       .reset_index().to_dict("records")),
        "caveats": [
            "sections from one tumour are dependent; all CIs resample TUMOURS, never sections",
            "per-cell areas unavailable in CosMx: breast median used as a declared constant",
            "cell-type calls are author/marker derived: residual circularity declared",
        ],
    }
    (out_dir / "e1_pdac_full_13tumour_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    return summary


def one_section_per_tumour(rng) -> pd.DataFrame:
    """Resolve the Fisher-independence flag: enumerate all one-section-per-tumour selections."""
    h = pd.read_csv(HEADLINE)
    h = h[(h.sender == "CAF_fibroblast") & (h.receiver == "T_cell") &
          (h.ligand == "CXCL12") & (h.receptor == "CXCR4")]
    rows = []
    for (ann, null), sub in h.groupby(["annotation", "null"]):
        by_t = {t: g for t, g in sub.groupby("tumour")}
        multi = {t: list(g.section.unique()) for t, g in by_t.items() if g.section.nunique() > 1}
        combos = list(product(*[v for v in multi.values()])) if multi else [()]
        for combo in combos:
            chosen = dict(zip(multi.keys(), combo))
            keep = []
            for t, g in by_t.items():
                keep.append(g[g.section == chosen[t]] if t in chosen else g)
            sel = pd.concat(keep).drop_duplicates(subset=["tumour"], keep="first")
            q = sel.ratio_q_bh.dropna()
            z = sel.ratio_z.dropna()
            rows.append({
                "annotation": ann, "null": null,
                "selection": "|".join(f"{t}:{s}" for t, s in sorted(chosen.items())) or "all_single",
                "n_tumours": int(sel.tumour.nunique()),
                "n_sig_q05": int((q < 0.05).sum()),
                "frac_z_positive": round(float((z > 0).mean()), 4) if len(z) else np.nan,
                "median_ratio_z": round(float(z.median()), 4) if len(z) else np.nan,
                "median_ratio_obs": round(float(sel.ratio_obs.median()), 4),
            })
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- main

def main() -> None:
    rng = np.random.default_rng(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    import scanpy as sc

    # ---- breast panel verification
    ad = sc.read_10x_h5(BREAST / "cell_feature_matrix.h5")
    ad.var_names_make_unique()
    genes = list(ad.var_names)
    X = sparse.csc_matrix(ad.X)
    cells = pd.read_csv(BREAST / "cells.csv.gz")
    assert len(cells) == ad.n_obs, "cells.csv and matrix disagree on cell count"

    def dense(names):
        present = [g for g in names if g in genes]
        arr = np.zeros((ad.n_obs, len(present)))
        for j, g in enumerate(present):
            arr[:, j] = X[:, genes.index(g)].toarray().ravel()
        return pd.DataFrame(arr, columns=present)

    all_markers = sorted({g for v in TYPING.values() for g in v} | set(S_GENES) |
                         {g for v in PATHWAYS.values() for g in v})
    expr = dense(all_markers)
    detection = pd.DataFrame({
        "gene": all_markers,
        "on_panel": [g in genes for g in all_markers],
        "detection_rate": [float((expr[g] > 0).mean()) if g in expr else 0.0 for g in all_markers],
        "total_counts": [float(expr[g].sum()) if g in expr else 0.0 for g in all_markers],
    })
    detection["informative_for_S"] = detection.gene.isin(S_GENES) & (detection.detection_rate >= MIN_DETECTION)

    pathway_verdicts = {}
    for p, gs in PATHWAYS.items():
        miss = [g for g in gs if g not in genes]
        if miss:
            pathway_verdicts[p] = {"verdict": "NOT_TESTABLE", "reason": f"absent from panel: {miss}"}
        else:
            drs = {g: float((expr[g] > 0).mean()) for g in gs}
            lo = min(drs.values())
            pathway_verdicts[p] = {
                "verdict": "TESTABLE" if lo >= 0.10 else ("MARGINAL" if lo >= MIN_DETECTION else "NOT_TESTABLE"),
                "detection_rates": {k: round(v, 6) for k, v in drs.items()},
                "limiting_gene": min(drs, key=drs.get), "limiting_detection_rate": round(lo, 6),
            }

    informative = [g for g in S_GENES if g in expr and (expr[g] > 0).mean() >= MIN_DETECTION]
    dropped_S = [g for g in S_GENES if g in expr and g not in informative]

    # ---- breast (E, S)
    labels = label_cells(expr)
    xy = cells[["x_centroid", "y_centroid"]].to_numpy(float)
    areas = cells["cell_area"].to_numpy(float)

    s_idx = [genes.index(g) for g in informative]
    s_counts = np.asarray(X[:, s_idx].todense()) if s_idx else None
    # QA bug 2: mask ALL nine locked S_GENES from the size factor, not just the informative
    # subset, otherwise CD274 and PDCD1 leak into the normalisation denominator.
    s_set = set(S_GENES)
    keep = [j for j, g in enumerate(genes) if g not in s_set]      # pre-transform masking
    size_factor = np.asarray(X[:, keep].sum(axis=1)).ravel()
    assert not (s_set & {genes[j] for j in keep}), "S gene leaked into size factor"

    intratum = spatial_compartment(xy, labels)
    breast, anchors = anchor_table(xy, labels, areas, RADII, s_counts, size_factor, informative,
                                   intratumoral=intratum)
    breast = finalise(breast, informative)
    breast.insert(0, "dataset", "breast_xenium_2fov")
    breast.insert(1, "inference_scope", "n=1_patient_methods_illustration_only")
    breast.to_csv(OUT / "e1_breast_xenium_es_anchors.csv", index=False)

    # ---- H1 curves (needs the measured overlap design effect from the real anchor geometry)
    tree_all = cKDTree(xy)
    design_effects = {}
    for r in RADII:
        mult = np.zeros(len(xy))
        for nb in tree_all.query_ball_point(xy[anchors], r):
            mult[np.asarray(nb, dtype=int)] += 1
        covered = mult[mult > 0]
        design_effects[r] = float(covered.mean()) if len(covered) else np.nan
    det_rows = detection[detection.on_panel][["gene", "detection_rate"]]
    h1 = h1_curves(det_rows, design_effects)
    h1.to_csv(OUT / "h1_power_mde_curves.csv", index=False)

    # ---- PDAC U5-a crop: geometry only, S explicitly unavailable
    crop = pd.read_csv(PDAC_CROP)
    cl = crop.cell_type_marker.map(
        lambda t: "tumour" if t == "epithelial_ductal_tumor" else ("tcell" if t == "T_cell" else "other"))
    cxy = crop[["x_um", "y_um"]].to_numpy(float)
    # No per-cell areas in the crop: use the breast median cell area as a declared constant.
    carea = np.full(len(crop), float(np.median(areas)))
    pdac, _ = anchor_table(cxy, cl, carea, RADII, intratumoral=spatial_compartment(cxy, cl))
    pdac = finalise(pdac, None)
    pdac.insert(0, "dataset", "pdac_smi_U5a_crop")
    pdac["S_suppression"] = "NOT_AVAILABLE_PENDING_H5AD"
    pdac["S_status"] = "NOT_AVAILABLE_PENDING_H5AD"
    pdac["cell_area_note"] = f"constant {np.median(areas):.1f} um2 (breast median); crop has no per-cell area"
    pdac.to_csv(OUT / "e1_pdac_u5a_crop_geometric_e.csv", index=False)

    # ---- full 16-section / 13-tumour PDAC (E, S), only when the h5ad is actually on disk
    pdac_full = None
    if PDAC_H5AD.exists():
        print(f"[E1b] raw_meta_data_final.h5ad found -> running full 16-section PDAC (E, S)")
        pdac_full = pdac_full_es(rng, OUT, PDAC_H5AD, float(np.median(areas)))
    else:
        print("[E1b] raw_meta_data_final.h5ad absent -> PDAC full (E,S) skipped, nothing fabricated")

    # ---- one-section-per-tumour sensitivity
    sens = one_section_per_tumour(rng)
    sens.to_csv(OUT / "e1_pdac_one_section_per_tumour_sensitivity.csv", index=False)

    # ---- independence + summary
    indep = block_bootstrap_rho(breast[breast.radius_um == PRIMARY_R], xy, anchors, rng)

    def counts(df):
        return {str(r): {"no_compartment_support_rows": int(g.no_compartment_support.sum()),
                         "TESTABLE": int((g.testable_status == "TESTABLE").sum()),
                         "NOT_TESTABLE": int((g.testable_status == "NOT_TESTABLE").sum()),
                         "testable_fraction": round(float((g.testable_status == "TESTABLE").mean()), 6),
                         "median_n_T": float(g.n_T.median()), "max_n_T": int(g.n_T.max()),
                         "categories": g.category.value_counts().to_dict()}
                for r, g in df.groupby("radius_um")}

    # Degeneracy diagnostics. These do NOT alter the locked E/S estimators; they audit them.
    diag = {}
    for r in RADII:
        ok = breast[(breast.radius_um == r) & (breast.testable_status == "TESTABLE")]
        if len(ok) < 3:
            diag[str(r)] = {"n_testable": int(len(ok)), "status": "too few testable anchors to audit"}
            continue
        lr_out = np.log2(ok.rho_T_peritumoral + EPS)
        diag[str(r)] = {
            "n_testable": int(len(ok)),
            "frac_zero_intratumoral_T": round(float((ok.n_T_intratumoral == 0).mean()), 4),
            "corr_E_vs_log2_rho_peritumoral": round(float(np.corrcoef(ok.E_exclusion, lr_out)[0, 1]), 4),
            "corr_E_vs_n_cells": round(float(np.corrcoef(ok.E_exclusion, ok.n_cells)[0, 1]), 4),
            "corr_S_vs_n_cells": round(float(np.corrcoef(ok.S_suppression, ok.n_cells)[0, 1]), 4),
            "E_sd": round(float(ok.E_exclusion.std()), 4),
            "spearman_rho_E_S_naive": round(float(stats.spearmanr(ok.E_exclusion, ok.S_suppression).statistic), 4),
        }
    desert_reachable = bool(DESERT_T > T_FLOOR)

    summary = {
        "run": "E1", "seed": SEED, "plan": "docs/phase1_design/PRE_REGISTERED_ANALYSIS_PLAN.md",
        "PLAN_DEFECTS_FOUND": {
            "immune_desert_category_unreachable": {
                "detected": not desert_reachable,
                "explanation": (f"Plan 1.4 assigns Immune_Desert when n_T<{DESERT_T}, but plan 1.3 routes "
                                f"n_T<{T_FLOOR} to NOT_TESTABLE first. Since {DESERT_T} < {T_FLOOR} the category "
                                "can never be assigned. All desert neighbourhoods are absorbed into NOT_TESTABLE. "
                                "This is the eligibility/label confound occurring inside the plan itself."),
            },
            "E_degenerates_when_no_intratumoral_T": {
                "explanation": ("E = log2((rho_out+eps)/(rho_in+eps)) collapses to log2(rho_out/eps) whenever "
                                "rho_in == 0, making E a monotone function of peritumoral T density on a scale "
                                "fixed by the arbitrary eps, not a ratio. See frac_zero_intratumoral_T."),
            },
            "E_and_S_share_a_density_confound": {
                "explanation": ("E rises and S falls with neighbourhood cell count, so any naive E-S correlation "
                                "is driven by local density, not biology. This is the EXPLAINED_BY_ABUNDANCE mode "
                                "named by the repo's own ccc_audit framework. The naive rho must not be reported "
                                "as a finding."),
            },
        },
        "degeneracy_diagnostics": diag,
        "panel": {"n_genes": len(genes), "n_cells": int(ad.n_obs),
                  "pathway_verdicts": pathway_verdicts,
                  "S_genes_informative": informative, "S_genes_dropped_low_detection": dropped_S,
                  "min_detection_threshold": MIN_DETECTION},
        "breast_geometry": {
            "n_cells": int(len(cells)), "n_anchors": int(len(anchors)),
            "median_cell_area_um2": round(float(np.median(areas)), 2),
            "equiv_cell_diameter_um": round(float(2 * np.sqrt(np.median(areas) / np.pi)), 2),
            "n_T_proxy": int((labels == "tcell").sum()),
            "n_tumour_proxy": int((labels == "tumour").sum()),
        },
        "breast_anchor_counts": counts(breast),
        "pdac_u5a_anchor_counts": counts(pdac),
        "pdac_u5a_n_T_cells_total": int((cl == "tcell").sum()),
        "H2_0_independence_breast_r65": indep,
        "H1_locked_criterion": "power >= 0.80 at effect <= 1.5x AND zonation FPR <= 0.10",
        "H1_configs_meeting_criterion": int(h1[h1.source == "empirical_v3_pooled"].meets_locked_criterion.sum()),
        "H1_configs_evaluated": int((h1.source == "empirical_v3_pooled").sum()),
        "pdac_full_es_status": ("AVAILABLE" if PDAC_H5AD.exists() else "NOT_AVAILABLE_PENDING_H5AD"),
        "breast_patient_level_note": (
            "n=1 patient: patient-level cluster bootstrap is impossible by construction. "
            "The breast CI is a within-specimen spatial block bootstrap and is EXPLORATORY ONLY."),
        "breast_E_vs_S_resid_r65": cluster_bootstrap_rho(
            breast[breast.radius_um == PRIMARY_R].assign(_g=lambda d: d.index % 1),
            "_g", "S_resid", np.random.default_rng(SEED)),
        "pdac_full_summary_file": ("e1_pdac_full_13tumour_summary.json" if pdac_full else None),
        "declared_limitations": [
            "E depends on expression-derived cell-type calls: residual circularity, declared not eliminated",
            "T_FLOOR=25 is transferred from a per-section v3 calibration to per-disk use (conservative)",
            "breast is n=1 patient: methods illustration only, no population inference",
            "PDAC crop has no expression: molecular S never fabricated",
            "overlapping disks are not independent; block bootstrap used for inference",
        ],
    }
    (OUT / "e1_independence_and_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(json.dumps({k: summary[k] for k in
                      ("breast_anchor_counts", "pdac_u5a_anchor_counts",
                       "H2_0_independence_breast_r65", "H1_configs_meeting_criterion")}, indent=2))
    print("\npathway verdicts:", json.dumps(pathway_verdicts, indent=2))
    print("\nwrote:", *[p.name for p in sorted(OUT.iterdir())], sep="\n  ")


if __name__ == "__main__":
    main()
