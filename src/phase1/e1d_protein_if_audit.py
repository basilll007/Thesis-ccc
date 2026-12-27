"""E1d: mechanistic dissection of the PDAC CD3 protein-IF paradox and the -a/-b slide batch effect.

Separates four pre-stated, non-exclusive hypotheses for why Mean.CD3 (T vs non-T) < 1.0 in
6 of 16 sections while PanCK passes 16/16:

  H-A  genuine T-cell misannotation  -> annotated T cells also lack CD3 RNA, failure subtype-uniform
  H-B  CD3 channel background/bleed  -> a specific non-T population carries equal/higher Mean.CD3,
                                        and Mean.CD3 tracks DAPI/MembraneStain/area, not lineage
  H-C  subtype-specific              -> CD8+ T passes while CD4+ T / Treg fail
  H-D  slide/batch technical         -> failure tracks -a vs -b and co-varies with segmented area

Mean.CD3 is a per-cell MEAN intensity, so it is mechanically depressed by large segmented area.
That is tested directly rather than assumed either way.

Reads only. Writes exactly two artifacts under results/phase1_e1/. Does not touch
e1_continuous_es_and_power.py or any existing E1 output.

Run:  .venv/bin/python -I src/phase1/e1d_protein_if_audit.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e1_continuous_es_and_power as E  # noqa: E402  (read-only reuse of locked definitions)

ROOT = E.ROOT
OUT = ROOT / "results" / "phase1_e1"
H5AD = ROOT / "data/pdac/mendeley_pdac_smi/raw_meta_data_final.h5ad"
SEED = 42

CHANNELS = ["Mean.CD3", "Mean.CD45", "Mean.PanCK", "Mean.DAPI", "Mean.MembraneStain"]
CD3_RNA = ["CD3E", "CD3D", "CD3G"]
T_SUBTYPES = ["CD8+ T", "CD4+ T", "Treg"]
FOCUS_SUBTYPES = T_SUBTYPES + ["Natural killer", "B", "Plasma", "Macrophage", "CAF",
                               "Malignant", "Noise", "uninformative_EVEN"]
FAILING = ["U4-a", "U7-a", "T4-b", "T5-a", "U2-b", "U1-b"]
PAIRED = {"011": ["U4-a", "U4-b"], "2762": ["T4-a", "T4-b"], "2626": ["U6-a_1", "U6-a_2"]}


def main() -> None:
    import anndata as ad_mod

    rng = np.random.default_rng(SEED)
    adata = ad_mod.read_h5ad(H5AD, backed="r")
    genes = list(adata.var_names)
    base = (adata.var["probe_type"].astype(str) == "Base").to_numpy()
    base_idx = [j for j in range(len(genes)) if base[j]]
    cd3_idx = [genes.index(g) for g in CD3_RNA if g in genes]
    folds = pd.read_csv(ROOT / "model_dev/results/phase1/folds.csv", dtype=str)
    xwalk = dict(zip(folds.section, folds.tumour))

    rows, per_section, cells_keep = [], [], []
    for sec in adata.obs["sample_id"].astype(str).unique():
        m = (adata.obs["sample_id"].astype(str) == sec).to_numpy()
        sub = adata[m]
        o = sub.obs
        typ = o["annotation_majortypes"].astype(str)
        area = o["Area"].to_numpy(float) * (E.COSMX_UM_PER_PX ** 2)
        M = sparse.csc_matrix(sub.to_memory().X)
        cd3_rna = np.asarray(M[:, cd3_idx].sum(axis=1)).ravel() if cd3_idx else np.zeros(m.sum())
        base_tot = np.asarray(M[:, base_idx].sum(axis=1)).ravel()
        is_T = typ.isin(T_SUBTYPES).to_numpy()

        # Background threshold for "protein CD3 positive": the median Malignant cell in the
        # SAME section. Malignant cells are the natural CD3-negative background population.
        mal = typ.eq("Malignant").to_numpy()
        cd3_p = o["Mean.CD3"].to_numpy(float)
        bg = float(np.median(cd3_p[mal])) if mal.any() else float(np.median(cd3_p))
        prot_pos = cd3_p > bg

        # Per section x subtype channel table (analysis 1).
        for st in sorted(set(typ.unique()) | set(FOCUS_SUBTYPES)):
            sm = typ.eq(st).to_numpy()
            if not sm.any():
                continue
            rec = {"section": sec, "tumour": xwalk.get(sec, f"UNMAPPED_{sec}"),
                   "slide_arm": "a" if "-a" in sec else "b",
                   "subtype": st, "n_cells": int(sm.sum()),
                   "median_area_um2": round(float(np.median(area[sm])), 3),
                   "median_base_counts": float(np.median(base_tot[sm])),
                   "cd3_rna_detection_rate": round(float((cd3_rna[sm] > 0).mean()), 6),
                   "median_cd3_rna": float(np.median(cd3_rna[sm]))}
            for ch in CHANNELS:
                v = o[ch].to_numpy(float)
                rec[f"median_{ch}"] = round(float(np.median(v[sm])), 3)
                rec[f"mean_{ch}"] = round(float(v[sm].mean()), 3)
                # Area-normalised: total signal proxy, immune to the mean-intensity/size artefact.
                rec[f"median_{ch}_x_area"] = round(float(np.median(v[sm] * area[sm])), 1)
            rows.append(rec)

        # Per-section diagnostics (analyses 2 and 3).
        nonT = ~is_T
        prec = {
            "section": sec, "tumour": xwalk.get(sec, f"UNMAPPED_{sec}"),
            "slide_arm": "a" if "-a" in sec else "b",
            "is_failing_section": sec in FAILING,
            "n_cells": int(m.sum()), "n_T_annotated": int(is_T.sum()),
            "median_area_um2": round(float(np.median(area)), 3),
            "median_base_counts": float(np.median(base_tot)),
            "cd3_T_over_nonT": round(float(cd3_p[is_T].mean() / cd3_p[nonT].mean()), 4),
            "cd3_bg_threshold_malignant_median": round(bg, 3),
            # H-A: do annotated T cells carry CD3 RNA at all?
            "frac_annotatedT_with_cd3_rna": round(float((cd3_rna[is_T] > 0).mean()), 4),
            "frac_nonT_with_cd3_rna": round(float((cd3_rna[nonT] > 0).mean()), 4),
            "frac_annotatedT_protein_pos": round(float(prot_pos[is_T].mean()), 4),
            "frac_nonT_protein_pos": round(float(prot_pos[nonT].mean()), 4),
            # Consensus: annotated AND RNA-confirmed AND protein-confirmed.
            "n_T_consensus": int((is_T & (cd3_rna > 0) & prot_pos).sum()),
            "n_T_rna_confirmed": int((is_T & (cd3_rna > 0)).sum()),
            # H-B: does Mean.CD3 track general stain uptake / size rather than lineage?
            "spearman_cd3_vs_area": round(float(stats.spearmanr(cd3_p, area).statistic), 4),
            "spearman_cd3_vs_dapi": round(float(stats.spearmanr(cd3_p, o["Mean.DAPI"].to_numpy(float)).statistic), 4),
            "spearman_cd3_vs_membrane": round(
                float(stats.spearmanr(cd3_p, o["Mean.MembraneStain"].to_numpy(float)).statistic), 4),
        }
        # Which non-T population carries the most CD3?
        med_by = {st: float(np.median(cd3_p[typ.eq(st).to_numpy()]))
                  for st in typ.unique() if typ.eq(st).sum() >= 20}
        t_med = float(np.median(cd3_p[is_T])) if is_T.any() else np.nan
        above = {k: round(v, 2) for k, v in sorted(med_by.items(), key=lambda kv: -kv[1])
                 if k not in T_SUBTYPES and v >= t_med}
        prec["median_cd3_annotatedT"] = round(t_med, 3)
        prec["nonT_subtypes_at_or_above_T_cd3"] = above
        # H-C: per-subtype pass/fail within this section
        for st in T_SUBTYPES:
            sm = typ.eq(st).to_numpy()
            prec[f"cd3_{st}_over_nonT"] = (
                round(float(cd3_p[sm].mean() / cd3_p[nonT].mean()), 4) if sm.sum() >= 20 else None)
        per_section.append(prec)

        cells_keep.append(pd.DataFrame({
            "section": sec, "is_T": is_T, "cd3_rna": cd3_rna, "prot_pos": prot_pos,
            "area": area, "cd3_p": cd3_p, "base_tot": base_tot,
        }))
    adata.file.close()

    tbl = pd.DataFrame(rows)
    tbl.to_csv(OUT / "e1d_pdac_protein_if_by_section_subtype.csv", index=False)
    ps = pd.DataFrame(per_section)
    allc = pd.concat(cells_keep, ignore_index=True)

    # ---- consensus-T anchor recount at 65 um (analysis 2, final question)
    consensus = recount_anchors(H5AD, xwalk, rng)

    # ---- slide batch (analysis 3)
    batch = {}
    for tum, secs in PAIRED.items():
        sub = ps[ps.section.isin(secs)].set_index("section")
        if len(sub) != 2:
            continue
        a_s = [s for s in secs if "-a" in s][0] if any("-a" in s for s in secs) else secs[0]
        b_s = [s for s in secs if s != a_s][0]
        st = tbl[tbl.section.isin(secs)]
        batch[tum] = {
            "sections": {"a_arm": a_s, "b_arm": b_s},
            "area_ratio_a_over_b": round(float(sub.loc[a_s, "median_area_um2"] / sub.loc[b_s, "median_area_um2"]), 4),
            "base_counts_ratio_a_over_b": round(
                float(sub.loc[a_s, "median_base_counts"] / max(sub.loc[b_s, "median_base_counts"], 1e-9)), 4),
            "T_fraction_a": round(float(sub.loc[a_s, "n_T_annotated"] / sub.loc[a_s, "n_cells"]), 6),
            "T_fraction_b": round(float(sub.loc[b_s, "n_T_annotated"] / sub.loc[b_s, "n_cells"]), 6),
            "cd3_ratio_a": float(sub.loc[a_s, "cd3_T_over_nonT"]),
            "cd3_ratio_b": float(sub.loc[b_s, "cd3_T_over_nonT"]),
            "frac_annotatedT_with_cd3_rna_a": float(sub.loc[a_s, "frac_annotatedT_with_cd3_rna"]),
            "frac_annotatedT_with_cd3_rna_b": float(sub.loc[b_s, "frac_annotatedT_with_cd3_rna"]),
            "median_cd3_T_a": float(st[(st.section == a_s) & st.subtype.isin(T_SUBTYPES)]["median_Mean.CD3"].median()),
            "median_cd3_T_b": float(st[(st.section == b_s) & st.subtype.isin(T_SUBTYPES)]["median_Mean.CD3"].median()),
        }

    # ---- verdict evidence
    fail = ps[ps.is_failing_section]
    ok = ps[~ps.is_failing_section]
    sub_pass = {st: {
        "n_sections_ratio_gt_1": int((ps[f"cd3_{st}_over_nonT"] > 1).sum()),
        "n_sections_evaluated": int(ps[f"cd3_{st}_over_nonT"].notna().sum()),
        "median_ratio": round(float(ps[f"cd3_{st}_over_nonT"].median()), 4),
    } for st in T_SUBTYPES}

    summary = {
        "task": "E1d", "seed": SEED, "source_h5ad": str(H5AD),
        "pre_stated_hypotheses": {
            "H-A": "genuine T-cell misannotation", "H-B": "CD3 channel background / size artefact",
            "H-C": "subtype-specific dim-CD3 subsets", "H-D": "slide/batch technical"},
        "n_cells": int(allc.shape[0]), "n_sections": int(ps.shape[0]),
        "failing_sections": FAILING,
        "H_A_rna_evidence": {
            "frac_annotatedT_with_cd3_rna_overall": round(float(
                (allc[allc.is_T].cd3_rna > 0).mean()), 4),
            "frac_annotatedT_with_cd3_rna_failing_sections": round(float(fail.frac_annotatedT_with_cd3_rna.mean()), 4),
            "frac_annotatedT_with_cd3_rna_passing_sections": round(float(ok.frac_annotatedT_with_cd3_rna.mean()), 4),
            "frac_nonT_with_cd3_rna_overall": round(float((allc[~allc.is_T].cd3_rna > 0).mean()), 4),
            "interpretation_rule": ("if annotated T cells retain high CD3 RNA detection in the failing "
                                    "sections, the transcriptomic label is NOT the problem (H-A rejected)"),
        },
        "H_B_background_evidence": {
            "spearman_cd3_vs_area_median": round(float(ps.spearman_cd3_vs_area.median()), 4),
            "spearman_cd3_vs_dapi_median": round(float(ps.spearman_cd3_vs_dapi.median()), 4),
            "spearman_cd3_vs_membrane_median": round(float(ps.spearman_cd3_vs_membrane.median()), 4),
            "nonT_subtypes_at_or_above_T_cd3_by_section": {
                r.section: r.nonT_subtypes_at_or_above_T_cd3 for r in ps.itertuples()},
        },
        "H_C_subtype_evidence": sub_pass,
        "H_D_slide_batch": {
            "paired_tumours": batch,
            "median_area_um2_a_arm": round(float(ps[ps.slide_arm == "a"].median_area_um2.median()), 3),
            "median_area_um2_b_arm": round(float(ps[ps.slide_arm == "b"].median_area_um2.median()), 3),
            "cd3_ratio_median_a_arm": round(float(ps[ps.slide_arm == "a"].cd3_T_over_nonT.median()), 4),
            "cd3_ratio_median_b_arm": round(float(ps[ps.slide_arm == "b"].cd3_T_over_nonT.median()), 4),
            "failing_sections_by_arm": ps.groupby("slide_arm").is_failing_section.sum().to_dict(),
        },
        "consensus_T_anchor_recount_65um": consensus,
        "per_section": ps.to_dict("records"),
        "notes": [
            "Mean.CD3 is a per-cell MEAN intensity and is mechanically depressed by larger segmented "
            "area; median_<channel>_x_area columns give the area-weighted total-signal proxy.",
            "Protein-positive threshold = section-wise median Mean.CD3 among Malignant cells "
            "(the natural CD3-negative background population). Declared, not tuned.",
            "STALE STRING NOT FIXED BY DESIGN: e1_pdac_full_13tumour_summary.json still carries the "
            "caveat 'per-cell areas unavailable in CosMx'. That text is obsolete -- E1c used real "
            "obs['Area']*0.18^2 areas. Left in place to keep e1_continuous_es_and_power.py untouched.",
        ],
    }
    (OUT / "e1d_pdac_protein_if_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")

    print(json.dumps({k: summary[k] for k in
                      ("H_A_rna_evidence", "H_C_subtype_evidence", "consensus_T_anchor_recount_65um")},
                     indent=2, default=str))
    print("\nH-D arms:", json.dumps(summary["H_D_slide_batch"], indent=2, default=str)[:1200])
    print("\nwrote:", (OUT / 'e1d_pdac_protein_if_by_section_subtype.csv').name,
          (OUT / 'e1d_pdac_protein_if_summary.json').name)


def recount_anchors(h5ad: Path, xwalk: dict, rng) -> dict:
    """How many 65 um interface anchors stay TESTABLE under stricter T-cell definitions?"""
    import anndata as ad_mod
    adata = ad_mod.read_h5ad(h5ad, backed="r")
    genes = list(adata.var_names)
    cd3_idx = [genes.index(g) for g in CD3_RNA if g in genes]
    out = {}
    for defn in ("annotated", "rna_confirmed", "consensus_rna_protein"):
        tot = {"anchors": 0, "testable": 0, "tumours_with_testable": set()}
        for sec in adata.obs["sample_id"].astype(str).unique():
            m = (adata.obs["sample_id"].astype(str) == sec).to_numpy()
            sub = adata[m]
            o = sub.obs
            typ = o["annotation_majortypes"].astype(str)
            xy = np.c_[o["CenterX_global_px"].to_numpy(float),
                       o["CenterY_global_px"].to_numpy(float)] * E.COSMX_UM_PER_PX
            area = o["Area"].to_numpy(float) * (E.COSMX_UM_PER_PX ** 2)
            M = sparse.csc_matrix(sub.to_memory().X)
            cd3_rna = np.asarray(M[:, cd3_idx].sum(axis=1)).ravel()
            cd3_p = o["Mean.CD3"].to_numpy(float)
            mal = typ.eq("Malignant").to_numpy()
            bg = float(np.median(cd3_p[mal])) if mal.any() else float(np.median(cd3_p))
            is_T = typ.isin(T_SUBTYPES).to_numpy()
            if defn == "rna_confirmed":
                is_T = is_T & (cd3_rna > 0)
            elif defn == "consensus_rna_protein":
                is_T = is_T & (cd3_rna > 0) & (cd3_p > bg)
            labels = pd.Series(np.where(typ.eq("Malignant"), "tumour",
                                        np.where(is_T, "tcell", "other")), index=o.index)
            tbl, _ = E.anchor_table(xy, labels, area, (65.0,),
                                    intratumoral=E.spatial_compartment(xy, labels))
            tbl = E.finalise(tbl, None)
            # S is unavailable here, so testability is the T-count + compartment rule only.
            elig = (tbl.n_T >= E.T_FLOOR) & ~tbl.no_compartment_support.astype(bool)
            tot["anchors"] += len(tbl)
            tot["testable"] += int(elig.sum())
            if elig.any():
                tot["tumours_with_testable"].add(xwalk.get(sec, sec))
        out[defn] = {"anchors": tot["anchors"], "testable_anchors": tot["testable"],
                     "testable_fraction": round(tot["testable"] / max(tot["anchors"], 1), 8),
                     "n_tumours_with_any_testable": len(tot["tumours_with_testable"]),
                     "tumours": sorted(tot["tumours_with_testable"])}
    adata.file.close()
    return out


if __name__ == "__main__":
    main()
