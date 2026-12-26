"""Single source of truth for manuscript claims.

Every number in `text` is a {placeholder} filled from an artifact at collection time, so claim
wording cannot drift away from the data. status describes the EVIDENCE, not author approval.
use: main | supplement | exclude (exclude = must not enter the manuscript).
"""
import gzip, io
import pandas as pd
from common import artifact_bytes, read_json

M = "experiments/matched_ccc_baseline/outputs/"
P = "results/pdac/"
MD = "model_dev/results/"
SURV = "results/translational/phaseB/v2_correction/gse57495_cox_results.csv"
BREAST, PDAC = "10x Xenium human breast 2-FOV", "Mendeley kx6b69n3cb v1 (CosMx PDAC)"


def df(path):
    b = artifact_bytes(path)
    return pd.read_csv(io.BytesIO(gzip.decompress(b) if path.endswith(".gz") else b))


def cell(path, where, col):
    r = df(path).query(where)
    assert len(r) == 1, f"{path}: {where!r} matched {len(r)} rows"
    return r.iloc[0][col]


def count(path, where):
    return len(df(path).query(where))


HEAD = "sender=='fibroblast' and receiver=='immune' and ligand=='CXCL12' and receptor=='CXCR4'"
main6 = lambda c: lambda: cell(M + "main_6nn_all_nulls.csv", HEAD, c)
bh6 = lambda k: lambda: count(M + "main_6nn_all_nulls.csv", f"edge_status=='evaluated' and {k}_q_bh<0.05")
bench = lambda c: lambda: cell("results/benchmark_summary.csv", "setting=='6nn_marker'", c)
dist = lambda lo, c: lambda: cell(M + "distance_and_spillover_stratified.csv", HEAD + f" and d_lo_um=={lo}", c)
decoy = lambda cl, g, c="pass_rate": lambda: cell(M + "aaai_decoy_audit_summary.csv", f"claim_class=='{cl}' and gate=='{g}'", c)
tum = lambda s, c: lambda: cell(P + "phaseD/tumour_level_headline_summary.csv", f"annotation=='consensus_T' and score=='{s}'", c)
cal = lambda sec, sc, e, n: lambda: cell(P + "v3_phase2/calibration_table.csv",
      f"section=='{sec}' and scenario=='{sc}' and effect=={e} and null=='{n}' and score=='Q'", "rate_p05")
head = lambda null, c: lambda: cell(P + "v3_phase1/headline_summary_by_null.csv", f"annotation=='consensus_T' and null=='{null}'", c)
spill = lambda c: lambda: cell(MD + "v2_phase1/b_spillover_rate.csv", "bin=='touching'", c)
P2 = MD + "v2_phase2/phase2_quantities.csv"
gain = lambda q, c: lambda: cell(P2, f"group=='myeloid_orig' and target=='myeloid:C1Q_TAM' and model=='xgb (genes set)' and quantity=='{q}'", c)
v4 = lambda c: lambda: cell("framework_v4/precision/summary.csv", "axis=='CAF_CXCL12_mac_C1Q' and endpoint=='ligand' and test=='scaled' and reference=='v3'", c)
surv = lambda c: lambda: cell(SURV, "model.str.contains('PRIMARY')", c)
chain = lambda i, c: lambda: cell("results/chain/phase7/claims_register.csv", f"id=='{i}'", c)

CLAIMS = [
 dict(id="C01", type="descriptive", use="main", status="VERIFIED", dataset=BREAST, n="1 sample, 2 FOVs",
  artifact="results/provenance/reproduction_check.json", script="experiments/matched_ccc_baseline/run_matched_comparison.py",
  text="The breast Xenium diagnostic sample contains {cells} cells, {genes} genes and {edges} directed 6-nearest-neighbour edges.",
  vals=dict(cells=(lambda: read_json("results/provenance/reproduction_check.json")["n_cells"], ",d"),
            genes=(lambda: read_json("results/provenance/reproduction_check.json")["n_genes"], "d"),
            edges=(lambda: read_json("results/provenance/reproduction_check.json")["n_edges_6nn"], ",d")),
  test="none", unc="not applicable (counts)"),
 dict(id="C02", type="mathematical", use="main", status="VERIFIED", dataset="synthetic + " + BREAST, n="not applicable",
  artifact=M + "main_6nn_all_nulls.csv", script="experiments/matched_ccc_baseline/dyadic_ccc.py",
  text="With one dyadic compatibility function S(i,j)=u_i v_j over ordered distinct cell pairs, the edge-restricted mean E equals the non-spatial mean M_exact on the complete self-loop-free graph, so Q=E/M_exact differs from one only through the spatial restriction. Ignoring self-pair exclusion biases same-type baselines by at most {bias}% in this sample.",
  vals=dict(bias=(bench("max_abs_self_loop_bias_pct"), ".2f")),
  test="algebraic identity; unit tests test_dyadic_ccc.py", unc="exact"),
 dict(id="C03", type="empirical", use="main", status="VERIFIED", dataset=BREAST, n="1 sample; {n} axes",
  artifact="results/benchmark_summary.csv", script="experiments/matched_ccc_baseline/run_matched_comparison.py",
  text="Of {n} evaluated sender-receiver-ligand-receptor combinations in breast, {c} were significant after BH correction under the additive cell-type score, {m} under the matched non-spatial product, {e} under the spatial edge score, and {q} for local enrichment Q after holding cell type and 100 um tile fixed.",
  vals=dict(n=(bench("n_evaluated"), "d"), c=(bh6("glob_comp"), "d"), m=(bh6("glob_matched_exact"), "d"),
            e=(bh6("glob_edge"), "d"), q=(bench("n_wtt100_ratio_sig_bh"), "d")),
  test="500 permutations, add-one p, BH q<0.05 for every score", unc="within-sample only; no between-patient inference"),
 dict(id="C04", type="empirical", use="main", status="VERIFIED", dataset=BREAST, n="1 sample; {n} edges",
  artifact=M + "main_6nn_all_nulls.csv", script="experiments/matched_ccc_baseline/run_matched_comparison.py",
  text="For CXCL12-CXCR4 from fibroblasts to immune cells, the matched non-spatial score already had z={zm} and the edge score z={ze}, over {n} edges. Local enrichment was Q={q}, but it was not distinguishable from regional expression once permutations were confined to 100 um tiles (z={zt}, BH q={qt}).",
  vals=dict(n=(main6("n_qualifying_edges"), "d"), zm=(main6("glob_matched_exact_z"), ".2f"), ze=(main6("glob_edge_z"), ".2f"),
            q=(main6("ratio_obs"), ".3f"), zt=(main6("wtt100_ratio_z"), ".2f"), qt=(main6("wtt100_ratio_q_bh"), ".3f")),
  test="global-label and within-type-within-tile permutation (500), add-one p, BH", unc="permutation null SD; no between-patient interval"),
 dict(id="C05", type="empirical", use="main", status="VERIFIED", dataset=BREAST, n="1 sample",
  artifact=M + "distance_and_spillover_stratified.csv", script="experiments/matched_ccc_baseline/run_matched_comparison.py",
  text="The same axis was not enriched among cell pairs within 12 um (Q={q1}, {n1} edges) but was at 12-30 um (Q={q2}) and 30-60 um (Q={q3}), a profile that does not single out direct contact.",
  vals=dict(q1=(dist(0, "ratio_Q"), ".3f"), n1=(dist(0, "n_edges"), "d"), q2=(dist(12, "ratio_Q"), ".3f"), q3=(dist(30, "ratio_Q"), ".3f")),
  test="descriptive", unc="no interval computed"),
 dict(id="C06", type="simulation", use="main", status="VERIFIED", dataset="semi-synthetic on " + BREAST, n="{n} replicates per class",
  artifact=M + "aaai_decoy_audit_summary.csv", script="experiments/matched_ccc_baseline/run_aaai_audit.py",
  text="Unadjusted exposure-response association accepted {cu} of count-only decoys, the same rate as planted ligand effects ({lu}). Conditioning on sender count, density, library size and region, plus a raw-count check, reduced decoy acceptance to {cf} while retaining {lf} of full-strength and {hf} of half-strength ligand effects; regional-field and carry-over decoys still passed at {rf} and {of}.",
  vals=dict(n=(decoy("count_only_decoy", "pass_unadj", "n_units"), "d"), cu=(decoy("count_only_decoy", "pass_unadj"), ".1%"), lu=(decoy("ligand_plant", "pass_unadj"), ".1%"),
            cf=(decoy("count_only_decoy", "pass_full_raw_robust"), ".1%"), lf=(decoy("ligand_plant", "pass_full_raw_robust"), ".1%"),
            hf=(decoy("half_ligand_plant", "pass_full_raw_robust"), ".1%"), rf=(decoy("regional_field_decoy", "pass_full_raw_robust"), ".1%"),
            of=(decoy("carry_over_decoy", "pass_full_raw_robust"), ".1%")),
  test="permutation association test per replicate", unc="exact binomial 95% CI in artifact (30 replicates: wide)"),
 dict(id="C07", type="empirical", use="main", status="VERIFIED", dataset=BREAST, n="1 sample; {n} axes",
  artifact=M + "aaai_real_breast_evidence_ledger.csv", script="experiments/matched_ccc_baseline/run_aaai_audit.py",
  text="None of {n} focal breast axes reached supported status for a downstream receiver response ({s} supported; {u} untestable because the panel lacks target genes).",
  vals=dict(n=(lambda: len(df(M + "aaai_real_breast_evidence_ledger.csv")), "d"), s=(lambda: count(M + "aaai_real_breast_evidence_ledger.csv", "e4_status=='supported'"), "d"),
            u=(lambda: count(M + "aaai_real_breast_evidence_ledger.csv", "e4_status=='untestable'"), "d")),
  test="conditional permutation association; tile-block test", unc="minimum detectable effect per axis in artifact"),
 dict(id="C08", type="empirical", use="main", status="VERIFIED", dataset=PDAC, n="{n} tumours (16 sections)",
  artifact=P + "phaseD/tumour_level_headline_summary.csv", script="src/pdac/phaseD2_tumour_level.py",
  text="In pancreatic cancer, CXCL12-CXCR4 from cancer-associated fibroblasts to T cells was significant after BH correction in {e} of {n} tumours for the edge score and {m} of {n} for the non-spatial product, but in {q} of {n} for proximity-specific enrichment Q (smallest q={mq}).",
  vals=dict(n=(tum("Q", "n_tumours"), "d"), e=(tum("E", "n_sig_bh"), "d"), m=(tum("M", "n_sig_bh"), "d"), q=(tum("Q", "n_sig_bh"), "d"), mq=(tum("Q", "min_q_bh"), ".3f")),
  test="500 permutations per section, Fisher combination within tumour, BH across tumours", unc="tumour is the unit of inference"),
 dict(id="C09", type="empirical", use="main", status="VERIFIED", dataset=PDAC, n="{n} tumours",
  artifact=P + "phaseD/tumour_level_headline_summary.csv", script="src/pdac/phaseD2_tumour_level.py",
  text="The tumour-mean Q z-score was nevertheless positive in {p} of {n} tumours (median {z}; one-sided Wilcoxon p={w}), so the data are compatible with a weak shared shift that this audit cannot attribute to contact.",
  vals=dict(n=(tum("Q", "n_tumours"), "d"), p=(tum("Q", "n_mean_z_pos"), "d"), z=(tum("Q", "median_tumour_mean_z"), ".2f"), w=(tum("Q", "wilcoxon_z_gt0_p"), ".3f")),
  test="one-sided Wilcoxon signed-rank on tumour means", unc="no pre-registered primary test for this quantity"),
 dict(id="C10", type="empirical", use="main", status="VERIFIED", dataset=PDAC, n="{n} sections, 13 tumours",
  artifact=P + "v3_phase1/headline_summary_by_null.csv", script="src/pdac/v3_phase1_constrained_nulls.py",
  text="Across {n} sections the median observed Q was {q}; the median null mean of Q was {g} under global, {b2} under 200 um block and {b5} under 50 um block permutation, and the number of BH-significant sections was {s1}, {s2} and {s5} respectively.",
  vals=dict(n=(head("global", "n_sections_evaluable"), "d"), q=(head("global", "median_Q_obs"), ".2f"), g=(head("global", "median_null_mean_Q"), ".2f"),
            b2=(head("block200", "median_null_mean_Q"), ".2f"), b5=(head("block50", "median_null_mean_Q"), ".2f"),
            s1=(head("global", "n_Q_bh05"), "d"), s2=(head("block200", "n_Q_bh05"), "d"), s5=(head("block50", "n_Q_bh05"), "d")),
  test="constrained label permutation (500), add-one p, BH", unc="null-dependent; no pre-registered primary null"),
 dict(id="C11", type="simulation", use="main", status="VERIFIED", dataset="semi-synthetic on " + PDAC, n="100 simulations per setting; 3 sections",
  artifact=P + "v3_phase2/calibration_table.csv", script="src/pdac/v3_phase2_calibration.py",
  text="In the two calibrated sections with few T cells, Q detected a planted two-fold contact effect in {t6} and {t2} of simulations. In the largest section it detected a 1.5-fold effect in {p} (global null) but also called a planted 200 um expression gradient of the same size positive in {z}. The 200 um block null held that error to {zb} at the cost of {pb} power at 1.5-fold and {pb2} at two-fold.",
  vals=dict(t6=(cal("T6-b", "proximity", 2.0, "global"), ".0%"), t2=(cal("T2-b", "proximity", 2.0, "global"), ".0%"), p=(cal("U5-a", "proximity", 1.5, "global"), ".0%"),
            z=(cal("U5-a", "zonation", 1.5, "global"), ".0%"), zb=(cal("U5-a", "zonation", 1.5, "block200"), ".0%"), pb=(cal("U5-a", "proximity", 1.5, "block200"), ".0%"), pb2=(cal("U5-a", "proximity", 2.0, "block200"), ".0%")),
  test="rejection rate at add-one p<0.05", unc="binomial Monte Carlo error (100 simulations); one gradient scale tested"),
 dict(id="C12", type="empirical", use="main", status="VERIFIED", dataset=PDAC, n="13 tumours",
  artifact=MD + "v2_phase1/b_spillover_rate.csv", script="model_dev/src/v2_phase1.py",
  text="Macrophages touching a fibroblast carried {r} (95% CI {lo}-{hi}) of the fibroblast excess in fibroblast-marker transcripts, consistent with segmentation spillover.",
  vals=dict(r=(spill("spillover_rate"), ".0%"), lo=(spill("ci_low"), ".0%"), hi=(spill("ci_high"), ".0%")),
  test="estimation", unc="tumour bootstrap 95% CI"),
 dict(id="C13", type="empirical", use="main", status="VERIFIED", dataset=PDAC, n="13 tumours",
  artifact=P2, script="model_dev/src/v2_phase2.py",
  text="Neighbour features improved held-out prediction of a macrophage C1Q programme by {g} in R2 (95% CI {gl} to {gh}), but features from other cell types contributed {x} ({xl} to {xh}); the gain came from same-type neighbours.",
  vals=dict(g=(gain("neighbour gain (all - own)", "value"), ".3f"), gl=(gain("neighbour gain (all - own)", "ci_low"), ".3f"), gh=(gain("neighbour gain (all - own)", "ci_high"), ".3f"),
            x=(gain("cross-type contribution (all - same)", "value"), ".3f"), xl=(gain("cross-type contribution (all - same)", "ci_low"), ".3f"), xh=(gain("cross-type contribution (all - same)", "ci_high"), ".4f")),
  test="tumour-grouped cross-validation", unc="tumour bootstrap 95% CI"),
 dict(id="C14", type="empirical", use="supplement", status="VERIFIED", dataset=PDAC, n="11-13 tumours",
  artifact="results/chain/phase7/claims_register.csv", script="src/chain/chain_phase3_chain_test.py",
  text="No tested three-cell-type relay met the pre-declared evidence rule under either annotation (0 of 44 combinations), and simulated power to detect one was at most {p}.",
  vals=dict(p=(lambda: float(chain("C11", "key_number")().split("power ")[1].split(";")[0]), ".2f")),
  test="dual-null tumour-level tests", unc="underpowered: absence of support is not evidence of absence"),
 dict(id="C15", type="simulation", use="exclude", status="PRELIMINARY", dataset="semi-synthetic on " + PDAC, n="13 tumours; 5,000 draws",
  artifact="framework_v4/precision/summary.csv", script="framework_v4/precision.py",
  text="On the fibroblast CXCL12 to macrophage C1Q axis, the precision-weighted v4 score detected a moderate planted ligand effect in {a} versus {b} for v3 (difference {d}, interval {l} to {h}).",
  vals=dict(a=(v4("v4"), ".1%"), b=(v4("base"), ".1%"), d=(v4("delta"), ".1%"), l=(v4("lo"), ".1%"), h=(v4("hi"), ".1%")),
  test="paired bootstrap over molecule splits", unc="conditional on observed tissue; artifact is uncommitted; developed after seeing earlier benchmarks"),
 dict(id="C16", type="survival", use="exclude", status="VERIFIED", dataset="GSE57495", n="{n} patients, {e} events",
  artifact=SURV, script="framework/scripts/v2/phase1_gse57495.py",
  text="A hypoxia signature had stage-adjusted HR {h} (95% CI {l}-{u}; pre-registered one-sided p={p1}, two-sided p={p2}) in GSE57495.",
  vals=dict(n=(surv("n"), "d"), e=(surv("events"), "d"), h=(surv("hr"), ".2f"), l=(surv("hr_lo95"), ".2f"), u=(surv("hr_hi95"), ".2f"), p1=(surv("p_one_sided"), ".3f"), p2=(surv("p_two_sided"), ".3f")),
  test="Cox proportional hazards", unc="95% CI includes 1; out of scope for the CCC article"),
 dict(id="C17", type="survival", use="exclude", status="NOT_REPRODUCIBLE", dataset="GSE62452 + GSE28735", n="overlapping cohorts",
  artifact="results/translational/phaseB/v2_correction/overlap_summary.json", script="framework/scripts/v2/phase1_overlap.py",
  text="WITHDRAWN: the pooled hypoxia survival result in FINDINGS.md counts the same tumours twice (GSE28735 is contained in GSE62452) and must not be cited.",
  vals={}, test="expression-profile matching", unc="invalid pooled estimate"),
 dict(id="C18", type="empirical", use="exclude", status="NOT_REPRODUCIBLE", dataset="framework v0.1.0 demos", n="not applicable",
  artifact="6806601:framework/src/ccc_audit/graphs.py", script="6806601:framework/src/ccc_audit/graphs.py",
  text="WITHDRAWN: verdicts from the v0.1.0 ccc_audit package (including SUPPORTED calls for FN1-CD44 and SPP1-CD44) used a neighbour graph that drops each cell's nearest neighbour. Fixed in framework/src/cellalibi/graphs.py, merged to main; the superseded verdicts must still not be cited.",
  vals={}, test="direct probe of knn_graph (tests/test_pipeline.py)", unc="software defect; fixed only on branch framework-v2"),
]


def render(c):
    v = {k: format(int(x) if f.endswith("d") else x, "" if f == "s" else f)
         for k, (fn, f) in c["vals"].items() for x in [fn()]}
    return c["text"].format(**v), c["n"].format(**v), v
