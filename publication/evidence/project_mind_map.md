# Project Mind Map — Spatial CCC Inference Audit

- **Generated:** 2026-12-25T23:00:39 at commit `a5f596ee297d`
- **Target Journal:** PLOS Computational Biology (Research Article)
- **Scope Fit:** This study fits as a rigorous methodological and analytical audit of spatial cell-cell communication (CCC) inference: establishing an exact matched non-spatial dyadic baseline (M_exact, E, Q), separating proximity from cell-type composition and tissue zonation, calibrating power and false-positive rates with semi-synthetic controls, quantifying segmentation spillover and same-type neighbour confounding, and documenting honest null and underpowered findings across breast Xenium and PDAC CosMx datasets.

## Core Research Goal
Determine how much of the inferred spatial cell–cell communication (CCC) signal in single-cell-resolution spatial transcriptomics (breast Xenium and PDAC CosMx) survives matched non-spatial dyadic baselines (M_exact, E, Q), spatially constrained block-permutation nulls, semi-synthetic power/false-positive calibration, segmentation spillover checks, and same-type neighbour prediction controls — with the tumour/patient as the unit of inference.

## Narrative Arc (Manuscript Backbone)
- **1. Problem** (`C01, C02`): Spatial L–R proximity scores conflate cell-type abundance, score form, tissue zonation, and segmentation spillover with signaling.
- **2. Exact Diagnostic (Breast Xenium)** (`C03, C04, C05, C06, C07`): Matched dyadic decomposition (M_exact, E, Q) strips score-form bias; regional zonation (12–60 µm) and count-only decoys explain apparent hits.
- **3. Tumour-Level Cohort Test (PDAC CosMx)** (`C08, C09, C10`): Edge and non-spatial scores are 13/13 BH-significant; proximity-specific Q is 0/13 at tumour level (weak shared positive shift: 10/13, Wilcoxon p=0.016).
- **4. Calibration & Alternative Explanations** (`C11, C12, C13`): Semi-synthetic calibration exposes zero power at low T-cell counts and 200 µm zonation false positives; macrophages carry 23% fibroblast marker spillover and same-type neighbours drive prediction.
- **5. Supplementary Underpowered Relay Check** (`C14`): No A→B→C relay met rule (0/44), power ≤ 0.04 — absence of support is not evidence of absence.

## Workstreams Mapped
- **Breast Xenium Diagnostic (2-FOV)** [OK] — *10x Xenium V1 Human Breast (7,163 cells, 280 genes, 6-NN)* (claims: C01, C02, C03, C04, C05, C06, C07)
- **PDAC CosMx v2 Tumour-Level Audit** [OK] — *Mendeley kx6b69n3cb v1 (13 tumours, 16 sections)* (claims: C08, C09)
- **PDAC v3 Constrained Nulls & Calibration** [OK] — *Mendeley PDAC-SMI + semi-synthetic planted effects* (claims: C10, C11)
- **Chain Extension (A→B→C Relay Test)** [OK] — *Mendeley PDAC-SMI (44 chain×program tests)* (claims: C14)
- **Model Development (Spillover & Neighbours)** [OK] — *Mendeley PDAC-SMI (tumour-grouped CV)* (claims: C12, C13)

## Eligible Main Claims (13)
- **C01** (descriptive, approval=PENDING): The breast Xenium diagnostic sample contains 7,163 cells, 280 genes and 42,978 directed 6-nearest-neighbour edges. *(n=1 sample, 2 FOVs; not applicable (counts))*
- **C02** (mathematical, approval=PENDING): With one dyadic compatibility function S(i,j)=u_i v_j over ordered distinct cell pairs, the edge-restricted mean E equals the non-spatial mean M_exact on the complete self-loop-free graph, so Q=E/M_exact differs from one only through the spatial restriction. Ignoring self-pair exclusion biases same-type baselines by at most 2.04% in this sample. *(n=not applicable; exact)*
- **C03** (empirical, approval=PENDING): Of 64 evaluated sender-receiver-ligand-receptor combinations in breast, 29 were significant after BH correction under the additive cell-type score, 22 under the matched non-spatial product, 10 under the spatial edge score, and 5 for local enrichment Q after holding cell type and 100 um tile fixed. *(n=1 sample; 64 axes; within-sample only; no between-patient inference)*
- **C04** (empirical, approval=PENDING): For CXCL12-CXCR4 from fibroblasts to immune cells, the matched non-spatial score already had z=67.37 and the edge score z=29.51, over 972 edges. Local enrichment was Q=1.288, but it was not distinguishable from regional expression once permutations were confined to 100 um tiles (z=1.25, BH q=0.584). *(n=1 sample; 972 edges; permutation null SD; no between-patient interval)*
- **C05** (empirical, approval=PENDING): The same axis was not enriched among cell pairs within 12 um (Q=1.015, 312 edges) but was at 12-30 um (Q=1.302) and 30-60 um (Q=1.285), a profile that does not single out direct contact. *(n=1 sample; no interval computed)*
- **C06** (simulation, approval=PENDING): Unadjusted exposure-response association accepted 100.0% of count-only decoys, the same rate as planted ligand effects (100.0%). Conditioning on sender count, density, library size and region, plus a raw-count check, reduced decoy acceptance to 3.3% while retaining 96.7% of full-strength and 56.7% of half-strength ligand effects; regional-field and carry-over decoys still passed at 13.3% and 13.3%. *(n=30 replicates per class; exact binomial 95% CI in artifact (30 replicates: wide))*
- **C07** (empirical, approval=PENDING): None of 8 focal breast axes reached supported status for a downstream receiver response (0 supported; 4 untestable because the panel lacks target genes). *(n=1 sample; 8 axes; minimum detectable effect per axis in artifact)*
- **C08** (empirical, approval=PENDING): In pancreatic cancer, CXCL12-CXCR4 from cancer-associated fibroblasts to T cells was significant after BH correction in 13 of 13 tumours for the edge score and 13 of 13 for the non-spatial product, but in 0 of 13 for proximity-specific enrichment Q (smallest q=0.285). *(n=13 tumours (16 sections); tumour is the unit of inference)*
- **C09** (empirical, approval=PENDING): The tumour-mean Q z-score was nevertheless positive in 10 of 13 tumours (median 0.43; one-sided Wilcoxon p=0.016), so the data are compatible with a weak shared shift that this audit cannot attribute to contact. *(n=13 tumours; no pre-registered primary test for this quantity)*
- **C10** (empirical, approval=PENDING): Across 16 sections the median observed Q was 1.32; the median null mean of Q was 1.07 under global, 1.01 under 200 um block and 1.06 under 50 um block permutation, and the number of BH-significant sections was 0, 1 and 2 respectively. *(n=16 sections, 13 tumours; null-dependent; no pre-registered primary null)*
- **C11** (simulation, approval=PENDING): In the two calibrated sections with few T cells, Q detected a planted two-fold contact effect in 0% and 0% of simulations. In the largest section it detected a 1.5-fold effect in 78% (global null) but also called a planted 200 um expression gradient of the same size positive in 56%. The 200 um block null held that error to 6% at the cost of 2% power at 1.5-fold and 49% at two-fold. *(n=100 simulations per setting; 3 sections; binomial Monte Carlo error (100 simulations); one gradient scale tested)*
- **C12** (empirical, approval=PENDING): Macrophages touching a fibroblast carried 23% (95% CI 17%-26%) of the fibroblast excess in fibroblast-marker transcripts, consistent with segmentation spillover. *(n=13 tumours; tumour bootstrap 95% CI)*
- **C13** (empirical, approval=PENDING): Neighbour features improved held-out prediction of a macrophage C1Q programme by 0.034 in R2 (95% CI 0.019 to 0.047), but features from other cell types contributed -0.005 (-0.010 to 0.0002); the gain came from same-type neighbours. *(n=13 tumours; tumour bootstrap 95% CI)*

## Supplementary Claims (1)
- **C14**: No tested three-cell-type relay met the pre-declared evidence rule under either annotation (0 of 44 combinations), and simulated power to detect one was at most 0.04. *(underpowered: absence of support is not evidence of absence)*

## DO NOT CITE / EXCLUDED (4)
- **C15** [PRELIMINARY]: On the fibroblast CXCL12 to macrophage C1Q axis, the precision-weighted v4 score detected a moderate planted ligand effect in 51.4% versus 47.7% for v3 (differe
- **C16** [VERIFIED]: A hypoxia signature had stage-adjusted HR 1.35 (95% CI 0.99-1.82; pre-registered one-sided p=0.027, two-sided p=0.054) in GSE57495.
- **C17** [NOT_REPRODUCIBLE]: WITHDRAWN: the pooled hypoxia survival result in FINDINGS.md counts the same tumours twice (GSE28735 is contained in GSE62452) and must not be cited.
- **C18** [NOT_REPRODUCIBLE]: WITHDRAWN: verdicts from the v0.1.0 ccc_audit package (including SUPPORTED calls for FN1-CD44 and SPP1-CD44) used a neighbour graph that drops each cell's neare

## Manuscript Figures (5)
- **Fig1** (`results/figures/matched_ccc_null_decomposition.png`): Matched decomposition of ligand-receptor scores in the breast diagnostic sample. A: z-scores under global label permutation for the additive cell-type score C, the matched non-spatial product M and the spatial edge score E. B: z-scores of local enrichment Q=E/M under global, within-type and within-type-within-tile permutation. n is the number of directed edges. One sample.
- **Fig2** (`figures/pdac/phaseD/phaseD2_tumour_level_headline.png`): CXCL12-CXCR4 from cancer-associated fibroblasts to T cells across 13 pancreatic tumours. Tumour-mean z-scores of the edge score E, the non-spatial product M and local enrichment Q under five T-cell annotations. Large outlined symbols are significant after BH correction across tumours.
- **Fig3** (`figures/pdac/v3_phase1/phase1_Qz_vs_null.png`): Local enrichment Q under spatially constrained nulls in pancreatic cancer. Left: section and tumour-mean z-scores for CXCL12-CXCR4. Middle: tumour-level summaries by annotation. Right: fraction of all sender-receiver rows with p<0.05 for seven non-background axes.
- **Fig4** (`figures/pdac/v3_phase2/phase2_calibration.png`): Calibration on real tissue geometry with planted effects, pooled over three sections. Top: detection of a planted contact effect. Bottom: false-positive rate when only a regional expression gradient is planted. Columns are the scores C, M, E and Q; colours are null models. Pooled rates average two sections with too few T cells for any detection and one large section.
- **Fig5** (`model_dev/results/figures/v2_fig1_spillover.png`): Segmentation spillover between fibroblasts and macrophages in 13 pancreatic tumours. A: contribution of fibroblast expression to held-out prediction by distance. B: fibroblast-marker transcripts in macrophages by distance to the nearest fibroblast. C: control analyses. D: target-gene levels in fibroblasts and macrophages. Error bars are 95% tumour-bootstrap intervals.

## Internal Critique Guardrails

## Out-of-Scope Traps
- Unvalidated clinical, prognostic, or survival claims (e.g., withdrawn overlapping-cohort hypoxia result)
- Unsubstantiated claims of outperforming published CCC tools without a harmonized benchmark
- Causal or mechanistic signaling claims inferred solely from spatial mRNA proximity
- Foundation-model superiority claims without verified, anisotropy-controlled evidence
