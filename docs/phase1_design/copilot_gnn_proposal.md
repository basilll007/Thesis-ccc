# T3 — Spatial graph and deep-learning proposal

**Status:** Phase 1 design only. No training, GPU allocation, Colab session, or raw-data access was performed.

**Assignment:** Run `run_118e4d098523`; Task `task_fc0c88567e00`; coordinator Antigravity (`term_be582ddc-4eb8-4319-88cb-b5882ffaf7f8`). No Dispatch is currently assigned (`dispatch-show` returned `null`). This is the sole output file for this task.

## Executive recommendation

The research question should be whether **spatial relationships improve patient-held-out prediction after expression, cell composition, technical covariates, model capacity, and tissue context are controlled**. A graph edge is a spatial measurement, not evidence of a ligand-receptor event.

The repository does not currently contain a `data/` directory. There is no local Xenium matrix, segmentation geometry, validated coordinate unit, independent immune-exclusion label, or Xenium patient split. The documented breast Xenium bundle has two FOVs from one patient; the FOVs are not independent replicates. The only verified multi-patient spatial development cohort is PDAC-SMI CosMx: 16 sections from 13 tumours, with a five-fold split for its original node-level modeling task. The shared v0.1 protocol confirms that no Xenium partition has been issued and that the PDAC folds cannot be reused for a new benchmark. Neither existing cohort currently qualifies for the proposed independent patient-level anchor benchmark.

Consequently, **deep learning is not justified for confirmatory Xenium claims now**. If the data and independent evidence labels become eligible, the minimum sufficient experiment is one small, one-hop, distance-aware GraphSAGE model on patient-separated graphs. The primary phenotype benchmark should classify independently supported infiltration at frozen spatial anchors; aggregate graph predictions to those same anchor IDs and supports used by logistic/Elastic Net/XGBoost. Node-level molecular-signature regression is a separate exploratory benchmark, not a substitute endpoint. Do not proceed to attention, heterogeneous, transformer, or self-supervised models unless the simple model demonstrates stable, practically meaningful improvement over the strongest tabular baseline on held-out patients.

Prior results argue against assuming such an improvement: on the PDAC CosMx primary C1Q_TAM program, GraphSAGE gained only `+0.0025 R²` over XGBoost (95% tumour CI `[-0.013, 0.015]`); on the external GSE310352 benchmark its gain was about `+0.014`, versus about `+0.072` for XGBoost. The latter benchmark has six analysis units whose independence as patients is unverified. These results do not establish a Xenium result, but they make a more complex GNN a poor default.

## 1. Scientific question and additional knowledge

**Question:** Does learning from cellular spatial relationships improve generalization to unseen patients beyond models with equivalent non-spatial expression, cell-type, local-composition, technical, and tissue-context features?

This is a predictive comparison, not a causal test of communication. A spatial model could add evidence that:

- a receiver's independently defined molecular state is predictable from the *arrangement* of nearby cells after controlling for what those cells express and which types are present;
- particular spatial scales or edge classes carry reproducible predictive information across patients;
- explicit graph propagation is useful beyond an MLP or permutation-invariant DeepSets model given the same neighbor set and features.

The models answer different questions. Elastic Net/XGBoost estimate a strong tabular association; an MLP tests whether extra nonlinear capacity alone helps; DeepSets tests whether a neighborhood *set* helps without using its graph topology; GraphSAGE tests whether topology-aware aggregation adds predictive value. GAT can learn data-dependent neighbor weights, but those weights are not a mechanism. None of these models can turn transcript prediction into proof of cell-cell signaling.

No independently validated immune-exclusion, infiltration, or suppression label is available in this checkout. Do not fabricate one or define it from the same expression features being supplied to the model. The shared protocol's candidate positive class is “infiltrated with evidence”; it requires independently supported, adjudicated anchor labels and is not currently available. Expression-derived cell-type calls still leave a declared source of circularity. Until an independent label exists, a disjoint, prespecified molecular signature is at most a **cell-state prediction** target in a separate node-regression benchmark, not an immune-exclusion or functional-communication label.

## 2. Graph construction and minimum sufficient architecture

### Graph representation

Build a separate graph for each **patient × section × connected tissue component**. Validate patient, section/FOV, coordinate transform, coordinate units, and segmentation provenance before calculating distances. The current pipeline reads `x_centroid`/`y_centroid` from `cells.csv` and applies a generic 6-NN graph (`src/pipeline.py`), but that code alone does not verify physical units or segmentation validity. No raw Xenium geometry is present to perform that verification now.

| Representation | Appropriate interpretation | Main risk | Proposed use |
|---|---|---|---|
| Boundary-contact graph | Segmented cells physically touch; most appropriate for membrane-contact hypotheses | Polygon errors, segmentation bleed, and missing/invalid boundaries | Preferred contact graph only after polygon QC |
| Capped centroid kNN / filtered Delaunay | Local geometric adjacency when boundary polygons are unavailable | kNN can bridge empty gaps; Delaunay can cross holes and tissue fragments | Sensitivity/contact proxy; cap edge length and require a shared tissue component |
| Radius graph | Proximity at a stated physical scale | A large radius is not contact and can cross gaps or mix zones | Main distance-sensitivity axis |
| Multi-scale graph | Separates local contact-like from broader niche context | More degrees of freedom and repeated testing | Predeclare each scale; do not select the best radius post hoc |
| Heterogeneous/type graph | Separates physical relations by cell class or edge class | Labels can be expression-derived, circular, or uncertain | Later extension only with validated annotations and adequate patient replication |
| Directed ligand-receptor candidate graph | Encodes candidate ligand-to-receptor compatibility | Can be mistaken for proven signaling; target genes can leak | Not part of the primary spatial graph; optional, strictly labeled prior/compatibility layer |

Use **65 µm as a prespecified mesoscale candidate, not as a contact radius**. At an approximate 8–15 µm cell diameter it spans roughly 4–8 cell diameters; its disk covers about 13,273 µm², with the number of cells depending on local density and tissue geometry. The physical meaning therefore differs by mechanism. For contact-dependent pairs (for example, membrane ligand/receptor hypotheses), start from boundary contact or a Delaunay/kNN proxy capped around 15–20 µm centroid distance, with that threshold checked against observed cell size and segmentation. For short-range matrix-bound signals, 20–50 µm may be plausible; for chemokine gradients such as CXCL12, a broader range including 65–150 µm is biologically testable but not proof of direct contact. These are hypotheses to bracket, not fixed Xenium measurements.

Predeclare and report the complete sensitivity curve: boundary contact/filtered Delaunay plus radius graphs at 20, 40, 65, 100, and 150 µm. Include 30 µm to connect to the existing PDAC analysis. Report cell-degree distributions, isolated-node fraction, component sizes, and distance distributions at each scale. A result present only at one radius is scale-sensitive, not a robust discovery. Include a 6-NN comparison as a density-adaptive alternative, but cap implausibly long edges and report the cap.

Do not connect across patients, sections/FOVs, disconnected tissue islands, segmentation-invalid cells, or empty tissue gaps. Use tissue masks/components and, where available, cell boundaries; reject edges crossing a masked gap or exceeding the prespecified component/length rule. Store coordinates in verified micrometres plus original units, transform, source field, and QC status. Drop self-loops from biological adjacency. Keep geometric adjacency undirected; store ligand-to-receptor direction separately as a candidate molecular relation, never as a confirmed edge.

Physical edge attributes may include centroid distance, boundary-contact flag or boundary gap (when available), edge class, and a fixed distance kernel. Relative orientation is optional only if a biologically meaningful local tissue frame exists; absolute slide x/y orientation is not a transferable biological feature. Edge weights must not be tuned against held-out labels.

### Node/features and target contract

Each node needs stable `cell_id`, `patient_id`, `section_id`, `fov_id`, `tissue_component_id`, coordinate values/units, segmentation/QC flags, and label provenance. Use patient/section identifiers for partitioning and provenance, **not as model predictors**. Maintain immutable target and predictor views. Remove target genes, probes, aliases, and derived proxies before any predictor-side expression QC, library-total calculation, normalization, variable-gene selection, annotation/clustering, mask generation, embedding, or graph construction; rebuild derived objects or reject them if target information may already be embedded. Candidate node features are training-fold-normalized expression excluding every target-defining gene; independently assigned cell type; validated morphology (area, perimeter, eccentricity); and technical QC (counts, detected genes, segmentation confidence). Technical variables, type labels, morphology, and target-signature genes each need explicit include/remove ablations.

If a continuous molecular signature is used as an exploratory outcome, all signature genes and any derived score must be excluded from the target cell's inputs, neighbor inputs, pretraining targets used in the evaluated setting, and feature selection. The outcome must be predeclared and based on an independently specified gene set; do not call its prediction immune exclusion or functional communication. Any expression-derived cell annotation is a potential leakage/confounding route and requires a type-label ablation or independent labels.

### Anchor and split contract

For the primary phenotype task, predictions are made on a frozen registry of eligible spatial anchors, not on arbitrary cells or model-created patches. Each anchor is keyed by `anchor_id` and binds patient/section, mask version, centre in verified micrometres, radius, compartment areas, member-cell IDs, target version, eligibility, independent evidence, and a support hash. Graph predictions must be aggregated to exactly the same anchors and support policy as the tabular models. Freeze the aggregation rule before fitting. Node-level regression remains a distinct benchmark. Do not use the existing 2,822 molecularly selected PCST nodes as phenotype anchors; define the candidate anchor universe independently and retain every candidate with its eligibility reason.

Use `docs/ml_baseline_02/CROSS_VALIDATION_PROTOCOL.md` v0.1 and `DATA_CONTRACT.md` as the shared contract: verify canonical patient and related-section groups; lock any external cohort; create no local replacement split; hash ordered anchor IDs, role, membership, target, support, and folds. The proposed classifier split is shuffled `StratifiedGroupKFold` (seed 42), up to five outer and three inner folds, reducing folds until both classes occur on both sides. If valid grouped inner/outer folds cannot be formed, freeze settings externally or stop. If only a single specimen is available for feasibility work, use contiguous held-out blocks whose train/test sides are eroded by the maximum effective support `R`; require centre separation greater than `2R` plus a training-estimated residual-dependence gap, remove crossing edges, and stop if no usable blocks remain. Such blocks support no patient inference or patient confidence interval. Fit preprocessing and feature selection only inside outer-training patients. Every model must produce exactly one outer prediction for each eligible anchor; missing predictions are failures, not silently dropped rows.

### Architecture comparison and ranking

| Rank | Candidate | What it can establish beyond simpler methods | Decision |
|---:|---|---|---|
| 1 | Elastic Net / XGBoost with own-cell, technical, composition, and fixed neighbor-aggregate blocks | Strong interpretable/nonlinear tabular reference; determines whether added neighborhood features help without learned propagation | Required baseline; keep as the stopping comparator |
| 2 | Small MLP on the same non-graph feature blocks | Whether neural capacity/nonlinearity alone explains any gain | Required capacity control; regularize heavily |
| 3 | DeepSets on the identical sampled neighbor set and features | Whether an unordered neighbor set helps without explicit topology | Required spatial-feature control; pool by type/edge class |
| 4 | One-hop, residual GraphSAGE mean aggregation with fixed distance attributes | Whether local topology-aware message passing adds stable predictive value on unseen patients | Minimum sufficient GNN; only candidate for Phase 1 |
| 5 | GCN / simplified graph convolution | Whether fixed normalized smoothing of local features is sufficient | Optional comparator if the minimum model passes; watch oversmoothing |
| 6 | GAT | Whether learned neighbor weighting helps beyond mean aggregation | Defer; greater flexibility, attention is not explanation or mechanism |
| 7 | GIN, relational/heterogeneous GNN | Whether higher-capacity multirelation aggregation helps | Defer; requires reliable edge types and more independent patients |
| 8 | Graph transformer / self-supervised graph pretraining | Long-range context or transferable embeddings | Reject for this phase; high capacity, unclear independent-patient benefit, and held-out access risks |

Implement the minimum model as a single residual GraphSAGE-style layer: project the target cell's allowed covariates and the mean (or fixed distance-weighted mean) of its allowed neighbors, concatenate/add the self term, and use a small 32–64 hidden-unit head with dropout and weight decay. Use one spatial relation at a time. Do not include a second hop by default; it multiplies neighbor overlap, complicates leakage auditing, and risks oversmoothing. If the existing 2-hop graph implementation is considered, retain its seed-exclusion invariant and compare against the simpler one-hop model rather than assuming complexity is beneficial.

PyTorch Geometric may implement sparse message passing once a pinned environment is approved. It is not installed in the current local environment; no dependency was installed for this proposal. A sparse PyTorch implementation is also feasible, but the implementation choice must be fixed and tested before training.

## 3. Assumptions and risks

- **Locality/homophily:** neighboring cells may share state because of real niches, common tissue zones, or spatial autocorrelation. Message passing can exploit all three; spatial association alone does not identify signaling.
- **Scale/mechanism:** contact edges and secreted-factor proximity are distinct hypotheses. Pooling them into one undifferentiated edge type would make mechanism claims invalid.
- **Spillover:** segmentation bleed can make touching cells appear molecularly coupled. The PDAC CosMx v2 analysis estimated +23% [17%, 26%] excess CAF-marker RNA in macrophages touching CAFs. That is a platform/cohort-specific warning, not a measured Xenium correction. Every contact-scale test needs marker/segmentation sensitivity analysis.
- **Zonation:** broad spatial structure can predict both cell states and labels without local communication. The repository's PDAC spatial-null work warns that zonation can defeat naive spatial nulls. Preserve tissue/tile structure in nulls and compare with same-zone shuffling.
- **Overlapping neighborhoods:** adjacent seeds share many nodes/edges. They are correlated observations; cells and edges are not independent replicates.
- **Patient/domain shift:** breast Xenium and pancreatic CosMx differ in tissue, panel, chemistry, segmentation, annotation, and cell density. A learned representation or threshold is not transportable without a patient-separated, modality-aware external validation. Do not reuse the PDAC fold IDs for Xenium.
- **Labels:** no independent immune-exclusion/infiltration labels are in the current checkout. A label defined from the target expression or cell-type markers supplied to the model would be circular.
- **Feature count vs sample count:** thousands of cells do not turn 13 tumours into thousands of independent biological samples.

## 4. Evidence required before claiming spatial added value

Use the same frozen anchor IDs, support hashes, patient-level outer folds, target definition, gene panel, feature provenance, preprocessing, and model-selection budget for every primary phenotype comparison. The existing PDAC development split has 16 sections grouped into 13 tumours (`model_dev/results/phase1/folds.csv`) but applies only to its original node-level task. The external GSE310352 plan groups 8 slides into six units, but explicitly says independence is unverified; do not label it patient-level replication without provenance. Do not pool breast and PDAC.

Required evidence:

1. A frozen, independently adjudicated anchor-level phenotype label (candidate positive: infiltrated with evidence); none is currently verified. For node-level signature regression, label the task exploratory and keep it separate.
2. Fair comparisons against logistic regression/Elastic Net and XGBoost, plus cell-type-only, expression-only, spatial-feature-only, combined tabular, MLP, and DeepSets baselines. Compare anchor predictions on identical anchor IDs and supports.
3. A GraphSAGE model with genuine spatial topology, plus degree- and distance-matched randomized/rewired relationships and a no-graph model. Rewiring must stay within patient, section, tissue component, and appropriate distance/degree strata; simple unrestricted label shuffling is inadequate.
4. Target-gene removal from all input channels; technical covariate removal; type-label and morphology ablations; spillover and zonation-preserving controls.
5. The prespecified graph-scale sweep and construction comparison (contact, capped kNN/filtered Delaunay, radius). Report every scale rather than selecting the most favorable.
6. Patient-level held-out anchor predictions, per-patient effects, paired uncertainty for `GNN - strongest tabular baseline`, and variability across model seeds. No cell/anchor-level confidence interval may treat within-patient observations as independent samples.
7. Stable improvement across more than one biologically adjacent scale and patients, with no similar gain on randomized graphs. For the proposed binary anchor endpoint, use patient-weighted average precision (AUPRC) as the primary score, report weighted prevalence and the out-of-fold constant-model score, and include calibration and per-patient metrics.

## 5. What invalidates an apparent gain

Reject a spatial-learning interpretation if any of these occurs:

- Patient, section, or FOV overlap across train/test; message passing or feature construction connects training and held-out graphs; held-out patient data is used for normalization, feature selection, supervised/self-supervised fitting, or early stopping in an inductive evaluation.
- The target, target score, target genes, an almost exact proxy, or an outcome-derived cell label is present in the node features, neighbor features, graph construction, or preprocessing.
- Overlapping neighborhoods or multiple sections from one patient are counted as independent test observations.
- Randomized graphs perform similarly to the true graph; gains persist under same-zone shuffling; or gains are explained by tissue density, section identity, cell composition, segmentation quality, or technical covariates.
- Performance depends on a single radius, a few patients, one seed, one split, or an unverified external grouping; the graph model loses to or ties the matched tabular/DeepSets model.
- Contact-scale improvements are confined to touching cells and track spillover/segmentation-quality measures; a broad-scale gain follows zonation rather than topology.
- Deeper propagation degrades performance or explanations through oversmoothing, or GAT attention is presented as evidence of a mechanism.
- Outcome definitions or feature/target gene sets change after the test result is observed.

Computational edge removal is a predictive sensitivity analysis, not evidence that a therapeutic intervention would work. Integrated gradients, feature/edge ablation, or GNNExplainer may describe model dependence only; explanation stability must be assessed across held-out patients. Attention weights alone are not biological explanations.

## 6. Benchmark and ablation protocol

Run only after data, labels, and an approved patient split exist. All models receive equal patient folds, target information, and selection budget. Where inputs are scientifically comparable, match the exact per-cell covariates and neighbor summaries; where they differ by design, label that contrast explicitly. Fit all scaling, imputation, gene filtering, and threshold choices on outer-training patients (inner grouped validation only).

| Required arm | Purpose |
|---|---|
| Expression-only regularized model and MLP; remove target genes | Tests own-cell molecular prediction without spatial input |
| Cell-type-only and type-composition-only | Measures cell-identity/composition signal |
| Spatial-feature-only (density, distances, geometry, boundary proximity) | Measures geometry without neighbor expression |
| Combined non-graph tabular model (Elastic Net and XGBoost) | Strongest conventional reference with the same permitted features |
| DeepSets / fixed neighbor aggregates | Tests neighborhood information without graph propagation |
| Genuine spatial GraphSAGE | Tests learned propagation on the prespecified graph |
| Degree/distance-matched rewired graph and same-zone shuffle | Tests whether true spatial arrangement matters beyond density/zonation |
| No-target-defining molecular features | Excludes circular target signal from self and neighbor inputs |
| No technical covariates / technical-only diagnostic | Tests whether apparent gain is driven by assay or segmentation quality |
| Contact, kNN/Delaunay, and radius sweep (20/30/40/65/100/150 µm) | Tests construction and biological-scale sensitivity |

For the primary independently labeled anchor classification, use patient-weighted average precision (stepwise AUPRC) on pooled outer out-of-fold probabilities, with weighted prevalence, the out-of-fold constant-model score, per-fold results, and macro within-patient AP where defined. Also report AUROC, balanced accuracy, macro F1, sensitivity/specificity, Brier score, calibration and abstention/coverage; undefined metrics remain NA with reasons. Compare models on identical anchor IDs and use 2,000 paired patient/group-bootstrap draws at seed 42, retaining all linked anchors with multiplicity; report invalid draws, patient spread, and leave-one-group-out influence. With few groups, intervals are descriptive and require replication. If the label is unavailable, do not run this supervised phenotype benchmark. A node-level continuous molecular-signature task can separately use pooled held-out R² and patient-level uncertainty, but cannot stand in for anchor classification or validate immune exclusion. Do not call a masked-expression reconstruction task functional communication; self-supervised reconstruction is auxiliary representation learning only.

## 7. Quantitative success, failure, and stop rules

**Current decision: stop before training.** Data/label prerequisites are absent and the coordinator explicitly restricted this milestone to design.

For a future eligible run, predeclare the primary outcome and a practical minimum effect with the biological/statistical collaborators before fitting. For the anchor classifier, success requires the paired patient-bootstrap 95% CI for `AUPRC(GraphSAGE) - AUPRC(strongest tabular baseline)` to have a lower bound above zero and the point estimate to meet that predeclared practical threshold. No numeric AUPRC threshold is justified by current evidence. For a separate continuous node-regression task only, `ΔR² = 0.01` is a candidate screening threshold because the repository's prior GNN gate used that magnitude; it is not a universal biological threshold. Additional requirements are:

- improvement is directionally consistent across patients, appears across adjacent prespecified scales, and is not reproduced by the matched randomized graph;
- the result survives target-gene exclusion, technical/spillover sensitivity, and zonation-preserving nulls; and
- an independently supported target and a valid patient-level external test are available before making biological/generalization claims.

**Explicit reject rule:** if the GNN fails to beat the strongest interpretable non-graph baseline under the paired patient-level uncertainty rule (CI includes zero, or the gain is below the agreed practical threshold), reject the claim that graph learning adds useful predictive information. Stop architecture escalation; report the null/equivalent result and use the simpler model. If independent grouped folds or trainable classes cannot be formed, stop before training and report descriptive feasibility only. A significant graph-versus-no-graph contrast does not rescue the GNN if an equivalent DeepSets or tabular neighbor-aggregate model performs as well. If the graph only beats baseline on internal CV but not the external cohort, report failed transfer, not success.

The existing PDAC CosMx evidence already meets the stop condition for the C1Q_TAM primary target: GraphSAGE `ΔR² = +0.0025 [-0.013, 0.015]` versus XGBoost, and external graph gain `about +0.014` versus XGBoost `about +0.072` on the documented six unverified units (`model_dev/results/phase3/graph_summary.csv`; `model_dev/results/phase4/external_results.csv`; `model_dev/plans/phase4_external_test.md`). Treat this as evidence against prioritizing a larger GNN, not as validation on Xenium.

## 8. Compute and implementation plan

No compute was allocated. The current MacBook checkout has no `data/` or `model_cache/`; its `.venv` has no PyTorch/PyG. The Windows 8 GB workstation is not currently paired to this Orca Run. Colab Pro is authenticated with zero active sessions; do not start a session independently. Antigravity schedules any future GPU use.

**Planning estimates only (not measured):** for an illustrative 200,000-cell section and 539 float features, one dense feature matrix is about 411 MiB in float32 or 206 MiB in float16. At 30–60 neighbors per cell for a broad-radius graph, a directed int64 `edge_index` is about 0.9–1.8 GiB before edge attributes, framework copies, activations, or optimizer state; the actual degree is unknown and may be much lower or higher. Therefore measure node/edge counts and CSR size before any allocation; never assume the 65 µm graph is small.

The proposed one-hop model should use sparse CSR/COO adjacency, patient/section components, sampled mini-batches, and a capped neighbor budget. A 256–512 seed batch with at most 12–32 neighbors per seed and 32–64 hidden units has small activation tensors relative to full-graph dense storage, but peak GPU memory must be profiled on one approved section before scaling. Use mixed precision only after numerical checks, gradient accumulation only if needed, early stopping on inner patient folds, and checkpoint recovery with a manifest/checksum. Never create graphs by concatenating patients or materialize a dense adjacency matrix.

- **CPU:** appropriate for graph QC, sparse construction, patient-grouped Elastic Net, fixed aggregates, and small-data analysis; no GPU required for this design decision.
- **8 GB VRAM:** potentially sufficient for a one-hop sampled model after degree/memory profiling and limiting batches; not a reason to use larger models. Train one configuration at a time, log peak VRAM, and checkpoint. Do not promise this before measuring real graph density.
- **Colab Pro:** unnecessary for initial work and not to be started for brainstorming. If later approved, request one scheduled session from Antigravity, pin software, record the session/dataset/configuration, use resumable checkpoints, and shut it down after the bounded experiment. No cloud purchase.

## Reproducibility record and unresolved gates

For any later run, record dataset/source version and checksums; raw-to-derived manifest; coordinate unit and transform; segmentation/QC rule; graph construction, radius, degree cap, and graph hash; target/feature gene lists and provenance; frozen patient/section/FOV split identifiers; hyperparameter search; seeds; environment versions; training log; checkpoint paths/checksums; peak memory; per-patient metrics; and external-data touch.

Open gates: acquire/identify authorized Xenium and PDAC data without changing raw files; verify patient IDs and section grouping; verify Xenium coordinate units and segmentation boundaries; obtain an independent phenotype/outcome or agree on a strictly exploratory disjoint molecular target; establish patient-level train/validation/test partitions; resolve spillover and zonation controls; get Antigravity's compute schedule. Until these are resolved, no Xenium graph/model result or immune-exclusion claim is supportable.

## Sources and repository evidence

- Hamilton, Ying & Leskovec (2017), “Inductive Representation Learning on Large Graphs” (GraphSAGE), NeurIPS 30. <https://proceedings.neurips.cc/paper/2017/hash/5dd9db5e033da9c6fb5ba83c7a7ebea9-Abstract.html>
- Kipf & Welling (2017), “Semi-Supervised Classification with Graph Convolutional Networks.” <https://arxiv.org/abs/1609.02907>
- Veličković et al. (2018), “Graph Attention Networks.” <https://arxiv.org/abs/1710.10903>
- Palla et al. (2022), “Squidpy: a scalable framework for spatial omics analysis.” *Nature Methods* 19, 171–178. <https://doi.org/10.1038/s41592-021-01358-2>
- Repository data and graph protocols: `docs/PROJECT_CONTEXT.md`; `model_dev/configs/data.yaml`; `model_dev/plans/phase0_setup_and_data.md`; `model_dev/plans/phase1_targets_and_splits.md`; `model_dev/plans/phase3_graph_models.md`; `model_dev/plans/phase4_external_test.md`.
- Shared anchor evaluation contract: `docs/ml_baseline_02/CROSS_VALIDATION_PROTOCOL.md` v0.1 and `docs/ml_baseline_02/DATA_CONTRACT.md` v0.1.
- Prior results and cautionary controls: `model_dev/results/phase1/folds.csv`; `model_dev/results/phase3/graph_summary.csv`; `model_dev/results/phase4/external_results.csv`; `model_dev/reports/MODEL_REPORT_v2.md`; `docs/PDAC_SUMMARY_v3.md`; `docs/chain_plans/phase2_neighbourhood_prediction.md`.
