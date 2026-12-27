# Deep Learning Audit (Independent)

**Agent:** Research Agent 04
**Date:** 2026-12-26
**Target:** GitHub Copilot's proposed DL methodology (graph models, attention, spatial boundary artifacts).

## 1. Graph construction artifacts

- The k-NN graph used in the project (k=6, 15um radius) was documented and tested. Artifacts arise when graph construction and data partitions share nodes. Must verify that node partitioning prevents leakage. (G11 concern)
- GraphSAGE link-prediction (2-layer, 128->64) was compared against PCA features; GraphSAGE AUC 0.7011 vs PCA 0.9786 on undirected cosine similarity vs directed edge_z. This framing is unfair: undirected vs directed, and shared feature space. (G11)
- Self-loop exclusion was repaired (M2). Old code included autocrine self-pairs in M_legacy while graph excluded them.

## 2. Training and testing graph connectivity

- No explicit statement that training and test splits respect graph connectivity and have no shared nodes between partitions. **Risk:** shared nodes inflate performance. Verify that tumor-grouped CV excludes shared nodes across all folds.

## 3. Shared nodes between data partitions

- Breast Xenium: cell-level CV would leak the entire sample (single sample). Project correctly uses tumor-level CV only for PDAC. For breast, any cross-FOV test is internal consistency, not replication. (G9)
- PDAC: 13 tumors; verify that tumor IDs separate train/test. (Risk if same tumor appears in both folds.)

## 4. Neighborhood overlap

- Same-type neighbors dominate cell-state prediction (delta R2 = 0.141). A model that simply predicts same-type neighbors appears to add spatial info but may just reflect prevalence. (G1, C20)
- Cross-type neighbor contribution is small and model-dependent (ridge +0.009 [0.006,0.012], XGBoost -0.005). The graph model estimate (+0.019) disagrees with all aggregated baselines; none agrees. (model_dev report)

## 5. Spatial boundary artifacts

- Distance rings (0-12um, 12-30um, 30-60um) clearly separate contact from regional zonation. (C05)
- The project correctly reports wtt100 z and wt_ratio_z across these rings; boundary is clean.

## 6. Patient identity leakage

- Breast: single sample, 2 FOVs. No patient IDs. Leakage not applicable; any inference is diagnostic only.
- PDAC: 13 tumors; any model must enforce tumor-level split. Not explicitly verified in all code paths. **Risk** if cell-level CV used.

## 7. Overparameterization

- GraphSAGE 2-layer 128->64 vs PCA: AUC difference may reflect model capacity, not biology. The paper reports XGBoost R2 +0.0025 over GraphSAGE; negligible. (E21)
- Ridge model uses 3,372-column Phase 1 set; may overfit on small tumors. Cross-type share in ridge (-adjusted) barely changes after spillover adjustment. (model_dev report)

## 8. Insufficient independent samples

- Breast: 7,163 cells from 2 FOVs of 1 sample → not independent. (G9)
- PDAC: 13 tumors, 16 sections. This is the independent sample; all cohort-level claims rest on this. External GSE310352 used only for consistency, not inference. (C18 good withdrawal)

## 9. Oversmoothing

- Graph neural networks with many layers can oversmooth node embeddings. Not explicitly tested; verify depth experiments if any DL model >2 layers.

## 10. Unstable attention interpretations

- If self-attention is used, attention weights are unstable to small perturbations. Not reported in artifacts; if used in any DL model, require perturbation sensitivity analysis.

## 11. Unfair comparisons with classical baselines

- scGPT GraphSAGE vs PCA link-prediction: undirected cosine similarity vs directed edge score. (G11)
- XGBoost vs GraphSAGE: +0.0025 R2 [−0.013, 0.015]. Not significant; frame as "no meaningful difference."
- Graph model estimate vs aggregated: the aggregated estimates are all smaller and none agree with the graph point. (model_dev report)

## 12. Missing ablation experiments

- No ablation of graph depth, k-value, or radius reported in the reviewed artifacts. Any downstream text referencing "the graph model" must state its dependence on architecture.

## 13. Determine whether deep learning introduces measurable scientific value beyond simpler models

- GraphSAGE does not outperform XGBoost (+0.0025 R2, not significant).
- Ridge model performance with 3,372-column set is lower than XGBoost for many targets; cross-type share is model-dependent.
- "The best model gets the macrophage neighbour gain from neighbouring macrophages." A same-type-only XGBoost model reaches the full model's R2 for C1Q_TAM and SPP1_TAM. This suggests deep learning adds no value beyond a simple same-type neighbor model.

**Conclusion:** On this dataset, deep learning (GraphSAGE) does not introduce measurable scientific value beyond interpretable baselines (XGBoost, ridge, same-type-only). Architectural complexity is unnecessary.

## 14. Recommendations

1. Verify that graph construction excludes self-loops and that data partitions respect tumor boundaries (no shared nodes).
2. Report cross-model comparisons using the same evaluation metric and identical splits.
3. If deep learning is used, include ablation of k-value, radius, depth, and same-type-only ablations.
4. Frame GraphSAGE/XGBoost comparison as "no meaningful difference; R2 advantage +0.0025 [−0.013, 0.015]."
5. Do not claim deep learning adds biological signal beyond same-type neighbour effects.