# Local dataset audit · 26 December 2026

**Decision — descriptive review only.** No complete Xenium sample or independent phenotype table was identified in the checkout at f22b79a41358e17ab878cdfe7a2a61abe0507aa1 plus local changes. No external drives, remote repositories or paid services were queried for tissue data.

From the repository root run `python3 -B docs/ml_baseline_02/audit.py`. [Snapshot](evidence.json) records Python, candidate paths, header scan, direct checks and selected SHA-256 digests. Search includes ignored files, common matrix, boundary, panel, image and archive names and CSV/TSV headers including gzip. It skips Git internals, .venv, node_modules, TinyTeX and bytecode. No read errors. It does not inspect arbitrary archive contents or infer units from ranges. The dated example and its source are untracked dependencies of this snapshot.

## Direct observations

- No data/ directory, H5, H5AD, MTX, Zarr, Parquet or standard Xenium bundle found. The ZIP candidate is named as a manuscript export. No linked breast panel, probe map, transcript calls, polygons, tissue or malignancy masks, registration, clinical record, patient/section key, assay batch, independent reader labels or annotation confidence found.
- In results/spatial_pcst/pcst_subnetwork_nodes.csv all 2,822 IDs are distinct and nonempty. All centroid pairs are finite and distinct. Labels comprise 1,339 epithelial, 1,169 fibroblast, 294 immune and 20 endothelial. src/run_spatial_pcst_optimization.py points to the breast H5AD and assigns molecular prizes including CXCL12. This selected subnetwork cannot recover tissue density, T-cell identity, malignancy or unbiased expression. Units and completeness remain unverified.
- The PDAC phase4 benchmark crop has 8,000 unique nonempty IDs and 8,000 finite distinct pairs labelled x_um/y_um. Eight v3_phase4 label tables contain 632,260 rows, with zero blank markers, missing IDs, duplicate IDs, nonfinite pairs or duplicate pairs within slides. These coordinates are pixels. phase4_summary.json marks scale and independence unverified. Do not apply a micrometre radius.
- model_dev/results/phase1/folds.csv contains 16 sections, 13 tumour keys and 13 unique tumour-fold pairs across folds 0–4. Preserve leading zeros including 004 and 011. PhaseB section tables contain treatment, protein proxies, marker and author labels. Tumour keys need donor verification. Separately, v3_phase5/verified_sample_metadata.csv under results/pdac contains 57 Visium records with tissue, age, sex, treatment and patient fields. None supplies breast labels.

## Historical evidence and code review

logs/prototype.log records 7,275 → 7,163 cells and 280 genes. The original counts cannot be verified. The two groups of 3,581 and 3,582 in results/cross_fov_replication/cross_fov_summary.json arise from a median-x split in src/run_cross_fov_replication.py. “Margin” and “Core” lack independent histology here. results/cd274_pdcd1_detection_diagnostic.csv reports CD274 53/7,163 and PDCD1 5/7,163 detected, respectively 99.26% and 99.93% zeros. results/lr_pair_coverage_summary.csv flags TGFB1 and TGFBR1/2 absent. These are warning signals pending actual probe verification.

src/pipeline.py independently takes the first matrix and cells file, reindexes, filters at 10 counts/cell and 3 cells/gene, normalizes to 10,000 and logs before setting .raw. It computes variable genes, PCA, Leiden, marker argmax and a six-neighbour graph. Ties including all-zero markers can force a label. Do not treat .raw as original counts or carry globally fitted transforms forward.

Existing communication/null tables, scGPT embeddings, Deep Sets and hybrid graph outputs have no matching endpoint manifest. results/baseline_20261226/manifest.json describes treatment prediction averaged by tumour. src/baseline/train_niche_baseline.py fits fold-specific scalers but writes to date-only directories with overwrite risk. Preserve all prior outputs.

Full-cohort duplicate, missingness, unit, batch, mapping, segmentation, annotation and tissue-edge checks remain open. See [acceptance tests](DATA_CONTRACT.md).
