# Standalone Publication Figures — Reader Guide

Every figure in this folder (`figures/thesis_standalone/`) is saved as an **individual, single-focus, publication-ready image** at **300 DPI (`.png`)** and **vector (`.pdf`)** with plain-English titles, subtitles, and self-explanatory legends. Breast Cancer (`10x Xenium`, `GSE311609`, 17 patients, 1.75M cells) and Pancreatic Cancer (`CosMx SMI`, 13 tumors, 717k cells) are always kept strictly separate.

| File | What the Reader Sees | Cohort / Scope |
|---|---|---|
| `01_Breast_Cancer_Gene_Detection_Across_17_Patients.png` | Per-gene cell detection rates (min–median–max across 17 patients) showing why `PDCD1` (`0/17 ≥ 1%`) and `TGFB1` (absent) cannot be tested reliably. | Breast Cancer (17 Xenium patients, 1.75M cells) |
| `02_Testable_Neighborhoods_Breast_vs_Pancreatic_Cancer.png` | Share of `65 µm` tumor-boundary neighborhoods classified as Immune Desert (`<5` T cells), Underpowered (`5–24` T cells), or Testable (`≥25` T cells). | Breast (17 patients) vs. Pancreatic (13 tumors), separate |
| `03_Breast_Tumor_Cell_Graph_Patient_B5.png` | **Biological Tissue & Cell Graph:** Real segmented cell membranes, dark nuclei, cell types, `≤20 µm` contact edges, and the `65 µm` focal tumor-edge ring (`548` cells). | Breast Cancer Patient B5 (10x Xenium) |
| `04_Breast_SingleCell_CXCL12_CXCR4_Proximity_Map.png` | **High-Magnification Biological Map:** Single-cell outlines & nuclei highlighting `CXCL12+` fibroblasts, `CXCR4+` immune cells, and direct contact (`≤20 µm`) vs. close-range (`20–40 µm`) links. | Breast Cancer Patient B5 (10x Xenium) |
| `05_Pancreatic_Cancer_Excluded_Cell_Graph_U5a.png` | **Biological Cell Graph (Excluded):** Pancreatic tumor nest surrounded by fibroblasts with T cells restricted outside the tumor core (`65 µm` ring shown). | Pancreatic Cancer Sample U5-a (CosMx) |
| `06_Pancreatic_Cancer_Infiltrated_Cell_Graph_U5a.png` | **Biological Cell Graph (Infiltrated):** Matching-scale region from the same pancreatic tumor showing T cells penetrating and contacting malignant cells inside the tumor nest. | Pancreatic Cancer Sample U5-a (CosMx) |
| `07_Breast_17Patients_Exclusion_vs_Suppression.png` | Per-patient correlation between Immune Exclusion and Density-Adjusted Suppression Score across all 16 contributing breast patients, contrasting equal-patient mean (`ρ = -0.102`) vs. anchor-pooled (`ρ = +0.005`). | Breast Cancer (16 contributing patients, 67,891 regions) |
| `08_Breast_17Patients_Pathway_Control_Outcomes.png` | Outcomes of all 816 spatial ligand–receptor pathway tests across 17 breast patients showing collapse after cell-abundance and tissue-zonation controls (`0/17` immune pathways replicated). | Breast Cancer (17 patients × 6 pathways × 8 scales) |
| `09_Naive_vs_Controlled_Cell_Communication_Network.png` | **Biological Network Diagram:** Direct side-by-side comparison of naive co-expression links vs. spatially controlled cell-type communication verdicts. | Cross-cohort synthesis (Breast + Pancreatic) |
| `10_Pancreatic_Cancer_CD3_Autofluorescence_Audit.png` | Per-slide `CD3` protein fluorescence across cell types proving granule-rich Neutrophils outshine T cells in `14/16` slides (`4.21×` median), while `PanCK` (`13.97×`) and `CD3` RNA (`73.9%`) confirm RNA labels. | Pancreatic Cancer (16 sections, 717,493 CosMx cells) |
| `11_Pancreatic_Cancer_Slide_Arm_Batch_Effect.png` | Paired same-patient tumor comparisons isolating the `1.65×–1.72×` cell-area and `2.1×` T-cell abundance batch shift between `-a` and `-b` slide arms (with `0.98×` same-arm control). | Pancreatic Cancer Paired Tumors (`011`, `2762`, `2626`) |

*Pending additions once active runs complete:*
- `12_Breast_17Patients_ML_Baseline_Comparison.png` (Stage E3 ML ladder + spatial lift vs. technical baseline — Claude running now)
- `13_Pancreatic_13Tumors_ML_Baseline_Comparison.png` (Stage E3 ML ladder + within-arm batch sensitivity — Claude running now)
- `14_Pancreatic_Spatial_Graph_Memory_and_Scaling.png` (Stage E4 real 16-section graph edge & memory scaling across 8 radii — Copilot running now)

Reproducible command: `.venv/bin/python -B src/phase1/generate_thesis_figures_standalone.py`
