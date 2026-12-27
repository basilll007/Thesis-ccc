# G0 intake and H1 detectability · task_0b3bb5f08a66

Completed CPU intake and screening. No training, GPU, network retrieval, or commits. G0 documents limits on detection opportunities. It does not establish functional communication, true spatial absence or calibrated statistical power.

## Headline observations

Breast single specimen, 7,275 unfiltered cells, 280 matched genes and 896,421 assigned gene transcripts. Barcode order and every cell total matched. CSV centroids matched micrometre Zarr metadata within 1.14e-13 µm. Of 30 focal genes, 20 are present. Across 280 genes, 59 occur in <1% of cells. CD274 was detected in 53/7,275 and PDCD1 in 5/7,275. Among 33 axes the first failing reason was panel absence for 27, sparsity for 2 and <100 marker T cells for 4. All 33 also lack population replication.

The 65 µm analysis uses overlapping disks centred on every observed cell including itself. Tissue and crop edges truncate counts. Breast annotation is provisional. Unambiguous T-marker calls numbered 43, with 2,769 ambiguous major-lineage cells overall. Including all T-marker hits yields 540 calls. The fraction of disks with zero T calls moves from 83.409% to 4.371%, and the fraction below 25 from 100% to 95.973%. Do not interpret the zero fraction as immune exclusion. Epithelial and LUM calls are proxies for tumour and CAF. Independent annotation remains necessary.

PDAC derived tables cover 717,493 cells, 960 reported genes, 16 sections and 13 tumour keys. Marker T counts total 10,427 versus 3,676 consensus. U5-a crop has 8,000 linked cells including 61 marker T cells and 9 consensus. 68.85% of crop disks contain zero marker T cells and all have <25. Units follow x_um/y_um and the producer conversion of 0.18 µm/px. Raw calibration was unavailable.

Across 528 PDAC section-axis screens, 32 fail panel coverage, 403 fail the 2x maximum negative-probe criterion and 93 meet the G0 floor. Consensus T counts reduce this to 67, with 5 failing <25 and 21 failing 25–99. Both CD274–PDCD1 and CD86–CTLA4 fail background in all 16 sections. CXCL12–CXCR4 passes in 8/16 under marker counts. Apply T thresholds only as opportunity screens for the requested T-cell context. They do not determine general assay feasibility for other receiver lineages.

Raw PDAC is blocked_cloudflare_manual_download_required. No bypass attempted. Derived rates and raw means cover 53 catalogue genes including 11 focal genes per section. PDAC mean log1p cannot be reconstructed from aggregates. FAP, IDO1, IL10 and LAG3 panel membership remains unknown. Missing measurements stay blank. Optional local H5AD detection verifies metadata and preserves the derived analysis. Revisit missing rates from raw data in a separate version when available.

## Reproduction from repository root

- `.venv/bin/python -B src/phase1/g0_intake_and_detectability.py` twice, identical output bytes. Refuses replacement of different results.
- `.venv/bin/python -B -m unittest discover -s tests -p test_phase1_g0.py` passed 8/8.
- `PATH=/opt/anaconda3/bin:$PATH python3 -B -m pytest -p no:cacheprovider -q tests/test_phase1_g0.py` passed 8/8 using existing Anaconda Python. Default system Python and project venv lacked pytest.
- Rechecked 51 input/script and 3 output SHA-256 digests, unique keys, all 30 focal genes and 33 axes per full scope, finite populated numeric values and absence of imputed statistics for unavailable measurements.

## New files

- src/phase1/g0_intake_and_detectability.py
- tests/test_phase1_g0.py
- results/phase1_g0/g0_data_manifest_verified.json
- results/phase1_g0/h1_gene_detection_table.csv (1,493 rows)
- results/phase1_g0/h1_celltype_and_tcell_counts.csv (18 rows including nested crop)
- results/phase1_g0/h1_not_testable_stratification.csv (561 rows)
- results/phase1_g0/G0_HANDOFF.md

Hold phenotype modelling. Review lineage sensitivity, cell-type-specific background and spatial support before extending the claim.
