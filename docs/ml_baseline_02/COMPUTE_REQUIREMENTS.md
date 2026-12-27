# CPU execution and reproducibility

Design target is Windows Ryzen 9 with 32 GB RAM. Only a standard-library inventory ran on the Mac. Estimates below are planning assumptions, without measured training timings. No GPU, paid resources or Colab required for design.

For one million cells, 50 nonzeros per row and 30 directed edges per cell, 32-bit CSR data and indices need about 404 MB for counts and 244 MB for weighted edges including row pointers. A 100,000 × 150 float32 anchor table needs 60 MB. A dense million-square float64 distance matrix would require 8 TB. Build section-local cKDTree queries in chunks, stream memberships, cache sparse arrays and avoid dense all-pairs work. Measure peak memory on the largest permitted section before scaling. Target ≤20 GiB total process RSS, one section at a time, two concurrent fits at most and one BLAS thread per worker. Reduce chunk size and parallelism before escalation.

Five outer × three inner × three C values plus five outer refits gives 50 logistic fits before calibration or sensitivity analyses. At an illustrative 30 seconds per fit that is 25 serial minutes. Re-estimate from an approved CPU pilot. Track wall time, peak RSS, disk use and failures per stage. Coordinate additional resources with Antigravity.

## Proposed execution layout

- Separate ingestion and QC, mask registration, label adjudication, partitioning, fold-specific preprocessing, feature and graph generation, training, scoring, interpretation and figure modules. Each reads immutable upstream artifacts by hash. Store sparse counts separately from derived tables. Use NumPy/SciPy, pandas or Arrow and scikit-learn first.
- Version a configuration with relative data roots, release checksums, allowed features, target exclusions, QC rules, radius series, split hash, seed 42, model grid, weights, calibration, metric and thread limits. Cache only by complete dependency hash including fold and training IDs.
- Exclusively create results under a UTC timestamp plus configuration digest and unique suffix. Abort on collision. Preserve the existing manifest fields in src/baseline/schemas.py and add commit, dirty diff hash, input and environment locks, Python and package versions, CPU/OS, exact command, seeds, partition hash, out-of-fold predictions, exclusions and artifact checksums. Write atomic stage receipts and resume only matching verified stages. Avoid the existing date-only writer.
- Reproduce the present audit from repository root with `python3 -B docs/ml_baseline_02/audit.py` or `py -3 -B docs/ml_baseline_02/audit.py` on Windows. Compare parsed results with evidence.json accounting for runtime version and newly added files. No training entry point has been authorized for this endpoint.
