# T2 handoff · run_118e4d098523 · task_1091c799595a

Checkpoint 1 completed local inventory, evidence snapshot and data contract. Raw intake blocked. No training. Ownership restricted to docs/ml_baseline_02/.

Checkpoint 2 incorporated Claude review of low-count selection bias and Copilot graph constraints. Feature definitions and target hierarchy drafted. No radius or label threshold approved.

## Checkpoint 3 · design ready for coordinator review

Antigravity confirmed T2. Work confined to these new files under docs/ml_baseline_02/ with no edits to existing analysis, raw data or results.

- [DATASET_AUDIT.md](DATASET_AUDIT.md), [audit.py](audit.py), [evidence.json](evidence.json)
- [DATA_CONTRACT.md](DATA_CONTRACT.md), [FEATURE_DICTIONARY.md](FEATURE_DICTIONARY.md)
- [ML_EXPERIMENT_PLAN.md](ML_EXPERIMENT_PLAN.md), [CROSS_VALIDATION_PROTOCOL.md](CROSS_VALIDATION_PROTOCOL.md)
- [DATA_LEAKAGE_RISK_REGISTER.md](DATA_LEAKAGE_RISK_REGISTER.md), [COMPUTE_REQUIREMENTS.md](COMPUTE_REQUIREMENTS.md), HANDOFF_CODEX.md

Ran orca status --json, orca skills get orchestration --full, orca orchestration --help, run-current, task-list --run run_118e4d098523, terminal list, and dispatch-show --environment local --task task_1091c799595a. Initial unbound task-list required explicit Run. Dispatch is null. Use Run status per coordinator, no worker_done without a supervised dispatch. Backup coordination state belongs under docs/phase1_design/ if activated.

Ran python3 -B docs/ml_baseline_02/audit.py from root. Repeat parsed JSON matched evidence.json exactly, with zero scan errors. Checked 2,822 unique breast PCST nodes selected by molecular prizes, 8,000 crop rows and 632,260 PDAC pixel rows. No verified complete Xenium bundle. The median-x regions cannot establish replication. The 16-section, 13-tumour PDAC split and existing treatment example answer separate questions.

Recommend descriptive analysis now. For independent adjudicated exclusion vs infiltrated with separate evidence, start with weighted prevalence, technical controls and ridge logistic, then elastic net. Separate testability from morphology. Use nested patient splits, common hashed anchors and graph support, patient-weighted AP and calibration. Preserve NOT_TESTABLE counts. Block model ranking on key mismatch or label leakage.

Next obtain multi-patient exports, donor crosswalks, calibration, masks, panel and blinded labels. Verify QC, agreement and power with Claude. Freeze target, support, exclusions and partitions jointly with Copilot and T4 before approval. No executable Xenium folds, fitted models, approved thresholds or biological performance estimates. No compute allocated beyond local audit. Freebuff review request queued. No outstanding audit execution error.
