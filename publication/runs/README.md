# Runs

One directory per run, never overwritten. Each holds `run_manifest.json` (inputs, checksums, thesis commit, config, status), `inputs/` (exact copies of what was sent), `usage.jsonl` (one line per API call with tokens and cost), `run.log` (redacted), `worklog.json` (what each revision changed and why it was accepted or rejected), and `manuscript/`.

`smoke_test/` holds synthetic test runs only; their output must never enter a real manuscript. `v001/` and later hold real runs. Run directories are git-ignored; keep what matters by archiving it deliberately.
