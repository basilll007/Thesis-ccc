# Operational Coordination Handoff & Recovery Playbook

**Run ID:** `run_118e4d098523`
**Primary Coordinator:** Antigravity (`term_be582ddc-4eb8-4319-88cb-b5882ffaf7f8`, `orcaSessionId: ba692f00-6af2-49e6-b55a-5dc108ab1999`)
**Preferred Backup Coordinator #1:** Codex (`term_8f7aa03a-9ee2-4014-a09f-05ad23b1ec35`, `orcaSessionId: e6ec97b4-3aaf-453b-8a73-bfa1685631aa`)
**Preferred Backup Coordinator #2:** Claude Code (`term_513ef10b-80b2-4f41-9378-ef61595b3c25`, `orcaSessionId: d1800831-951d-4542-a19f-f941a97d96fb`)
**Updated:** 2026-12-26

---

## 1. Current Project Checkpoint (Milestone 1 — Research Design Complete)

- **State:** All Milestone 1 tasks (`T1`–`T5`, `T5a`) are `completed` in Orca Run `run_118e4d098523`. Execution is **intentionally paused** at the Research Design milestone pending Basil's review and approval of `docs/phase1_design/RESEARCH_PROTOCOL.md`.
- **Canonical Coordination State Files (all under `docs/phase1_design/`):**
  - `RESEARCH_PROTOCOL.md` — Unified Phase 1 scientific protocol & implementation roadmap.
  - `TASK_REGISTRY.json` — Durable registry of all tasks, owners, checkpoints, and attempts.
  - `AGENT_STATUS.json` — Verified agent CLI, model, auth, orchestration, and compute inventory.
  - `DATA_MANIFEST.json` — Verified dataset availability, limitations, and blocking intake gaps.
  - `EXPERIMENT_REGISTRY.json` — Historical constraints, smoke-test audit, and gated Phase 1 slots.
  - `DECISION_LOG.md` — Recorded scientific and operational decisions (`D01`–`D08`).
  - `VALIDATION_REPORT.md` — Independent verification evidence and QA catches.
  - `FINAL_REPORT.md` — 14-point Milestone 1 report to Basil.
  - `handoff_drill_checkpoint.json` — Verified artifact from the Codex -> Claude recovery drill.

---

## 2. Verified Supervised Worker Handoff & Recovery Procedure (Empirically Tested)

On `2026-12-26`, we executed a harmless end-to-end Orca worker recovery drill (`task_699c99036651`, parent `task_9edfa40665e9`) proving that a mid-task handoff across providers preserves checkpoints without data loss:

1. **Stage 1 Start (`codex/gpt-6-luna`, `effort: low`):**
   - Dispatch `ctx_d55b8dd8cd92` (`term_0cb00d59-aa74-42fc-8276-9c1c45c57570`) computed SHA-256 (`12f6052452fd8876168286e268dd2e74ec452ce85adc0846cdf05c0ec8a99451`) and data rows (`22`) for `results/baseline_lr_ranked.csv`, wrote Stage 1 checkpoint to `docs/phase1_design/handoff_drill_checkpoint.json`, and paused.
2. **Confirmed Fencing & Stop:**
   - Executed `orca orchestration worker-stop --environment local --dispatch ctx_d55b8dd8cd92 --json`.
   - Verified via `worker-show`: `state: "stopped"`, `processAction: "closed_agent_terminal"`, `ptyKilled: true`, `liveness: "exited"`, `terminalState: "released"`.
3. **Replacement Reassignment via `--retry-of` (`claude/claude-haiku-5-5`, `effort: low`):**
   - Followed Master Instructions fallback order (`Codex unavailable -> Claude`).
   - Executed:
     ```sh
     orca orchestration worker-start --environment local --run run_118e4d098523 \
       --task task_699c99036651 --retry-of ctx_d55b8dd8cd92 \
       --worktree current --agent claude --model claude-haiku-5-5 --effort low --json
     ```
   - Dispatch `ctx_33bf8086fd33` (`term_cbb50a7f-ab28-4115-9484-98f21595bab8`) read the Stage 1 checkpoint, preserved all Stage 1 keys, independently verified SHA-256 and row count (`verified_match: true`), updated the JSON to `stage: 2`, and settled the Task with `worker_done --outcome succeeded` (`msg_40d45be15fd2`).
4. **Cleanup Verified:** Both drill terminals reached `liveness: "exited"` and `terminalState: "released"`.

---

## 3. Honest Assessment of Coordinator Failover & Missing Infrastructure

- **Independent Automatic Coordinator Failover:** **NOT ACTIVE.** No external watchdog daemon currently monitors Antigravity for process death, rate-limit exhaustion, or context exhaustion to autonomously promote Codex.
- **What IS Operational:** Durable file-based coordination state (`docs/phase1_design/`) + Orca Run persistence (`run_118e4d098523`). If Antigravity becomes unavailable, Basil (or a user-triggered prompt to Codex) can immediately resume coordination via:
  ```sh
  orca orchestration run-use --environment local --run run_118e4d098523
  orca orchestration task-list --environment local --run run_118e4d098523 --json
  orca orchestration worker-list --environment local --run run_118e4d098523 --json
  ```
  and read `docs/phase1_design/TASK_REGISTRY.json`, `AGENT_STATUS.json`, and `DECISION_LOG.md`.
- **Provider Telemetry Gaps to Know:**
  - `codex` exposes session/weekly quota percentages in `orca account list --json` (`7%` session / `1%` weekly at audit).
  - `claude` reports `"No subscription plan — API key billing"` in `orca account list` (no subscription usage-meter telemetry); usage-limit detection for Claude must watch worker error transcripts/escalations.
  - `copilot` does not expose a model list to `orca agent models` on this workspace (uses Copilot Fusion in terminal).
  - `freebuff` is **pull-only** in Orca (`orcaSessionId: null`); Orca queues mail without push-wake and does not support Freebuff as a `worker-start --agent` model-probed backend.
- **Preferred Replacement Order (Locked per Master Instructions):**
  - Claude unavailable -> `Codex`, `GitHub Copilot`, `Freebuff`
  - Codex unavailable -> `Claude`, `GitHub Copilot`, `Freebuff`
  - GitHub Copilot unavailable -> `Codex`, `Claude`, `Freebuff`
  - Freebuff unavailable -> `GitHub Copilot`, `Codex`, `Claude`
  - Antigravity unavailable -> `Codex`, `Claude`

---

## 4. Next Action After Basil Approves Milestone 1

1. Receive Basil's decisions on Section 8 of `RESEARCH_PROTOCOL.md` (cohort acquisition, phenotype ground truth, acceptance of calibrated negatives/`NOT_TESTABLE`, repo hygiene edits, compute pairing).
2. Execute **Stage G0** (data download/mounting, unit/polygon validation, panel detection-floor table, hygiene fixes, and edge-case unit test suite).
3. Commit the locked pre-registered Phase 1 analysis plan before computing any scientific test statistics.
