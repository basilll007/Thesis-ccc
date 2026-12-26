# Frontend ↔ Backend API & Event Contract (`publication/frontend/`)

**Owner (Frontend):** Antigravity (Principal Frontend Architect)  
**Backend / Orchestration Partners:** Codex (FastAPI / CLI / Persistent Runs), Claude Code (Runner Contract / BioPaperStudio / Telemetry)  
**Frontend Root:** `publication/frontend/`  
**Target:** General-purpose scientific research & manuscript studio (initial journal profile: PLOS Computational Biology)

---

## 1. Ownership & Non-Overlap Boundaries (Aligned with `publication/AGENTS.md`)

- **Host app (Antigravity):** `publication/frontend/**` (`package.json`, shell, navigation, shared styles/tokens, shared types, Project Workspace, Research Intelligence mind map, Literature Explorer, Experiment Explorer, Scientific Validation, Model Control Center) and `publication/docs/FRONTEND_API_CONTRACT.md`.
- **Reserved directories inside `publication/frontend/` (do not overwrite from host):**
  - `publication/frontend/src/live/**` — Claude live worker (`studio-live`): `LivePanel` mounted with props `{ events: StudioEvent[], connected: boolean, onArtifact: (path: string) => void, onSection: (section: string) => void }`.
  - `publication/frontend/src/editor/**` — Codex editor worker (`studio-editor`): `ManuscriptEditor` mounted with props `{ runId: string, section?: string }`.
  - `publication/frontend/src/studioClient/**` and `publication/frontend/e2e/studio/**` — Codex dashboard worker (`studio-dashboard`).
- **Backend & Intelligence:** Codex backend worker (`studio-backend`) owns FastAPI + CLI; Claude engine lead owns `publication/intelligence/**`.
- **Frontend does NOT modify:** `publication/paper-orchestra/**`, `publication/scripts/**`, `publication/evidence/**`, `publication/config/**`, or any file outside `publication/`.
- **Two-Stage Pipeline Semantics (Discriminated Inputs):**
  - **Frame (`engine: "intelligence"`):** `{ engine: "intelligence", backend: "offline" | "live", literature: "off" | "cached" | "online", researchFolder?: string, requestId: string, maxUsd?: number, execute: boolean }`. Runs `python -m intelligence run` on this thesis repo only, writing `runs/intelligence/<run_id>/{run_manifest.json,events.jsonl,usage.jsonl}`. Pauses at `waiting_approval` (exit code 3); UI shows exact CLI guidance (`python -m intelligence resume --run-id <id> --accept --by "<Name>"`) rather than a nonfunctional browser approval form.
  - **Write (`engine: "run_manuscript"`):** `{ engine: "run_manuscript", config: "development" | "manuscript", backend: "stub" | "gemini", researchFolder?: string, requestId: string, maxUsd?: number, execute: boolean }`. Supports prepared materials folder intake and displays clear blocking reasons when inputs or approvals are missing.
- **Host `studioClient` Integration:** When `src/studioClient/` lands, the host imports `{ studioClient, useStudioEvents } from "@/studioClient"` (methods: `preflight(input)`, `startRun(input)` reusing the same `crypto.randomUUID()` per intent, `selectWorkspace(path)`, `snapshot(id)`, `usage(id)` returning `{ entries, totalUsd, inputTokens, outputTokens, billed }`, `control(id, "pause" | "resume" | "cancel")`, `artifactUrl(id, path)`, `pdfUrl(id)`). Offline costs are displayed as estimates with zero billed.
- **SSE Frame Compatibility:** Default stream returns frontend frames (converted via `to_frontend_frame()`). Query `?format=studio` returns raw `studio-event/1` via `studioClient`. When `elapsedMs` is `null`, the client computes elapsed duration from `started_at` (or `timestamp`).
- **Security invariant:** No LLM API key is ever requested, entered, stored in browser storage, logged, or transmitted by the frontend. Credential status is strictly read-only boolean metadata (`configured: boolean`, `source: "publication/.env"`).
- **Scientific integrity invariant:** No fabricated claims, citations, agent execution metrics, or author approvals. Every number, SHA-256 hash, reference, and experiment metric is served from repository artifacts or real backend runs. Isolated dev fixtures (for previewing live states when FastAPI is offline) live exclusively in `publication/frontend/src/fixtures/devFixtures.ts` and are always explicitly labeled `DEV FIXTURE` in the UI.

---

## 2. Transport & Connection Modes

The frontend calls `/api/*` relative to its origin.
- **Live FastAPI mode (`mode: "fastapi"`):** When `VITE_API_BASE_URL` (default `http://127.0.0.1:8000`) responds to `GET /api/health`, the Vite server transparently proxies `/api/*` to FastAPI.
- **Local Repo Bridge mode (`mode: "repo-bridge"`):** When FastAPI is not yet running, the local Node/Vite middleware serves **real read-only repository artifacts** directly from disk (`publication/evidence/*`, `publication/audit/*`, `publication/literature/*`, `publication/reviews/*`, `publication/config/*`, `publication/templates/plos/template.tex`, `publication/runs/*`, and thesis CSV/PNG outputs).

---

## 3. REST API Contract

| Method | Path | Description |
|---|---|---|
| `GET` | `/api/health` | `{ status: "ok", mode: "fastapi" \| "repo-bridge", repoRoot, gitHead, activeProject, capabilities: { sse, compileTex, runControl, multiProject } }` |
| `GET` | `/api/workspace` | Active project metadata, target journal profile (`plos_comp_biol.yaml`), readiness checks, workstream summary, stats. |
| `POST` | `/api/workspace/select` | `{ path: string }` — switch or register another local research workspace folder (FastAPI). |
| `GET` | `/api/files?dir=<relPath>` | Directory listing inside the research project (safe path-confined). |
| `GET` | `/api/files/content?path=<relPath>` | File text preview (Markdown, JSON, CSV, TeX, YAML, Python) or metadata + raw asset URL (`/api/assets?path=...`) for images/PDFs. |
| `GET` | `/api/mind-map` | Parsed `publication/evidence/project_mind_map.json` plus derived graph nodes & edges (including quarantined excluded claims `C15–C18`). |
| `GET` | `/api/claims` | All rows from `publication/evidence/claims_evidence_matrix.csv` + `experiment_manifest.json` SHA-256 provenance. |
| `GET` | `/api/experiments` | All rows from `publication/audit/experiment_status.csv` + available structured datasets. |
| `GET` | `/api/experiments/data/:datasetId` | Real parsed quantitative datasets: `breast-decomposition`, `pdac-headline`, `pdac-calibration`, `decoy-audit`, `spillover-rate`, `neighbour-ablation`. |
| `GET` | `/api/figures` | Parsed `publication/evidence/figure_manifest.csv` with `/api/assets?path=...` image URLs and PLOS compliance issues. |
| `GET` | `/api/literature` | Merged `reference_registry.csv`, `reference_details.json` (with abstracts), and `verified_references.bib`, plus topic/claim link graph. |
| `GET` | `/api/validation` | `plos_editorial_readiness.md` checklist + risks, `evidence_gaps.md`, `reviews/*.md` critiques, claim verification/approval counts, and quarantined claim ledger. |
| `GET` | `/api/models` | `config/prices.yaml`, `config/manuscript.yaml`, `config/development.yaml`, `.env` presence flags (never key values!), and aggregated real `usage.jsonl` spend. |
| `GET` | `/api/manuscript?runId=<id>` | Active manuscript `.tex` content (from latest run or `templates/plos/template.tex`), parsed sections with PLOS word-count limits, `%%FIXED` ranges, `[PENDING]` markers, revision list, and deterministic anti-slop lint findings. |
| `PUT` | `/api/manuscript/draft` | `{ runId?, content }` — saves user edits to a draft buffer (never overwrites `templates/plos/template.tex` or immutable run artifacts; preserves `%%FIXED` blocks). |
| `POST` | `/api/manuscript/compile` | `{ content, runId? }` — compiles LaTeX using local TinyTeX (`-no-shell-escape`), returning `{ ok, pdfUrl, log, errors, warnings, compiledAt }`. |
| `GET` | `/api/runs` | Discovers real run directories under `publication/runs/` with manifest, status, timestamps, token usage, artifacts, and PDF availability. |
| `POST` | `/api/runs` | `{ config: "development" \| "manuscript", backend: "stub" \| "gemini" \| "openai", maxUsd?: number, execute: boolean }` — preflight or launch run (FastAPI; paid runs require all safety gates). |
| `GET` | `/api/programme` | `{ runs: [{ id, name, goal, phase, continues, status, at, outcome, lessons }], satisfied: { experiments?: { topic, at, by, note } } }` — oldest-first incremental research programme chain (`NNN-slug` and legacy timestamp runs). |
| `POST` | `/api/programme/satisfied` | `{ by, topic: "experiments", note }` — human-author-only gate unlocking `draft` phase runs. **Binding rule: no agent may call this endpoint.** |
| `POST` | `/api/runs/:runId/carry-forward` | `{ by, drop: string[], note }` — human-author-only approval of proposed inherited items from `carry_forward.json` (`status: "proposing"`, exit code 4; `drop` lists unticked item IDs). **Binding rule: no agent may call this endpoint.** |
| `POST` | `/api/runs/:runId/control` | `{ action: "pause" \| "resume" \| "cancel" }` — lifecycle control (FastAPI). |
| `GET` | `/api/runs/:runId/dialogue` | `{ messages: DialogueMessage[], waiting: boolean, ask: string }` — author conversation thread at pause (`dialogue.jsonl`). |
| `POST` | `/api/runs/:runId/dialogue` | `{ by, text, about? }` — appends author instruction/question and returns stored message plus any immediate engine `answer`. |
| `POST` | `/api/runs/:runId/decision` | `{ by, decision: "accept" \| "revise", note }` — human-author-only decision (`source: "web"`); returns 409 if run is no longer waiting. **Binding rule: no agent may call `POST /decision`.** |
| `GET` | `/api/runs/:runId/artifact?path=...` | Serves run artifacts (`dossier.md`, `missing_experiments.json`, `experiments.json`, `criticisms.json`) including verbatim stopping criteria. |
| `GET` | `/api/runs/:runId/usage` | Parsed `usage.jsonl` entries + cumulative USD spend and token breakdown. |
| `GET` | `/api/runs/:runId/pdf` | Serves compiled `manuscript.pdf` for the run or latest draft build. |

---

## 4. Real-Time Agent Telemetry Stream (SSE)

Endpoint: `GET /api/runs/:runId/events` (`text/event-stream`, supports `Last-Event-ID` reconnection).

Each event frame emits:

```json
{
  "id": "evt_000142",
  "timestamp": "2026-12-25T22:30:14.220Z",
  "runId": "run_20261225_223000",
  "wave": 3,
  "stage": "draft_results",
  "agent": "ResultsAgent",
  "section": "Results",
  "status": "running",
  "elapsedMs": 14200,
  "summary": "Drafting tumour-level PDAC cohort results anchored to C08-C10.",
  "tool": "render_evidence_pack",
  "artifactPath": "publication/runs/run_20261225_223000/sections/results.tex",
  "blocker": null,
  "usage": { "inputTokens": 4820, "outputTokens": 1240, "usd": 0.044 }
}
```

Valid `status` values: `"queued" | "running" | "paused" | "waiting_approval" | "completed" | "failed" | "skipped"`.

No private chain-of-thought or secrets are ever emitted; `summary` contains only safe, factual activity summaries.
