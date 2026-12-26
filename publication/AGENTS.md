# Agent guide for publication/

Read this, then `PROJECT_CONTEXT.md` (the science) and `TASKS.md` (who is doing what). `CLAUDE.md` holds the evidence and safety rules; they apply to every agent, not only Claude.

## Before you change anything
```
uv venv publication/.venv --python 3.11
uv pip install --python publication/.venv/bin/python --only-binary :all: \
  -r publication/paper-orchestra/requirements.txt 'pymupdf<2' 'pymupdf4llm<2' \
  pyyaml pytest pytest-xdist -r publication/intelligence/requirements.txt -r publication/studio/requirements.txt
publication/.venv/bin/python publication/scripts/bootstrap.py --check     # must print READY
```
PyMuPDF 2.x has no Intel macOS wheel; without the cap the install compiles MuPDF from source. Do not install into the shared `paper_orchestra` conda env.

## Ownership
Edit only paths you own. To change someone else's, ask them.

| Path | Owner |
|---|---|
| `intelligence/**` except `sources/`, plus `config/intelligence.yaml`, `AGENTS.md`, `PROJECT_CONTEXT.md`, `TASKS.md` | Claude (engine lead) |
| `intelligence/sources/**`, `intelligence/tests/test_sources.py` | Claude, taken over from Codex |
| `frontend/**`, `docs/FRONTEND_API_CONTRACT.md` (the one app) | Antigravity, except the four folders below |
| `frontend/src/live/**` (agent panel, timeline) | Claude live worker, `studio-live` |
| `frontend/src/editor/**`, `studio_editor/**` (LaTeX editor, PDF preview) | Claude, taken over from Codex |
| `frontend/src/studioClient/**`, `frontend/e2e/studio/**` | Claude, taken over from Codex |
| `studio/**` (CLI and FastAPI) | Claude, taken over from Codex |
| `scripts/**`, `config/**` (existing), `evidence/**`, `reviews/**`, `raw_materials/**` | The author. Import and read; do not edit without asking |
| `paper-orchestra/**` | Upstream, pinned, never edited |

## Interfaces
- **Python types:** `intelligence/contracts.py`. It is the only module other components should import, apart from `intelligence.engine.run/resume/status`.
- **Command line:** from `publication/`, `python -m intelligence run|resume|status|trace|impact|search|memory`.
- **Python:** `engine.run(run_id=None, backend="offline"|"live", literature="online"|"cached"|"off", max_usd=None)`, `engine.resume(run_id, decision=None|"accept"|"revise", by="", note="", max_usd=None)`, `engine.status(run_id)`. All return `{run_id, run_dir, status, exit_code, blockers, notes, pending, last_seq}`. `run` and `resume` block, so call them from a subprocess or worker thread. It analyses this repository only; there is no folder argument.
- **Run directory:** `runs/intelligence/<run_id>/` with `run_manifest.json`, `events.jsonl`, `usage.jsonl` and the artifacts listed in the manifest.
- **Events:** append-only `events.jsonl`, schema `studio-event/1` (the `Event` model). `seq` is gap-free, so serve it as the SSE `id` and replay `seq > Last-Event-ID`. `contracts.to_frontend_frame()` converts to the frontend contract's frame. Elapsed time is computed by the client from `started_at`.
- **Exit codes:** 0 complete, 1 failed or stopped, 2 blocked by preflight, 3 waiting for an author decision.

## Rules that are easy to break
1. A result is stated only through a claim in `scripts/claims.py`. Excluded claims C15-C18 never enter a framing.
2. Only a human author approves: neither `validate_evidence.py --approve` nor `intelligence resume --accept` is ever run by an agent.
3. No paid call without the user's explicit spending limit (`--max-usd`). Every model call goes through `intelligence/llm.py`, which reuses `MeteredClient`.
4. Keys live in `publication/.env` only. Never print, log, request or commit one. A UI must not accept one.
5. The repository is public. Only git-tracked content may be sent to a model; `Papers/` and patient-level data never.
6. An outage is reported as an outage, never as "no literature found". A lexical match is never reported as support.
7. Requests to outside services carry no name, e-mail or project title.

## Author dialogue at a pause, and stopping criteria (agreed 2026-12-26)

The engine stops at one place: `author`. While a run is `waiting`, the author may hold a conversation with it,
then accept or ask for a revision. Claude Code owns the engine, the store and the API below; Antigravity owns
every pixel of it.

### Conversation store

`runs/<id>/dialogue.jsonl`, append-only, one JSON object per line, gap-free `seq` from 1:

```json
{"seq": 3, "at": "2026-12-26T09:12:04", "role": "author", "kind": "note",
 "by": "A. Author", "text": "...", "about": "framing"}
```

`role`: `author` | `engine`. `kind`: `note` (free instruction), `question` (author asks),
`answer` (engine answers, offline and free), `decision` (accept or revise, mirrored from `decision.json`).
`about`: `framing` | `experiments` | `criticisms` | `references` | `""`.

### API, all local-only, all additive

| Method | Path | Body | Returns |
|---|---|---|---|
| `GET` | `/api/runs/{id}/dialogue` | — | `{messages: Message[], waiting: bool, ask: string}` |
| `POST` | `/api/runs/{id}/dialogue` | `{by, text, about?}` | the stored message, plus any immediate `answer` |
| `POST` | `/api/runs/{id}/decision` | `{by, decision: "accept"\|"revise", note}` | run snapshot after resume |

`POST /decision` requires a non-empty `by` and, for `revise`, a non-empty `note`. The server records
`source: "web"` on the decision. A decision on a run that is not `waiting` returns 409.

**Rule, binding on every agent: no agent may call `POST /decision`. It exists for the author's own hands.**
Claude Code's own tests use the engine directly with a stub, never this endpoint.

### Stopping criteria the UI must show

`dossier.md` and `experiments.json` now separate **recommended** from **deferred**, and say why the engine
stopped. The UI should render the stop reason verbatim rather than inventing one.

## Runs as a programme, not single queries (agreed 2026-12-26)

A run has **one goal** and leaves the next run better equipped. Runs form a chain; memory is what connects them.

### Identity

| Field | Meaning |
|---|---|
| `run_id` | `NNN-slug`, e.g. `004-null-model-at-other-scales`. `NNN` is the next free number in `runs/intelligence/`. |
| `name` | the slug the author typed, or one derived from the goal |
| `goal` | one sentence: what this run is for. Required for a named run. |
| `phase` | `explore` \| `experiment` \| `draft`. The author advances it; the engine never does. |
| `continues` | the `run_id` this one builds on, or `null` for the first |

### The start gate: carry-forward needs approval

A run with `continues` does **no work** until the author approves what it inherits. It writes
`carry_forward.json` and stops with `status: "proposing"`, `exit_code: 4`:

```json
{"from": "003-...", "goal": "...", "proposes": [
  {"kind": "decision",  "id": "003-...", "summary": "accepted framing", "apply": true},
  {"kind": "dismissal", "id": "M9", "summary": "dismissed: answered in the response", "apply": true},
  {"kind": "lesson",    "id": "L2", "summary": "framer failed twice; start on the fallback", "apply": true},
  {"kind": "instruction", "id": "003-...#7", "summary": "lead with the null model", "apply": true}]}
```

`POST /api/runs/{id}/carry-forward {by, apply: [ids], note}` or
`python -m intelligence carry --run-id <id> --by "..." [--drop L2 ...]` approves it and the run proceeds.
Dropping an item is how the author says "do not inherit that".

### Outcome and lessons

Every terminal state writes `outcome.json`: `{goal, reached: bool, what, lessons: [...]}`. A lesson is
`{id, kind, stage, what, do_next}` with `kind` in `model_failure`, `blocked_experiment`, `thin_topic`,
`gate_rejection`, `author_revision`. Lessons persist in `research.db` and are applied by the next run:
a role that failed twice starts on the other provider, a blocked experiment is not recommended again until
its blocker text changes, a thin topic gets another search round, a rejected framing's faults become
constraints, and the author's instructions carry forward.

### Phase, and when drafting starts

`POST /api/programme/satisfied {by, with: "experiments", note}` (CLI: `intelligence satisfied --with
experiments --by "..."`) records that the author is content with the experimental evidence. Only then may a
run be started in phase `draft`. **No agent calls it.** The engine never decides that the science is done.

### Read model

`GET /api/programme` returns `{runs: [{run_id, name, goal, phase, continues, status, outcome, lessons}],
satisfied: {experiments: {...} | null}}`, oldest first.
