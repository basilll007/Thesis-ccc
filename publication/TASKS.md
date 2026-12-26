# Tasks

Status: `todo`, `doing`, `review`, `done`, `blocked`. The owner updates their own rows.

## Engine (Claude)
| ID | Task | Status |
|---|---|---|
| E0 | Contracts, `AGENTS.md`, `PROJECT_CONTEXT.md`, this file | done |
| E1 | Persistent research memory (SQLite, full-text search, staleness by content hash) | done |
| E2 | Recursive repository analysis, incremental | done |
| E3 | Knowledge graph with `trace` and `impact` | done |
| E4 | Experiment selection and ranking of missing experiments | done |
| E5 | Literature investigation loop and citation verification | done |
| E6 | Scientific criticism (rules, existing reviews, cross-provider model) | done |
| E7 | Framing with evidence gates and author decision point | done |
| E8 | OpenAI and Gemini behind one metered, capped client | done |
| E9 | LangGraph engine, events, command line, offline tests | done |

## Product (Codex, taken over by Claude on 2026-12-25 when Codex reached its usage limit)
| ID | Task | Source | Status |
|---|---|---|---|
| X1 | Literature adapters, `intelligence/sources/` | Codex worker | done |
| X2 | Review of the engine by a second agent: 12 findings, 11 fixed | Claude reviewer | done |
| X3 | CLI and FastAPI, `studio/` | Codex `76b8d09`, plus fixes in the main checkout | done |
| X4 | Validation of accepted framings, `studio/views.py` | Claude | done |
| X5 | Typed client and integration tests, `frontend/src/studioClient`, `frontend/e2e/studio` | Codex `b8075a3` | done |
| X6 | LaTeX editor, `studio_editor/`, `frontend/src/editor` | Codex `da59798` | done |
| X7 | Live agent panel, `frontend/src/live` | Claude worker `0ee0c90` | done |
| X8 | Whole app against the real backend: build, type check, tests, and browser QA across all 8 views in both themes, no console errors | Antigravity | done |

## Needs the author
| ID | Decision or action |
|---|---|
| A1 | Paste keys into `.env` (created), set the two confirmations there, and choose a spending limit |
| A2 | Restore `raw_materials/` on this machine |
| A3 | Approve claims C01-C14 with `scripts/validate_evidence.py --approve` |
| A5 | Commit the untracked BioPaperStudio files so that worktrees can see them |
| A6 | Correct the withdrawn hypoxia statements in `../FINDINGS.md` |

## Contract changes
- 2026-12-25: run snapshots for Frame gained `framing` (state, dossier, reason, nextSteps). Offline Frame accepts `literature: online`.
- 2026-12-25: one frontend. `frontend/` is the app; Codex and the live worker deliver `src/live`, `src/editor`, `src/studioClient` and `e2e/studio` into it. Accepted by Codex.
- 2026-12-25: `intelligence/1` and `studio-event/1` created. Added `run.waiting` and status `waiting` to the event schema proposed by the contract worker.

## Independent review of the engine (X2), 2026-12-26

A second agent reviewed `intelligence/` cold, read-only. Twelve findings; eleven are fixed, including every one that
could change a scientific conclusion, lose money or stop a run. Each fix is in the file named.

| # | Defect | Fix |
|---|---|---|
| 1 | `baseline` left model-raised high-severity criticisms out of Limitations, which `gate` then required: the first live run would abort at framing, after the spend, blaming `config/intelligence.yaml` | `framing.py`: high-severity criticisms are stated whoever raised them; a review heading that breaks a wording rule becomes a neutral pointer instead of killing the run |
| 2 | `framing.json` was not pinned between the author interrupt and publish; a config change under a waiting run went unnoticed | `engine.py`: `framing.sha` written at the gate, compared at resume and at publish; the config hash is re-checked at resume |
| 3 | Prefix matching gave a folder-level experiment the claims of every experiment beneath it, as `basis: registry` (E03 was credited with C02, C04, C06, C07) | `experiments.py` `claims_by_experiment`: a claim belongs to the most specific experiment only; claims an experiment merely ran are recorded separately as `ran_for` |
| 4 | OpenAI reasoning tokens share `max_output_tokens`, so a truncated answer retried identically and was billed twice; `r.usage` is `None` on an incomplete response | `llm.py`: budget raised once on truncation with a shorter-answer instruction, backoff between attempts, and a missing usage block charges the worst case instead of recording a paid call as free |
| 5 | A torn usage row (interrupt mid-call) made every later resume crash with `KeyError: 'usd'` | `scripts/run_manuscript.py`: the row reads as zero cost, so the run stays resumable |
| 6 | The dossier headed a discarded proposal's faults "Unresolved objections to this framing" | `engine.py`: objections carry whose they are, and the dossier says so |
| 7 | A model proposal replaced every interpretation sentence, so an author's own interpretation could vanish | `framing.py`: the model may reword or add an interpretation, never delete one |
| 8 | The once-only Results check skipped supplement claims, so a config edit could print a result twice unnoticed | `framing.py`: no eligible claim may appear twice; a main claim must appear exactly once |
| 9 | `R-no-claim` fired for experiments whose script produced a claim (E01) | `critic.py`: a claim's producing script counts as resting on the experiment |

| 12 | The unit check compared "tumour" against a claim written "tumor" and failed spuriously | `framing.py`: both sides normalised |
| — | `to_idea`, the file the writers read, named references without saying none had been read | `framing.py`: each key now carries what it has been checked for |

Not fixed, by judgement: #10 (duplicate decision row on a second resume — the first is now only written when the
engine takes the decision), #11 (roles are re-matched to the keys present at resume; a provider lost mid-run still
degrades to deterministic, with a note), #12 (nit).

## Author dialogue and stopping criteria, 2026-12-26

| Task | Who | State |
|---|---|---|
| `dialogue.jsonl` store, free offline answers, `say`/`dialogue`/`dismiss` CLI | Claude Code | done |
| Criticism materiality, dedupe by source, dismissals that persist across runs | Claude Code | done |
| Experiment portfolio: smallest set that answers something new, explicit stop reason | Claude Code | done |
| `stop_reasons.json` for every loop, rendered in the dossier | Claude Code | done |
| `GET/POST /api/runs/{id}/dialogue`, `POST /api/runs/{id}/decision` | Claude Code | done |
| Author conversation panel, decision controls, portfolio and criticism views | Antigravity | done |

**Binding rule: no agent calls `POST /api/runs/{id}/decision`, or `resume --accept/--revise`.** Tests exercise
the rejection paths only. Approval is the author's own act, by the same principle as
`validate_evidence.py --approve`.

## Runs as a programme, 2026-12-26

| Task | Who | State |
|---|---|---|
| Readable ordered ids `NNN-slug`, goal and phase on every run | Claude Code | done |
| Lineage, `carry_forward.json`, the start gate (`proposing`, exit 4) | Claude Code | done |
| `outcome.json` with structured lessons on every terminal state | Claude Code | done |
| Lessons applied by the next run, each change written into the notes | Claude Code | done |
| `GET /api/programme`, `POST /carry-forward`, `POST /programme/satisfied`, `carry`/`history`/`satisfied` CLI | Claude Code | done |
| Launch form with name, goal, continues-from and phase | Antigravity | sent |
| Programme timeline, carry-forward dialog, outcome panel, satisfied control | Antigravity | sent |

**Author-only, binding on every agent: `carry`, `satisfied`, and any decision endpoint.** The engine proposes
an inheritance and never approves one; it reports on the experiments and never declares them settled.
