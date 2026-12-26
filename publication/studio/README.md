# Local Studio backend

From publication/ install the pipeline and intelligence dependencies according to AGENTS.md, then install studio/requirements.txt in that same Python 3.11 environment. Run the bootstrap readiness check before use. The supervisor requires POSIX process groups and file locks.

```sh
python scripts/bootstrap.py --check
python -m studio serve --port 8000
python -m studio preflight --request request.json
python -m studio run --request request.json
python -m studio status --run-id RUN_ID
python -m pytest studio -q
```

The service binds to 127.0.0.1. Use the local frontend proxy. Keep it off public networks. The CLI run command launches asynchronously. Check status for the outcome. Use a different requestId for each new intent and reuse that ID for retries.

Frame uses the current thesis checkout. This request runs offline without literature network calls.

```json
{"engine":"intelligence","backend":"offline","literature":"off","requestId":"frame-01"}
```

Write uses the prepared folder. Replace the example path with the absolute path in your checkout. An exact copy of the fixture also works with reference_details.json copied from its parent into the prepared folder.

```json
{"engine":"run_manuscript","config":"development","backend":"stub","researchFolder":"/absolute/path/to/publication/tests/fixtures/raw_materials","requestId":"write-01"}
```

Prepared manuscript folders contain idea_sparse.md, experimental_log.md, figures/ including info.json, reference_details.json and references.bib. The materials must match verified thesis evidence and references. Only unchanged git-tracked inputs are eligible for paid use. The ignored raw_materials tree is ineligible for disclosure. Live Frame and Gemini Write require a positive maxUsd, an explicit requestId and external credential and disclosure configuration. No HTTP request accepts credentials or approvals. Engine exit 3 maps to waiting_approval. Only the author can decide using the intelligence CLI. Studio resume only continues a paused local process.

## HTTP

- GET /api/health and POST /api/workspace/select with {"path":"..."} select a local folder. An explicit request folder takes priority.
- POST /api/preflight or POST /api/runs with execute false returns ready, blockers, notes and estimate. POST /api/runs with execute true returns runId and run_id. Blocked execution or an occupied runner returns 409.
- GET /api/runs returns {runs} with frontend frames. GET /api/runs/{id} includes raw events, last_seq, usage, artifacts, claims and citations.
- GET /api/runs/{id}/events streams frontend frames. Add ?format=studio for studio-event/1. The larger of Last-Event-ID and after is the exclusive sequence cursor.
- POST /api/runs/{id}/control accepts action pause, resume or cancel. GET /api/runs/{id}/usage reports entries, totalUsd, inputTokens, outputTokens and billed. Offline billed is false. Costs are counted against cap and are estimates.
- GET /api/runs/{id}/citations, /artifact?path=RUN_RELATIVE_PATH and /pdf read that run. Installing studio_editor mounts the manuscript aliases and /api/runs/{id}/editor routes.

SQLite under runs/ stores requests, status and events. The detached supervisor holds an exclusive lease through execution and bounds engine time at one hour including pauses. On restart, absent supervisors leave an interrupted record. No automatic paid retries occur. Run outputs live under runs/intelligence, runs/smoke_test or runs/v001. Keep one database per checkout. STUDIO_DB is reserved for isolated tests.
