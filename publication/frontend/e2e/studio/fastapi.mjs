// Point at the host bridge backed by a local FastAPI instance with an isolated run directory.
// Node 24: STUDIO_API=http://127.0.0.1:5173 node --test e2e/studio/fastapi.mjs
import { test } from "node:test";
import assert from "node:assert/strict";
import { resolve } from "node:path";
import { api } from "../../src/lib/api.ts";
import { studioClient } from "../../src/studioClient/requests.ts";
import { streamStudioEvents } from "../../src/studioClient/events.ts";

const base = new URL(process.env.STUDIO_API ?? "http://127.0.0.1:5173");
assert.equal(base.protocol, "http:");
assert.ok(["127.0.0.1", "localhost", "[::1]"].includes(base.hostname));
const fetchFromNode = globalThis.fetch;
globalThis.fetch = async (path, init) => {
  const response = await fetchFromNode(new URL(path, base), { ...init, redirect: "error" });
  if (path === "/api/runs" && init?.method === "POST") {
    const action = JSON.parse(init.body).execute ? "launch" : "preflight";
    const body = await response.clone().text();
    assert.ok(body.trim(), "Bridge returned an empty " + action + " response");
    assert.match(response.headers.get("content-type") ?? "", /application\/json/);
    assert.ok(Object.keys(JSON.parse(body)).length, "Missing " + action + " fields");
  }
  return response;
};

function replay(id, after, signal, onFirst) {
  return new Promise((resolve, reject) => {
    const events = [];
    const stop = streamStudioEvents(id, {
      event: event => {
        if (!events.length) onFirst?.();
        events.push(event);
      },
      state(state, message) {
        if (state === "error") reject(new Error(message));
        if (state === "closed") resolve(events);
      },
    }, after);
    signal.addEventListener("abort", stop, { once: true });
  });
}

test("FastAPI checks the chosen folder, launches Write once, and replays raw events", {timeout: 180000}, async t => {
  assert.equal((await api.health()).mode, "fastapi");
  const researchFolder = process.env.STUDIO_FIXTURE || resolve(import.meta.dirname, "../../../tests/fixtures/raw_materials");
  const input = {
    engine: "run_manuscript", backend: "stub", config: "development",
    researchFolder, requestId: crypto.randomUUID(),
  };
  const invalid = await studioClient.preflight({
    ...input, requestId: crypto.randomUUID(), researchFolder: researchFolder + "/missing",
  });
  assert.equal(invalid.ready, false);
  assert.ok(invalid.blockers.some(b => b.message));

  const check = await studioClient.preflight(input);
  assert.equal(check.ready, true, JSON.stringify(check.blockers));
  const { runId } = await studioClient.startRun(input);
  assert.ok(runId);
  assert.equal((await studioClient.startRun(input)).runId, runId);
  let firstStatus;
  const events = await replay(runId, 0, t.signal, () => {
    firstStatus = studioClient.snapshot(runId).then(run => run.status, error => error.message);
  });
  assert.equal(await firstStatus, "running", "Expected incremental delivery before the run finished");
  assert.equal(events.at(-1).type, "run.finished");
  assert.ok(events.some(event => event.type === "agent.started" && event.started_at));
  assert.ok(events.some(event => event.type === "agent.finished"));
  const rest = await replay(runId, events.at(-2).seq, t.signal);
  assert.deepEqual(rest, events.slice(-1));
  // Verify the proxy actually forwards the cursor. Client deduplication can
  // otherwise hide a full server replay.
  const raw = await fetch("/api/runs/" + runId + "/events?format=studio", {
    headers: { Accept: "text/event-stream", "Last-Event-ID": String(events.at(-2).seq) },
  });
  assert.deepEqual((await raw.text()).match(/^id: .+$/gm), ["id: " + events.at(-1).seq]);
  const snapshot = await studioClient.snapshot(runId);
  assert.equal(snapshot.run_id, runId);
  assert.equal(snapshot.engine, "run_manuscript");
  assert.deepEqual(snapshot.events, events);
  const summary = (await api.runs()).runs.find(run => run.runId === runId);
  assert.ok(summary.events.some(frame => frame.runId === runId && frame.timestamp));
  const usage = await studioClient.usage(runId);
  assert.equal(usage.billed, false);
  assert.ok(usage.entries.length);
  assert.equal(usage.inputTokens, usage.entries.reduce((n, entry) => n + entry.input, 0));
  const pdf = await fetch(studioClient.pdfUrl(runId));
  assert.equal(pdf.status, 200);
  assert.match(pdf.headers.get("content-type"), /application\/pdf/);
  await pdf.body.cancel();
  assert.ok(snapshot.artifacts.length);
  const artifact = await fetch(studioClient.artifactUrl(runId, snapshot.artifacts[0]));
  assert.equal(artifact.status, 200);
  await artifact.body.cancel();
});

test("Frame preflight returns readiness or actionable blockers without launching", async () => {
  const check = await studioClient.preflight({
    engine: "intelligence", backend: "offline", requestId: crypto.randomUUID(),
  });
  assert.equal(typeof check.ready, "boolean");
  if (!check.ready) assert.ok(check.blockers.some(b => b.message && b.code));
});

test("the evidence map, claims and citations agree with the source registries", async () => {
  const map = await api.mindMap();
  const { claims } = await api.claims();
  const { references } = await api.literature();
  assert.ok(claims.length && references.length && map.workstreams.length);
  for (const item of [...map.claims.main, ...map.claims.supplement]) {
    const claim = claims.find(row => row.claim_id === item.id);
    assert.ok(claim?.evidence_artifact && claim.artifact_sha256);
    assert.notEqual(claim.manuscript_use, "exclude");
  }
  for (const item of map.claims.excluded_do_not_cite) {
    assert.equal(claims.find(row => row.claim_id === item.id)?.manuscript_use, "exclude");
  }
  for (const item of map.verified_references) {
    const citation = references.find(row => row.key === item.key);
    assert.equal(citation?.doi, item.doi);
    assert.equal(citation?.status, item.status);
  }
});
