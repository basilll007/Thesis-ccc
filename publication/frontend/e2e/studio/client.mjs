import { test } from "node:test";
import assert from "node:assert/strict";
import { setImmediate } from "node:timers/promises";
import { streamStudioEvents } from "../../src/studioClient/events.ts";
import { studioClient } from "../../src/studioClient/requests.ts";

test("only explicit launch executes, preserving the checked folder and request ID", async t => {
  const calls = [];
  t.mock.method(globalThis, "fetch", async (url, init) => {
    calls.push([url, JSON.parse(init.body)]);
    return Response.json({ ready: true, runId: "sample" });
  });
  const run = { engine: "run_manuscript", config: "development", backend: "stub", researchFolder: "/folder", requestId: "one" };
  await studioClient.preflight({ ...run, execute: true, unknown: "not transmitted" });
  await studioClient.startRun(run);
  const frame = { engine: "intelligence", backend: "offline", requestId: "two" };
  await studioClient.preflight(frame);
  await assert.rejects(studioClient.startRun({ ...run, backend: "gemini" }), /limit/);
  await assert.rejects(studioClient.startRun({ ...frame, backend: "live", maxUsd: Infinity }), /limit/);
  await assert.rejects(studioClient.startRun({ ...run, researchFolder: "" }), /folder/);
  assert.deepEqual(calls, [
    ["/api/runs", { ...run, execute: false }],
    ["/api/runs", { ...run, execute: true }],
    ["/api/runs", { ...frame, literature: "off", execute: false }],
  ]);
});

test("FastAPI validation details are actionable", async t => {
  t.mock.method(globalThis, "fetch", async () =>
    Response.json({ detail: [{ msg: "Choose an existing folder" }] }, { status: 422 }));
  await assert.rejects(studioClient.selectWorkspace("/missing"), /existing folder/);
});

function frame(seq, type, run_id = "example") {
  return "id: " + seq + "\r\ndata: " + JSON.stringify({
    schema: "studio-event/1", seq, type, run_id, event_id: run_id + ":" + seq,
    ts: new Date().toISOString(), summary: "Test ✓",
  }) + "\r\n\r\n";
}

function sse(...frames) {
  return new Response(new ReadableStream({
    start(controller) {
      for (const byte of new TextEncoder().encode(frames.join(""))) {
        controller.enqueue(Uint8Array.of(byte));
      }
      controller.close();
    },
  }), { headers: { "Content-Type": "text/event-stream; charset=utf-8" } });
}

test("replays after a dropped connection without duplicates or skipped events", {timeout: 6000}, async t => {
  const cursors = [], states = [], events = [];
  t.mock.method(globalThis, "fetch", async (url, init) => {
    assert.equal(url, "/api/runs/example/events?format=studio");
    cursors.push(init.headers.get("Last-Event-ID"));
    return cursors.length === 1
      ? sse(frame(1, "run.started"), frame(3, "run.waiting"))
      : sse(frame(1, "run.started"), frame(2, "agent.finished"), frame(3, "run.finished"));
  });
  await new Promise(resolve => {
    const stop = streamStudioEvents("example", {
      event: event => events.push(event),
      state: state => {
        states.push(state);
        if (state === "closed") resolve();
      },
    });
    t.after(stop);
  });
  assert.deepEqual(cursors, [null, "1"]);
  assert.deepEqual(events.map(e => e.seq), [1, 2, 3]);
  assert.equal(events[0].summary, "Test ✓");
  assert.deepEqual(states, ["connecting", "connected", "retrying", "connected", "closed"]);
});

test("rejects a stream for another run", {timeout: 2000}, async t => {
  t.mock.method(globalThis, "fetch", async () => sse(frame(1, "run.started", "other")));
  const events = [];
  await new Promise(resolve => {
    const stop = streamStudioEvents("example", {
      event: event => events.push(event),
      state: state => { if (state === "error") resolve() },
    });
    t.after(stop);
  });
  assert.deepEqual(events, []);
});

test("waits for an external author decision and reattaches without issuing any control action", async t => {
  t.mock.timers.enable({ apis: ["setTimeout"] });
  const requests = [], events = [], states = [];
  t.mock.method(globalThis, "fetch", async (url, init) => {
    requests.push([url, init.method ?? "GET", init.headers.get("Last-Event-ID")]);
    if (requests.length === 1) return sse(frame(1, "run.waiting"));
    if (requests.length === 2) return sse();
    return sse(frame(2, "run.started"), frame(3, "run.finished"));
  });
  const stop = streamStudioEvents("example", {
    event: event => events.push(event.type),
    state: state => states.push(state),
  });
  t.after(stop);
  await setImmediate();
  t.mock.timers.tick(29_999);
  assert.equal(requests.length, 1);
  assert.equal(states.at(-1), "waiting");
  t.mock.timers.tick(1);
  await setImmediate();
  assert.equal(states.at(-1), "waiting");
  t.mock.timers.tick(30_000);
  await setImmediate();
  t.mock.timers.tick(60_000);
  assert.deepEqual(requests, [null, "1", "1"].map(cursor =>
    ["/api/runs/example/events?format=studio", "GET", cursor]));
  assert.deepEqual(events, ["run.waiting", "run.started", "run.finished"]);
  assert.equal(states.at(-1), "closed");
});
