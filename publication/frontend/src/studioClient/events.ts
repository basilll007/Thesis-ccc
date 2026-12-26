import type { StudioEvent } from "../live";
import { runPath } from "./requests.ts";

export type StreamState = "connecting" | "connected" | "retrying" | "waiting" | "closed" | "error";

export interface StreamHandlers {
  event: (event: StudioEvent) => void;
  state: (state: StreamState, message?: string) => void;
}

const terminal = new Set(["run.finished", "run.failed", "run.stopped"]);
const staleMs = 30_000;

class ContractError extends Error {}

// Use fetch so reconnects can explicitly send Last-Event-ID, including after
// a heartbeat timeout. A plain EventSource cannot set that header on recreation.
export function streamStudioEvents(runId: string, handlers: StreamHandlers, after = 0, waiting = false) {
  const url = runPath(runId) + "/events?format=studio";
  let cursor = after;
  let stopped = false;
  let delay = 1000;
  let timer: ReturnType<typeof setTimeout>;
  let controller: AbortController;

  function stop() {
    stopped = true;
    clearTimeout(timer);
    controller.abort();
  }

  function deliver(data: string) {
    let event: StudioEvent & { schema?: string };
    try {
      event = JSON.parse(data);
    } catch {
      throw new ContractError("Unreadable event from FastAPI. Check the stream format.");
    }
    if (event?.schema !== "studio-event/1" || event.run_id !== runId ||
        !Number.isSafeInteger(event.seq) || typeof event.event_id !== "string" ||
        typeof event.ts !== "string" || typeof event.type !== "string") {
      throw new ContractError("Expected studio-event/1 for the selected run. Check the API version.");
    }
    if (event.seq <= cursor) return;
    if (event.seq !== cursor + 1) throw new Error("Missing run events");
    cursor = event.seq;
    delay = 1000;
    handlers.event(event);
    if (event.type === "run.waiting") {
      waiting = true;
      handlers.state("waiting");
    } else if (waiting && event.type !== "heartbeat") {
      waiting = false;
      handlers.state("connected");
    }
    if (terminal.has(event.type)) {
      stop();
      handlers.state("closed");
    }
  }

  async function connect() {
    controller = new AbortController();
    const watchdog = () => {
      clearTimeout(timer);
      timer = setTimeout(() => controller.abort(), staleMs);
    };
    watchdog();
    try {
      const headers = new Headers({ Accept: "text/event-stream" });
      if (cursor) headers.set("Last-Event-ID", String(cursor));
      const response = await fetch(url, { signal: controller.signal, headers, cache: "no-store" });
      if (stopped) return;
      if (!response.ok) {
        if (response.status >= 500 || response.status === 429) throw new Error("Unavailable");
        throw new ContractError("Cannot open this run (HTTP " + response.status + "). Refresh run history.");
      }
      if (!response.body || !response.headers.get("content-type")?.startsWith("text/event-stream")) {
        throw new ContractError("No live event stream. Check the FastAPI connection.");
      }
      handlers.state(waiting ? "waiting" : "connected");
      const reader = response.body.pipeThrough(new TextDecoderStream()).getReader();
      let pending = "";
      let data: string[] = [];
      while (!stopped) {
        const chunk = await reader.read();
        if (stopped || chunk.done) break;
        pending += chunk.value;
        const lines = pending.split(/\r?\n/);
        pending = lines.pop()!;
        for (const line of lines) {
          if (line.startsWith("data:")) data.push(line.slice(5).trimStart());
          if (!line && data.length) {
            deliver(data.join("\n"));
            if (stopped) return;
            data = [];
            watchdog();
          }
        }
      }
    } catch (error) {
      if (stopped) return;
      if (error instanceof ContractError) {
        stop();
        handlers.state("error", error.message);
        return;
      }
    }
    if (stopped) return;
    clearTimeout(timer);
    controller.abort();
    // The server may end the stream while a human considers the framing.
    // Replay from that cursor occasionally, without issuing a control request.
    if (waiting) {
      timer = setTimeout(connect, 30_000);
      return;
    }
    handlers.state("retrying", "Lost contact with FastAPI. Reconnecting from the last event…");
    timer = setTimeout(connect, delay);
    delay = Math.min(15_000, delay * 2);
  }

  handlers.state("connecting");
  void connect();
  return stop;
}
