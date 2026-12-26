import { useEffect, useState } from "react";
import type { StudioEvent } from "../live";
import { streamStudioEvents, type StreamState } from "./events.ts";

export * from "./requests.ts";
export * from "./events.ts";

interface History {
  id: string;
  events: StudioEvent[];
  state: StreamState;
  error?: string;
}

function empty(id: string): History {
  return { id, events: [], state: "connecting" };
}

/** Pass a null run ID while viewing a repo bridge, or to close the stream. */
export function useStudioEvents(runId?: string | null) {
  const id = runId || "";
  const [history, setHistory] = useState(() => empty(id));
  const [retry, setRetry] = useState(0);

  useEffect(() => {
    if (!id) {
      setHistory(empty(""));
      return;
    }
    const current = history.id === id ? history : empty(id);
    setHistory(current);
    return streamStudioEvents(id, {
      state: (state, error) => setHistory(prev => ({ ...prev, state, error })),
      event: event => setHistory(prev => ({ ...prev, events: [...prev.events, event] })),
    }, current.events.at(-1)?.seq, current.state === "waiting");
    // Read the cursor on subscription only. Automatic retries own their cursor.
  }, [id, retry]);

  const { events, state, error } = history.id === id ? history : empty(id);
  return {
    events,
    state,
    error,
    connected: state === "connected" || state === "waiting" || state === "closed",
    reconnect: () => setRetry(n => n + 1),
  };
}
