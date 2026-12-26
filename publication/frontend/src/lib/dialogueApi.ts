import type {
  DecisionRequest,
  DialogueAbout,
  DialogueMessage,
  DialogueResponse,
  PostDialogueResponse,
} from "@/types/research";

function runBase(runId: string): string {
  if (!runId || runId === "." || runId === "..") {
    throw new Error("Choose a run first.");
  }
  return `/api/runs/${encodeURIComponent(runId)}`;
}

async function parseError(res: Response, fallback: string): Promise<string> {
  try {
    const data = await res.json();
    const detail = data?.detail ?? data?.error ?? data?.message;
    if (typeof detail === "string" && detail.trim()) return detail;
    if (Array.isArray(detail)) {
      return detail.map((d: any) => d?.msg ?? d?.message ?? String(d)).join(" · ");
    }
  } catch {
    // keep fallback
  }
  return fallback;
}

export function normalizePostDialogue(res: PostDialogueResponse): DialogueMessage[] {
  if (Array.isArray(res.messages) && res.messages.length > 0) {
    return res.messages;
  }
  const out: DialogueMessage[] = [];
  const primary = res.message ?? res.stored;
  if (primary && typeof primary.seq === "number") {
    out.push(primary);
  } else if (typeof res.seq === "number" && typeof res.text === "string") {
    out.push({
      seq: res.seq,
      at: res.at ?? new Date().toISOString(),
      role: res.role ?? "author",
      kind: res.kind ?? "note",
      by: res.by,
      text: res.text,
      about: res.about ?? "",
    });
  }
  if (res.answer && typeof res.answer.seq === "number") {
    out.push(res.answer);
  }
  return out;
}

export const dialogueApi = {
  async getDialogue(runId: string, signal?: AbortSignal): Promise<DialogueResponse> {
    const res = await fetch(`${runBase(runId)}/dialogue`, {
      cache: "no-store",
      signal,
    });
    if (res.status === 404) {
      return { messages: [], waiting: false, ask: "" };
    }
    if (!res.ok) {
      throw new Error(await parseError(res, `Failed to load dialogue (HTTP ${res.status}).`));
    }
    const data = (await res.json()) as Partial<DialogueResponse>;
    return {
      messages: Array.isArray(data.messages) ? data.messages : [],
      waiting: Boolean(data.waiting),
      ask: typeof data.ask === "string" ? data.ask : "",
    };
  },

  async postDialogue(
    runId: string,
    body: { by: string; text: string; about?: DialogueAbout }
  ): Promise<DialogueMessage[]> {
    const res = await fetch(`${runBase(runId)}/dialogue`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      cache: "no-store",
      body: JSON.stringify(body),
    });
    if (!res.ok) {
      throw new Error(await parseError(res, `Failed to send message (HTTP ${res.status}).`));
    }
    const data = (await res.json()) as PostDialogueResponse;
    return normalizePostDialogue(data);
  },

  async postDecision(runId: string, body: DecisionRequest): Promise<Record<string, unknown>> {
    const res = await fetch(`${runBase(runId)}/decision`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      cache: "no-store",
      body: JSON.stringify(body),
    });
    if (res.status === 409) {
      throw new Error("This run is no longer waiting.");
    }
    if (!res.ok) {
      throw new Error(await parseError(res, `Decision request failed (HTTP ${res.status}).`));
    }
    return (await res.json()) as Record<string, unknown>;
  },

  async getRunArtifactJson<T>(runId: string, artifactPath: string, signal?: AbortSignal): Promise<T | null> {
    const url = `${runBase(runId)}/artifact?${new URLSearchParams({ path: artifactPath })}`;
    const res = await fetch(url, { cache: "no-store", signal });
    if (res.status === 404) return null;
    if (!res.ok) {
      throw new Error(await parseError(res, `Failed to read ${artifactPath} (HTTP ${res.status}).`));
    }
    return (await res.json()) as T;
  },
};
