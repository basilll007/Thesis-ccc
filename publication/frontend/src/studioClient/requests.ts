import type { RunSummary, UsageEntry } from "@/types/research";
import type { StudioEvent } from "../live";

export type RunRequest = {
  requestId: string;
  maxUsd?: number;
} & ({
  engine: "intelligence";
  backend: "offline" | "live";
  literature?: "off" | "cached" | "online";
  researchFolder?: string;
} | {
  engine: "run_manuscript";
  config: "development" | "manuscript";
  backend: "stub" | "gemini";
  researchFolder: string;
});

/** Set by the server for Frame runs. "accepted" means the decision's hash matches the current framing. */
export interface FramingState {
  state: "none" | "proposed" | "accepted" | "invalid";
  artifact?: string;
  dossier?: string | null;
  reason?: string;
  by?: string;
  at?: string;
  writerInput?: string | null;
  nextSteps?: string[];
}

export interface RunSnapshot extends Omit<RunSummary, "events" | "status"> {
  framing?: FramingState;
  run_id: string;
  engine: RunRequest["engine"];
  status: string;
  backend: string;
  events: StudioEvent[];
  artifacts: string[];
  last_seq: number;
  max_usd: number | null;
  claims: Record<string, string>[];
  citations: Record<string, unknown>[];
}

export interface Preflight {
  ready: boolean;
  blockers: Array<{ code: string; message: string; owner: string }>;
  notes: string[];
  estimate?: { calls: number; expected_usd: number; ceiling_usd: number } | null;
}

export interface RunUsage {
  entries: UsageEntry[];
  totalUsd: number;
  inputTokens: number;
  outputTokens: number;
  billed: false | null;
}

export function runPath(id: string) {
  if (!id || id === "." || id === "..") throw new Error("Choose a run first.");
  return "/api/runs/" + encodeURIComponent(id);
}

// lib/api.ts owns read-only repository requests. These endpoints require FastAPI
// and surface its validation details without including the submitted materials.
async function request<T>(url: string, body?: object): Promise<T> {
  const response = await fetch(url, {
    cache: "no-store",
    signal: AbortSignal.timeout(120_000),
    ...(body && {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    }),
  });
  const data = await response.json().catch(() => null);
  if (!response.ok || !data) {
    const detail = data?.detail ?? data?.error;
    const reason = Array.isArray(detail)
      ? detail.map(item => item.msg ?? item.message).join(" · ")
      : typeof detail === "string" ? detail : detail?.message ??
        detail?.blockers?.map((item: {message: string}) => item.message).join(" · ");
    throw new Error(reason || "Check the FastAPI connection (HTTP " + response.status + ").");
  }
  return data;
}

function payload(input: RunRequest, execute: boolean) {
  const { engine, backend, maxUsd, researchFolder, requestId } = input;
  if (!requestId) throw new Error("Create a request ID before checking this run.");
  if ((backend === "live" || backend === "gemini") &&
      (maxUsd == null || !Number.isFinite(maxUsd) || maxUsd <= 0)) {
    throw new Error("Specify a positive USD spending limit before requesting a paid run.");
  }
  const common = { engine, backend, maxUsd, researchFolder, requestId, execute };
  if (input.engine === "intelligence") return { ...common, literature: input.literature ?? "off" };
  if (input.engine !== "run_manuscript") throw new Error("Choose Frame or Write.");
  if (!researchFolder?.trim()) throw new Error("Choose a prepared materials folder.");
  return { ...common, config: input.config };
}

export const studioClient = {
  selectWorkspace: (path: string) => request<{path: string}>("/api/workspace/select", { path }),
  preflight: async (input: RunRequest) => request<Preflight>("/api/runs", payload(input, false)),
  startRun: async (input: RunRequest) => {
    const result = await request<{runId: string} | Preflight>("/api/runs", payload(input, true));
    if ("runId" in result && result.runId) return result;
    throw new Error(("blockers" in result && result.blockers?.map(b => b.message).join(" · ")) ||
      "No run ID received. Check run history before retrying.");
  },
  snapshot: (id: string) => request<RunSnapshot>(runPath(id)),
  control: (id: string, action: "pause" | "resume" | "cancel") =>
    request<{runId: string; accepted: boolean}>(runPath(id) + "/control", { action }),
  usage: (id: string) => request<RunUsage>(runPath(id) + "/usage"),
  artifactUrl: (id: string, path: string) => runPath(id) + "/artifact?" + new URLSearchParams({ path }),
  pdfUrl: (id: string) => runPath(id) + "/pdf",
};
