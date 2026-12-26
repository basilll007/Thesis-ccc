import type {
  CarryForwardProposal,
  ProgrammePhase,
  ProgrammeResponse,
  RunOutcome,
} from "@/types/research";
import type { Preflight } from "@/studioClient";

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
    if (detail?.blockers && Array.isArray(detail.blockers)) {
      return detail.blockers.map((b: any) => b?.message ?? String(b)).join(" · ");
    }
  } catch {
    // keep fallback
  }
  return fallback;
}

export interface ProgrammeLaunchInput {
  engine: "intelligence";
  backend: "offline" | "live";
  literature: "off" | "cached" | "online";
  researchFolder?: string;
  requestId: string;
  maxUsd?: number;
  name?: string;
  goal: string;
  phase: ProgrammePhase;
  continues?: string | null;
}

function buildProgrammePayload(input: ProgrammeLaunchInput, execute: boolean) {
  if (!input.goal.trim()) {
    throw new Error("Enter a one-sentence goal before starting a run.");
  }
  if (
    input.backend === "live" &&
    (input.maxUsd == null || !Number.isFinite(input.maxUsd) || input.maxUsd <= 0)
  ) {
    throw new Error("Specify a positive USD spending limit before requesting a live run.");
  }
  return {
    engine: "intelligence" as const,
    backend: input.backend,
    literature: input.literature,
    researchFolder: input.researchFolder,
    requestId: input.requestId,
    maxUsd: input.maxUsd,
    name: input.name?.trim() || undefined,
    goal: input.goal.trim(),
    phase: input.phase,
    continues: input.continues || null,
    execute,
  };
}

export const programmeApi = {
  async getProgramme(signal?: AbortSignal): Promise<ProgrammeResponse> {
    const res = await fetch("/api/programme", { cache: "no-store", signal });
    if (res.status === 404) {
      return { runs: [], satisfied: { experiments: null } };
    }
    if (!res.ok) {
      throw new Error(await parseError(res, `Failed to load programme (HTTP ${res.status}).`));
    }
    const data = (await res.json()) as { runs?: any[]; satisfied?: { experiments?: any } };
    const normalizedRuns = (Array.isArray(data.runs) ? data.runs : []).map((r) => {
      const id = String(r.id ?? r.run_id ?? "");
      return {
        ...r,
        id,
        run_id: id,
        lessons: Array.isArray(r.lessons)
          ? r.lessons
          : Array.isArray(r.outcome?.lessons)
          ? r.outcome.lessons
          : [],
      };
    });
    return {
      runs: normalizedRuns,
      satisfied: {
        experiments: data.satisfied?.experiments ?? null,
      },
    };
  },

  async getCarryForward(runId: string, signal?: AbortSignal): Promise<CarryForwardProposal | null> {
    const url = `${runBase(runId)}/artifact?${new URLSearchParams({ path: "carry_forward.json" })}`;
    const res = await fetch(url, { cache: "no-store", signal });
    if (res.status === 404) return null;
    if (!res.ok) {
      throw new Error(await parseError(res, `Failed to load carry_forward.json (HTTP ${res.status}).`));
    }
    return (await res.json()) as CarryForwardProposal;
  },

  async getOutcome(runId: string, signal?: AbortSignal): Promise<RunOutcome | null> {
    const url = `${runBase(runId)}/artifact?${new URLSearchParams({ path: "outcome.json" })}`;
    const res = await fetch(url, { cache: "no-store", signal });
    if (res.status === 404) return null;
    if (!res.ok) {
      throw new Error(await parseError(res, `Failed to load outcome.json (HTTP ${res.status}).`));
    }
    return (await res.json()) as RunOutcome;
  },

  async approveCarryForward(
    runId: string,
    body: { by: string; drop: string[]; note: string }
  ): Promise<Record<string, unknown>> {
    const res = await fetch(`${runBase(runId)}/carry-forward`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      cache: "no-store",
      body: JSON.stringify(body),
    });
    if (res.status === 409) {
      throw new Error("This run is no longer awaiting carry-forward approval.");
    }
    if (!res.ok) {
      throw new Error(await parseError(res, `Carry-forward approval failed (HTTP ${res.status}).`));
    }
    return (await res.json()) as Record<string, unknown>;
  },

  async markExperimentsSatisfied(body: {
    by: string;
    topic: "experiments";
    note: string;
  }): Promise<Record<string, unknown>> {
    const res = await fetch("/api/programme/satisfied", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      cache: "no-store",
      body: JSON.stringify(body),
    });
    if (!res.ok) {
      throw new Error(await parseError(res, `Failed to record satisfaction (HTTP ${res.status}).`));
    }
    return (await res.json()) as Record<string, unknown>;
  },

  async preflightProgrammeRun(input: ProgrammeLaunchInput): Promise<Preflight> {
    const res = await fetch("/api/runs", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      cache: "no-store",
      body: JSON.stringify(buildProgrammePayload(input, false)),
    });
    if (!res.ok) {
      throw new Error(await parseError(res, `Preflight failed (HTTP ${res.status}).`));
    }
    return (await res.json()) as Preflight;
  },

  async startProgrammeRun(input: ProgrammeLaunchInput): Promise<{ runId: string }> {
    const res = await fetch("/api/runs", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      cache: "no-store",
      body: JSON.stringify(buildProgrammePayload(input, true)),
    });
    if (!res.ok) {
      throw new Error(await parseError(res, `Run launch failed (HTTP ${res.status}).`));
    }
    const data = (await res.json()) as { runId?: string; run_id?: string };
    const id = data.runId ?? data.run_id;
    if (!id) throw new Error("No run ID returned from backend.");
    return { runId: id };
  },
};
