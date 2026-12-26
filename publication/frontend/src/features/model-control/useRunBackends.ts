import { useEffect, useState } from "react";
import { api } from "@/lib/api";
import type { RunSummary } from "@/types/research";

export type RunBackend = "stub" | "gemini" | "unknown";

/** The writing runner records stub/gemini; the framing engine records offline/live. */
function classify(value: unknown): RunBackend {
  if (value === "stub" || value === "offline") return "stub";
  return value === "gemini" || value === "live" ? "gemini" : "unknown";
}

async function readBackend(run: RunSummary): Promise<RunBackend> {
  if (classify(run.backend) !== "unknown") return classify(run.backend);
  // Bio studio runs live one level down: runs/bio_smoke/<timestamp>-stub/run_manifest.json
  const { entries } = await api.files(run.path);
  const dirs = [run.path, ...entries.filter((e) => e.kind === "directory").map((e) => e.path).sort()];
  for (const dir of dirs) {
    const files = dir === run.path ? entries : (await api.files(dir)).entries;
    if (!files.some((f) => f.name === "usage.jsonl")) continue;
    if (!files.some((f) => f.name === "run_manifest.json")) return "unknown";
    const manifest = JSON.parse((await api.fileContent(`${dir}/run_manifest.json`)).content ?? "{}");
    return classify(manifest.backend ?? manifest.options?.backend);
  }
  return "unknown";
}

/**
 * Backend of each run that recorded usage, read from its run_manifest.json.
 * Stub runs log usage at list prices without spending money, so spend totals must tell them apart.
 * Returns null while the manifests are being read.
 */
export function useRunBackends(runs: RunSummary[]): Record<string, RunBackend> | null {
  const [backends, setBackends] = useState<Record<string, RunBackend> | null>(null);
  useEffect(() => {
    let active = true;
    setBackends(null);
    void Promise.all(
      runs
        .filter((r) => (r.usage ?? []).length > 0)
        .map(async (r) => [r.runId, await readBackend(r).catch(() => "unknown" as const)] as const)
    ).then((pairs) => {
      if (active) setBackends(Object.fromEntries(pairs));
    });
    return () => {
      active = false;
    };
  }, [runs]);
  return backends;
}
