import type {
  ClaimRecord,
  CompileResult,
  ExperimentDatasetResponse,
  ExperimentRecord,
  FigureRecord,
  FileContentResponse,
  FileEntry,
  HealthResponse,
  ManuscriptPayload,
  MindMapData,
  ModelsPayload,
  ReferenceRecord,
  RunSummary,
  ValidationPayload,
  WorkspaceSummary,
} from "@/types/research";

async function fetchJson<T>(url: string, init?: RequestInit): Promise<T> {
  const res = await fetch(url, {
    headers: { "Content-Type": "application/json", ...(init?.headers ?? {}) },
    ...init,
  });
  if (!res.ok) {
    let msg = `${res.status} ${res.statusText}`;
    try {
      const err = await res.json();
      if (err?.error) msg = err.error;
    } catch {
      // keep status text
    }
    throw new Error(msg);
  }
  return res.json() as Promise<T>;
}

export const api = {
  health: () => fetchJson<HealthResponse>("/api/health"),
  workspace: () => fetchJson<WorkspaceSummary>("/api/workspace"),
  files: (dir = "") =>
    fetchJson<{ dir: string; entries: FileEntry[] }>(`/api/files?dir=${encodeURIComponent(dir)}`),
  fileContent: (filePath: string) =>
    fetchJson<FileContentResponse>(`/api/files/content?path=${encodeURIComponent(filePath)}`),
  mindMap: () => fetchJson<MindMapData>("/api/mind-map"),
  claims: () => fetchJson<{ claims: ClaimRecord[] }>("/api/claims"),
  experiments: () =>
    fetchJson<{
      experiments: ExperimentRecord[];
      datasets: Array<{ id: string; label: string; claimIds: string[] }>;
    }>("/api/experiments"),
  experimentDataset: (datasetId: string) =>
    fetchJson<ExperimentDatasetResponse>(`/api/experiments/data/${encodeURIComponent(datasetId)}`),
  figures: () => fetchJson<{ figures: FigureRecord[] }>("/api/figures"),
  literature: () => fetchJson<{ references: ReferenceRecord[] }>("/api/literature"),
  validation: () => fetchJson<ValidationPayload>("/api/validation"),
  models: () => fetchJson<ModelsPayload>("/api/models"),
  manuscript: (source?: "template") =>
    fetchJson<ManuscriptPayload>(source ? `/api/manuscript?source=${source}` : "/api/manuscript"),
  saveDraft: (content: string) =>
    fetchJson<{ ok: boolean } & Partial<ManuscriptPayload>>("/api/manuscript/draft", {
      method: "PUT",
      body: JSON.stringify({ content }),
    }),
  compileManuscript: (content: string) =>
    fetchJson<CompileResult>("/api/manuscript/compile", {
      method: "POST",
      body: JSON.stringify({ content }),
    }),
  runs: () => fetchJson<{ runs: RunSummary[] }>("/api/runs"),
};
