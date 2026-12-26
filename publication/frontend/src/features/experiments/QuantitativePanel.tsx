import React, { useEffect, useState } from "react";
import { FileSpreadsheet } from "lucide-react";
import { EmptyState, ErrorState, LoadingState } from "@/components/ui/primitives";
import { api } from "@/lib/api";
import { cn } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type { ExperimentDatasetResponse } from "@/types/research";
import { DATASET_CHARTS } from "./datasetCharts";

export function QuantitativePanel() {
  const { experimentDatasets, claims, inspect } = useWorkspace();
  const [datasetId, setDatasetId] = useState("breast-decomposition");
  const [data, setData] = useState<ExperimentDatasetResponse | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [attempt, setAttempt] = useState(0);

  useEffect(() => {
    let active = true;
    setData(null);
    setError(null);
    api
      .experimentDataset(datasetId)
      .then((res) => active && setData(res))
      .catch((err: Error) => active && setError(err.message));
    return () => {
      active = false;
    };
  }, [datasetId, attempt]);

  const meta = experimentDatasets.find((d) => d.id === datasetId);
  const Chart = DATASET_CHARTS[datasetId].Chart;

  return (
    <div className="flex h-full min-h-0 flex-col">
      <div className="flex shrink-0 flex-wrap gap-1.5 border-b border-line px-5 py-2.5" role="group" aria-label="Dataset">
        {Object.entries(DATASET_CHARTS).map(([id, d]) => (
          <button
            key={id}
            type="button"
            aria-pressed={id === datasetId}
            onClick={() => setDatasetId(id)}
            className={cn(
              "cursor-pointer rounded-full border px-3 py-1 text-xs font-medium transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent",
              id === datasetId
                ? "border-accent/50 bg-accent-soft text-ink"
                : "border-line text-ink-secondary hover:border-line-strong hover:text-ink"
            )}
          >
            {d.short}
          </button>
        ))}
      </div>
      <div className="@container min-h-0 flex-1 overflow-y-auto bg-surface">
        {error ? (
          <ErrorState title="Could not load this dataset" message={error} onRetry={() => setAttempt((n) => n + 1)} />
        ) : !data ? (
          <LoadingState label="Reading result file…" />
        ) : (
          <div className="mx-auto max-w-6xl space-y-6 px-5 py-5">
            <header>
              <h2 className="text-base font-semibold tracking-tight text-ink">{data.title}</h2>
              <p className="mt-1 max-w-prose text-xs leading-relaxed text-ink-secondary">{data.description}</p>
              <div className="mt-2.5 flex flex-wrap items-center gap-x-4 gap-y-2">
                <span className="inline-flex min-w-0 items-center gap-1.5 font-mono text-[11px] text-ink-secondary">
                  <FileSpreadsheet className="h-3.5 w-3.5 shrink-0 text-ink-muted" />
                  <span className="break-all">{data.sourceFile}</span>
                </span>
                <span className="flex items-center gap-1.5 text-[11px] text-ink-muted">
                  Supports
                  {(meta?.claimIds ?? []).map((id) => {
                    const claim = claims.find((c) => c.claim_id === id);
                    return (
                      <button
                        key={id}
                        type="button"
                        disabled={!claim}
                        title={claim?.claim_text ?? "Claim not found in the evidence matrix"}
                        onClick={() =>
                          claim &&
                          inspect({ kind: "claim", id, title: `Claim ${id}`, subtitle: claim.claim_type, data: claim })
                        }
                        className="cursor-pointer rounded-full border border-accent/40 bg-accent-soft px-2 py-0.5 font-mono text-[11px] font-medium text-accent hover:border-accent disabled:cursor-not-allowed disabled:opacity-50"
                      >
                        {id}
                      </button>
                    );
                  })}
                </span>
              </div>
            </header>
            {data.rows.length > 0 ? (
              <Chart key={datasetId} rows={data.rows} />
            ) : (
              <EmptyState title="No rows in this file" description={`${data.sourceFile} is missing or empty.`} />
            )}
          </div>
        )}
      </div>
    </div>
  );
}
