import React, { useEffect, useMemo, useState } from "react";
import { ChevronDown, ChevronRight, Eye, EyeOff } from "lucide-react";
import { Badge, EmptyState, ErrorState, LoadingState, Surface } from "@/components/ui/primitives";
import { dialogueApi } from "@/lib/dialogueApi";
import {
  parseCriticismMateriality,
  type CriticismMaterialityView,
  type EngineCriticismItem,
} from "@/lib/stoppingCriteria";
import { useWorkspace } from "@/store/workspaceStore";

function severityTone(sev?: string): "danger" | "warning" | "neutral" {
  const s = (sev ?? "").toLowerCase();
  if (s === "high" || s === "critical") return "danger";
  if (s === "medium") return "warning";
  return "neutral";
}

function CriticismCard({
  item,
  withheld = false,
}: {
  item: EngineCriticismItem;
  withheld?: boolean;
}) {
  return (
    <div
      className={
        withheld
          ? "rounded-lg border border-line bg-panel/45 p-3.5 space-y-1.5 opacity-85"
          : "rounded-lg border border-line bg-surface p-3.5 space-y-2"
      }
    >
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div className="flex flex-wrap items-center gap-1.5">
          <span className="font-mono text-xs font-semibold text-accent">{item.id}</span>
          {item.severity && (
            <Badge tone={severityTone(item.severity)}>{item.severity}</Badge>
          )}
          {item.category && <Badge tone="neutral">{item.category}</Badge>}
          {item.fix_by && (
            <Badge tone="violet" className="font-mono text-[10px]">
              fix_by: {item.fix_by}
            </Badge>
          )}
          {withheld && <Badge tone="neutral">Withheld as immaterial</Badge>}
        </div>
        {item.raised_by && (
          <span className="font-mono text-[10px] text-ink-muted">{item.raised_by}</span>
        )}
      </div>

      <p className="text-xs leading-relaxed text-ink">{item.problem}</p>

      {item.resolution && (
        <p className="text-[11px] leading-relaxed text-ink-secondary">
          <span className="font-semibold text-ink">Resolution: </span>
          {item.resolution}
        </p>
      )}

      {withheld && item.withheld && (
        <p className="rounded-md border border-line bg-panel/70 px-2.5 py-1.5 font-editorial text-[13px] leading-relaxed text-ink-secondary">
          {item.withheld}
        </p>
      )}

      {item.evidence && item.evidence.length > 0 && (
        <div className="font-mono text-[10px] text-ink-muted">
          Evidence: {item.evidence.join(", ")}
        </div>
      )}
    </div>
  );
}

export function EngineCriticismsPanel() {
  const { runs, activeRunId } = useWorkspace();
  const [showWithheld, setShowWithheld] = useState(false);

  const intelligenceRuns = useMemo(
    () =>
      runs.filter(
        (r) =>
          r.path?.includes("/runs/intelligence/") ||
          r.path?.startsWith("publication/runs/intelligence/") ||
          r.configMode === "frame" ||
          Boolean(r.framing)
      ),
    [runs]
  );

  const defaultRunId = useMemo(() => {
    if (activeRunId && intelligenceRuns.some((r) => r.runId === activeRunId)) {
      return activeRunId;
    }
    return intelligenceRuns[0]?.runId ?? activeRunId ?? "";
  }, [activeRunId, intelligenceRuns]);

  const [selectedRunId, setSelectedRunId] = useState<string>(defaultRunId);
  const [data, setData] = useState<CriticismMaterialityView | null>(null);
  const [loading, setLoading] = useState<boolean>(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    if (!selectedRunId && defaultRunId) setSelectedRunId(defaultRunId);
  }, [defaultRunId, selectedRunId]);

  useEffect(() => {
    if (!selectedRunId) {
      setData(null);
      return;
    }
    const ctrl = new AbortController();
    setLoading(true);
    setError(null);
    Promise.all([
      dialogueApi.getRunArtifactJson<unknown>(selectedRunId, "criticisms.json", ctrl.signal),
      dialogueApi.getRunArtifactJson<unknown>(selectedRunId, "stop_reasons.json", ctrl.signal),
    ])
      .then(([critRaw, stopReasonsRaw]) => {
        if (!ctrl.signal.aborted) {
          setData(parseCriticismMateriality(critRaw, stopReasonsRaw));
        }
      })
      .catch((err: any) => {
        if (!ctrl.signal.aborted) {
          setError(err?.message ?? "Failed to read criticisms.json.");
        }
      })
      .finally(() => {
        if (!ctrl.signal.aborted) setLoading(false);
      });
    return () => ctrl.abort();
  }, [selectedRunId]);

  if (runs.length === 0) {
    return (
      <EmptyState
        title="No intelligence runs recorded yet"
        description="Run Frame (intelligence) in Agent Mission Control to inspect material criticisms and withheld immaterial items."
      />
    );
  }

  return (
    <div className="space-y-4">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div>
          <h2 className="text-sm font-semibold text-ink">
            Engine Criticisms &amp; Materiality Filter
          </h2>
          <p className="text-xs text-ink-muted mt-0.5">
            Material criticisms from <code className="font-mono">criticisms.json</code> and stop sentence from <code className="font-mono">stop_reasons.json</code>.
          </p>
        </div>
        <div className="flex items-center gap-2 text-xs">
          <span className="text-[11px] text-ink-muted">Run:</span>
          <select
            aria-label="Select run for engine criticisms"
            value={selectedRunId}
            onChange={(e) => setSelectedRunId(e.target.value)}
            className="rounded-md border border-line-strong bg-surface px-2.5 py-1 font-mono text-[11px] text-ink"
          >
            {(intelligenceRuns.length > 0 ? intelligenceRuns : runs).map((r) => (
              <option key={r.runId} value={r.runId}>
                {r.runId} ({r.status})
              </option>
            ))}
          </select>
        </div>
      </div>

      {loading ? (
        <LoadingState label="Loading criticisms.json…" />
      ) : error ? (
        <ErrorState message={error} />
      ) : !data || (data.shownCount === 0 && data.withheldCount === 0) ? (
        <EmptyState
          title="No criticisms.json recorded for this run"
          description="Select an intelligence Frame run that completed scientific criticism."
        />
      ) : (
        <>
          <div className="flex flex-wrap items-center gap-3">
            <Badge tone="accent" className="px-2.5 py-1 text-xs tabular-nums">
              <Eye className="h-3.5 w-3.5" />
              Shown: {data.shownCount}
            </Badge>
            <Badge tone="neutral" className="px-2.5 py-1 text-xs tabular-nums">
              <EyeOff className="h-3.5 w-3.5" />
              Withheld as immaterial: {data.withheldCount}
            </Badge>
          </div>

          {/* Verbatim stop reason sentence — rendered directly as a sentence, never renamed */}
          {data.stopReason && (
            <Surface className="border-warning/35 bg-warning/8 px-4 py-3">
              <p className="font-editorial text-[14px] leading-relaxed text-ink whitespace-pre-wrap">
                {data.stopReason}
              </p>
            </Surface>
          )}

          {/* Shown Criticisms */}
          <div className="space-y-2.5">
            {data.shown.map((item) => (
              <CriticismCard key={item.id} item={item} />
            ))}
          </div>

          {/* Withheld as Immaterial Section */}
          {data.withheldCount > 0 && (
            <Surface className="overflow-hidden">
              <button
                type="button"
                onClick={() => setShowWithheld((v) => !v)}
                className="flex w-full items-center justify-between gap-2 bg-panel/50 px-4 py-2.5 text-left text-xs font-semibold text-ink hover:bg-panel cursor-pointer"
              >
                <span className="flex items-center gap-2">
                  {showWithheld ? (
                    <ChevronDown className="h-3.5 w-3.5 text-ink-muted" />
                  ) : (
                    <ChevronRight className="h-3.5 w-3.5 text-ink-muted" />
                  )}
                  <span>Withheld as immaterial ({data.withheldCount})</span>
                </span>
                <span className="text-[11px] font-normal text-ink-muted">
                  {showWithheld ? "Hide" : "Inspect withheld items"}
                </span>
              </button>
              {showWithheld && (
                <div className="p-3.5 space-y-2 border-t border-line">
                  {data.withheld.map((item) => (
                    <CriticismCard key={item.id} item={item} withheld />
                  ))}
                </div>
              )}
            </Surface>
          )}
        </>
      )}
    </div>
  );
}
