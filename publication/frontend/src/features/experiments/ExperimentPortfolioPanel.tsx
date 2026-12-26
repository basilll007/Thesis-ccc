import React, { useEffect, useMemo, useState } from "react";
import { Ban, CheckCircle2, Clock, PauseCircle } from "lucide-react";
import { Badge, EmptyState, ErrorState, LoadingState, Surface } from "@/components/ui/primitives";
import { dialogueApi } from "@/lib/dialogueApi";
import {
  parseExperimentPortfolio,
  type ExperimentPortfolioView,
  type PortfolioExperimentItem,
} from "@/lib/stoppingCriteria";
import { useWorkspace } from "@/store/workspaceStore";

function ExperimentRow({
  item,
  bucket,
}: {
  item: PortfolioExperimentItem;
  bucket: "recommended" | "deferred" | "blocked" | "unclassified";
}) {
  return (
    <div className="rounded-lg border border-line bg-surface p-3.5 space-y-2">
      <div className="flex flex-wrap items-start justify-between gap-2">
        <div className="flex items-center gap-2 min-w-0">
          <span className="font-mono text-xs font-semibold text-accent shrink-0">
            {item.id}
          </span>
          <Badge
            tone={
              bucket === "recommended"
                ? "verified"
                : bucket === "deferred"
                ? "warning"
                : bucket === "blocked"
                ? "danger"
                : "neutral"
            }
          >
            {bucket === "recommended"
              ? "Recommended"
              : bucket === "deferred"
              ? "Deferred"
              : bucket === "blocked"
              ? "Blocked"
              : "Ranked candidate"}
          </Badge>
          {item.priority !== undefined && (
            <span className="font-mono text-[10.5px] text-ink-muted tabular-nums">
              priority {item.priority}
            </span>
          )}
        </div>
        {item.effort && (
          <Badge tone="neutral" className="text-[10.5px]">
            <Clock className="h-3 w-3" /> {item.effort}
          </Badge>
        )}
      </div>

      <p className="text-xs font-medium text-ink leading-relaxed">{item.experiment}</p>

      {item.why && (
        <p className="rounded-md border border-line bg-panel/60 px-2.5 py-1.5 font-editorial text-[13px] leading-relaxed text-ink">
          {item.why}
        </p>
      )}

      <div className="grid grid-cols-1 md:grid-cols-2 gap-2 text-[11px] text-ink-secondary">
        {item.unlocks && (
          <div>
            <span className="text-ink-muted">Unlocks: </span>
            {item.unlocks}
          </div>
        )}
        {item.blocker && (
          <div>
            <span className="text-ink-muted">Blocker: </span>
            {item.blocker}
          </div>
        )}
      </div>

      {item.addresses && item.addresses.length > 0 && (
        <div className="flex flex-wrap items-center gap-1 text-[10.5px] text-ink-muted">
          <span>Addresses:</span>
          {item.addresses.map((cid) => (
            <Badge key={cid} tone="neutral" className="font-mono text-[10px]">
              {cid}
            </Badge>
          ))}
        </div>
      )}
    </div>
  );
}

export function ExperimentPortfolioPanel() {
  const { runs, activeRunId } = useWorkspace();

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
  const [portfolio, setPortfolio] = useState<ExperimentPortfolioView | null>(null);
  const [loading, setLoading] = useState<boolean>(false);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    if (!selectedRunId && defaultRunId) setSelectedRunId(defaultRunId);
  }, [defaultRunId, selectedRunId]);

  useEffect(() => {
    if (!selectedRunId) {
      setPortfolio(null);
      return;
    }
    const ctrl = new AbortController();
    setLoading(true);
    setError(null);

    Promise.all([
      dialogueApi.getRunArtifactJson<unknown>(selectedRunId, "missing_experiments.json", ctrl.signal),
      dialogueApi.getRunArtifactJson<unknown>(selectedRunId, "stop_reasons.json", ctrl.signal),
    ])
      .then(([missingRaw, stopReasonsRaw]) => {
        if (!ctrl.signal.aborted) {
          setPortfolio(parseExperimentPortfolio(missingRaw, stopReasonsRaw));
        }
      })
      .catch((err: any) => {
        if (!ctrl.signal.aborted) {
          setError(err?.message ?? "Failed to read experiment portfolio artifacts.");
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
        description="Run Frame (intelligence) in Agent Mission Control to generate a recommended vs deferred experiment portfolio."
      />
    );
  }

  const totalItems =
    (portfolio?.recommended.length ?? 0) +
    (portfolio?.deferred.length ?? 0) +
    (portfolio?.blocked.length ?? 0) +
    (portfolio?.unclassified.length ?? 0);

  return (
    <div className="h-full overflow-y-auto p-5 space-y-4">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div>
          <h2 className="text-sm font-semibold text-ink">
            Experiment Portfolio
          </h2>
          <p className="text-xs text-ink-muted mt-0.5">
            Recommended, deferred, and blocked experiments from <code className="font-mono">missing_experiments.json</code> and <code className="font-mono">stop_reasons.json</code>.
          </p>
        </div>
        <div className="flex items-center gap-2 text-xs">
          <span className="text-[11px] text-ink-muted">Run:</span>
          <select
            aria-label="Select run for experiment portfolio"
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
        <LoadingState label="Loading experiment portfolio…" />
      ) : error ? (
        <ErrorState message={error} />
      ) : !portfolio || totalItems === 0 ? (
        <EmptyState
          title="No experiment portfolio recorded for this run"
          description="This run did not produce missing_experiments.json."
        />
      ) : (
        <>
          {/* Verbatim stop reason sentence — rendered directly as a sentence, never renamed */}
          {portfolio.stopReason && (
            <Surface className="border-warning/35 bg-warning/8 px-4 py-3">
              <p className="font-editorial text-[14px] leading-relaxed text-ink whitespace-pre-wrap">
                {portfolio.stopReason}
              </p>
            </Surface>
          )}

          {portfolio.hasStatusSplit ? (
            <div className="space-y-5">
              <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
                <div className="space-y-2.5">
                  <div className="flex items-center justify-between">
                    <h3 className="flex items-center gap-1.5 text-xs font-semibold text-ink">
                      <CheckCircle2 className="h-3.5 w-3.5 text-verified" />
                      Recommended
                    </h3>
                    <Badge tone="verified" className="tabular-nums">
                      {portfolio.recommended.length}
                    </Badge>
                  </div>
                  {portfolio.recommended.length === 0 ? (
                    <Surface className="p-4 text-xs text-ink-muted">
                      None recommended.
                    </Surface>
                  ) : (
                    portfolio.recommended.map((item) => (
                      <ExperimentRow key={item.id} item={item} bucket="recommended" />
                    ))
                  )}
                </div>

                <div className="space-y-2.5">
                  <div className="flex items-center justify-between">
                    <h3 className="flex items-center gap-1.5 text-xs font-semibold text-ink">
                      <PauseCircle className="h-3.5 w-3.5 text-warning" />
                      Deferred
                    </h3>
                    <Badge tone="warning" className="tabular-nums">
                      {portfolio.deferred.length}
                    </Badge>
                  </div>
                  {portfolio.deferred.length === 0 ? (
                    <Surface className="p-4 text-xs text-ink-muted">
                      None deferred.
                    </Surface>
                  ) : (
                    portfolio.deferred.map((item) => (
                      <ExperimentRow key={item.id} item={item} bucket="deferred" />
                    ))
                  )}
                </div>
              </div>

              {portfolio.blocked.length > 0 && (
                <div className="space-y-2.5">
                  <div className="flex items-center justify-between">
                    <h3 className="flex items-center gap-1.5 text-xs font-semibold text-ink">
                      <Ban className="h-3.5 w-3.5 text-danger" />
                      Blocked
                    </h3>
                    <Badge tone="danger" className="tabular-nums">
                      {portfolio.blocked.length}
                    </Badge>
                  </div>
                  <div className="grid grid-cols-1 lg:grid-cols-2 gap-3">
                    {portfolio.blocked.map((item) => (
                      <ExperimentRow key={item.id} item={item} bucket="blocked" />
                    ))}
                  </div>
                </div>
              )}
            </div>
          ) : (
            <div className="space-y-2.5">
              <div className="flex items-center justify-between">
                <h3 className="text-xs font-semibold text-ink">
                  Ranked Candidate Experiments
                </h3>
                <Badge tone="neutral" className="tabular-nums">
                  {portfolio.unclassified.length}
                </Badge>
              </div>
              <div className="space-y-2">
                {portfolio.unclassified.map((item) => (
                  <ExperimentRow key={item.id} item={item} bucket="unclassified" />
                ))}
              </div>
            </div>
          )}
        </>
      )}
    </div>
  );
}
