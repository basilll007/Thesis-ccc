import React, { useMemo } from "react";
import {
  ArrowDown,
  ArrowRight,
  CheckCircle2,
  GitBranch,
  Lightbulb,
  Play,
  Radio,
  XCircle,
} from "lucide-react";
import {
  Badge,
  Button,
  EmptyState,
  StatusDot,
  Surface,
} from "@/components/ui/primitives";
import { AuthorDialoguePanel } from "@/components/studio/AuthorDialoguePanel";
import { CarryForwardPanel } from "@/components/studio/CarryForwardPanel";
import { ProgrammePhaseControl } from "@/components/studio/ProgrammePhaseControl";
import { RunOutcomePanel } from "@/components/studio/RunOutcomePanel";
import { cn } from "@/lib/utils";
import type { StudioEvent } from "@/live";
import type { ProgrammeResponse, ProgrammeRunEntry } from "@/types/research";

function statusTone(
  status: string
): "verified" | "warning" | "danger" | "accent" | "neutral" {
  const s = status.toLowerCase();
  if (s === "completed" || s === "finished" || s === "accepted") return "verified";
  if (s === "waiting" || s === "waiting_approval") return "warning";
  if (s === "proposing" || s === "running") return "accent";
  if (s === "failed" || s === "interrupted" || s === "stopped") return "danger";
  return "neutral";
}

function phaseTone(phase?: string | null): "accent" | "violet" | "verified" | "neutral" {
  if (phase === "explore") return "accent";
  if (phase === "experiment") return "violet";
  if (phase === "draft") return "verified";
  return "neutral";
}

export interface ProgrammeTimelineProps {
  programme: ProgrammeResponse;
  selectedRunId: string | null;
  fastApiOnline: boolean;
  liveEvents: StudioEvent[];
  dossierUrl: string | null;
  onSelectRun: (runId: string) => void;
  onContinueFrom: (runId: string) => void;
  onStartNewRun: () => void;
  onOpenLivePanel: (runId: string) => void;
  onRefresh: () => void;
}

export function ProgrammeTimeline({
  programme,
  selectedRunId,
  fastApiOnline,
  liveEvents,
  dossierUrl,
  onSelectRun,
  onContinueFrom,
  onStartNewRun,
  onOpenLivePanel,
  onRefresh,
}: ProgrammeTimelineProps) {
  const runs = programme.runs;

  const selectedEntry: ProgrammeRunEntry | null = useMemo(() => {
    if (selectedRunId) {
      const exact = runs.find((r) => r.run_id === selectedRunId);
      if (exact) return exact;
    }
    return runs.length > 0 ? runs[runs.length - 1] : null;
  }, [runs, selectedRunId]);

  const childrenCountById = useMemo(() => {
    const map = new Map<string, number>();
    for (const r of runs) {
      if (r.continues) map.set(r.continues, (map.get(r.continues) ?? 0) + 1);
    }
    return map;
  }, [runs]);

  if (runs.length === 0) {
    return (
      <div className="p-5 space-y-4">
        <ProgrammePhaseControl
          experimentsSatisfied={programme.satisfied.experiments}
          fastApiOnline={fastApiOnline}
          onSatisfied={onRefresh}
        />
        <EmptyState
          icon={<GitBranch className="h-5 w-5 text-accent" />}
          title="No programme runs yet"
          description="Start your first run with a one-sentence goal. Each run records its outcome and lessons so the next run builds incrementally on verified memory."
          action={
            <Button variant="primary" onClick={onStartNewRun}>
              <Play className="h-3.5 w-3.5" />
              Start First Run
            </Button>
          }
        />
      </div>
    );
  }

  const selStatus = selectedEntry?.status?.toLowerCase() ?? "";
  const selIsProposing = selStatus === "proposing";
  const selIsWaiting = selStatus === "waiting" || selStatus === "waiting_approval";

  return (
    <div className="p-5 space-y-5">
      {/* Phase control (calm, author-initiated) */}
      <ProgrammePhaseControl
        experimentsSatisfied={programme.satisfied.experiments}
        fastApiOnline={fastApiOnline}
        onSatisfied={onRefresh}
      />

      <div className="grid grid-cols-1 xl:grid-cols-12 gap-5 items-start">
        {/* Left: Oldest-first Programme Chain with Drawn Inheritance */}
        <div className="xl:col-span-6 space-y-2">
          <div className="flex items-center justify-between px-1">
            <div>
              <h2 className="text-xs font-semibold uppercase tracking-wider text-ink-muted">
                Research Programme Chain (Oldest First)
              </h2>
            </div>
            <Button size="xs" variant="primary" onClick={onStartNewRun}>
              <Play className="h-3 w-3" /> New Run
            </Button>
          </div>

          <ol aria-label="Programme runs oldest first" className="space-y-0">
            {runs.map((run, idx) => {
              const isSelected = selectedEntry?.run_id === run.run_id;
              const lessons =
                run.lessons && run.lessons.length > 0
                  ? run.lessons
                  : run.outcome?.lessons ?? [];
              const st = run.status.toLowerCase();
              const prevRun = idx > 0 ? runs[idx - 1] : null;
              const continuesDirectPrev = Boolean(run.continues && prevRun && run.continues === prevRun.run_id);

              return (
                <li key={run.run_id} className="relative">
                  {/* Drawn inheritance connector between runs */}
                  {idx > 0 && (
                    <div className="flex items-center gap-2 pl-5 py-1.5">
                      <div
                        className={cn(
                          "flex flex-col items-center",
                          run.continues ? "text-accent" : "text-line-strong"
                        )}
                      >
                        <div
                          className={cn(
                            "h-4 w-[1.5px]",
                            run.continues ? "bg-accent/70" : "border-l border-dashed border-line-strong"
                          )}
                        />
                        {run.continues && <ArrowDown className="h-3 w-3 -mt-1" />}
                      </div>
                      {run.continues ? (
                        <span className="inline-flex items-center gap-1 rounded bg-accent-soft/60 px-2 py-0.5 font-mono text-[10px] text-accent">
                          <GitBranch className="h-2.5 w-2.5" />
                          inherits from {run.continues}
                          {!continuesDirectPrev && " (branch)"}
                        </span>
                      ) : (
                        <span className="text-[10px] text-ink-muted">independent run</span>
                      )}
                    </div>
                  )}

                  <button
                    type="button"
                    onClick={() => onSelectRun(run.run_id)}
                    className={cn(
                      "w-full text-left rounded-xl border p-3.5 transition-all cursor-pointer space-y-2",
                      isSelected
                        ? "border-accent bg-surface shadow-xs ring-1 ring-accent/25"
                        : "border-line bg-surface/85 hover:border-line-strong hover:bg-surface"
                    )}
                  >
                    <div className="flex flex-wrap items-center justify-between gap-2">
                      <div className="flex flex-wrap items-center gap-1.5 min-w-0">
                        <span className="font-mono text-xs font-semibold text-ink truncate">
                          {run.run_id}
                        </span>
                        {run.phase && (
                          <Badge tone={phaseTone(run.phase)} className="capitalize text-[10px]">
                            {run.phase}
                          </Badge>
                        )}
                        <Badge tone={statusTone(run.status)} className="text-[10px]">
                          <StatusDot
                            tone={statusTone(run.status)}
                            pulse={st === "running" || st === "proposing" || st === "waiting" || st === "waiting_approval"}
                          />
                          {run.status}
                        </Badge>
                      </div>

                      {run.outcome && (
                        <span
                          className={cn(
                            "inline-flex items-center gap-1 text-[11px] font-medium",
                            run.outcome.reached ? "text-verified" : "text-warning"
                          )}
                        >
                          {run.outcome.reached ? (
                            <CheckCircle2 className="h-3.5 w-3.5" />
                          ) : (
                            <XCircle className="h-3.5 w-3.5" />
                          )}
                          {run.outcome.reached ? "Reached" : "Not reached"}
                        </span>
                      )}
                    </div>

                    {run.goal ? (
                      <p className="font-editorial text-[13.5px] leading-snug text-ink">
                        {run.goal}
                      </p>
                    ) : (
                      <p className="text-[11px] italic text-ink-muted">
                        Legacy run (recorded before run goals were added)
                      </p>
                    )}

                    {run.outcome?.what && (
                      <p className="text-[11.5px] leading-relaxed text-ink-secondary line-clamp-2">
                        {run.outcome.what}
                      </p>
                    )}

                    {/* Lessons learned snippet */}
                    {lessons.length > 0 && (
                      <div className="rounded-lg border border-line bg-panel/50 px-2.5 py-2 space-y-1">
                        <div className="flex items-center gap-1.5 text-[10.5px] font-semibold text-ink-secondary">
                          <Lightbulb className="h-3 w-3 text-warning" />
                          <span>
                            {lessons.length} lesson{lessons.length === 1 ? "" : "s"} recorded
                          </span>
                        </div>
                        <p className="text-[11px] text-ink-muted line-clamp-2">
                          <ArrowRight className="inline h-3 w-3 text-accent mr-1" />
                          {lessons[0].do_next}
                        </p>
                      </div>
                    )}

                    {idx === 0 && run.continues && (
                      <div className="font-mono text-[10px] text-accent">
                        continues from {run.continues}
                      </div>
                    )}
                    {(childrenCountById.get(run.run_id) ?? 0) > 0 && (
                      <div className="text-[10px] text-ink-muted">
                        Continued by {childrenCountById.get(run.run_id)} downstream run
                        {(childrenCountById.get(run.run_id) ?? 0) === 1 ? "" : "s"}
                      </div>
                    )}
                  </button>
                </li>
              );
            })}
          </ol>
        </div>

        {/* Right: Selected Run Detail (Carry-Forward Gate, Author Dialogue, Outcome & Lessons) */}
        <div className="xl:col-span-6 space-y-4">
          {selectedEntry && (
            <>
              <Surface className="p-4 space-y-3">
                <div className="flex flex-wrap items-start justify-between gap-2">
                  <div className="min-w-0">
                    <div className="flex flex-wrap items-center gap-2">
                      <h3 className="font-mono text-xs font-semibold text-ink">
                        {selectedEntry.run_id}
                      </h3>
                      {selectedEntry.phase && (
                        <Badge tone={phaseTone(selectedEntry.phase)} className="capitalize">
                          {selectedEntry.phase}
                        </Badge>
                      )}
                      <Badge tone={statusTone(selectedEntry.status)}>
                        {selectedEntry.status}
                      </Badge>
                    </div>
                    {selectedEntry.goal && (
                      <p className="mt-1.5 font-editorial text-[15px] leading-snug text-ink">
                        {selectedEntry.goal}
                      </p>
                    )}
                  </div>
                  <div className="flex items-center gap-1.5 shrink-0">
                    <Button
                      size="xs"
                      variant="secondary"
                      onClick={() => onOpenLivePanel(selectedEntry.run_id)}
                    >
                      <Radio className="h-3 w-3" /> Live Panel
                    </Button>
                    <Button
                      size="xs"
                      variant="primary"
                      onClick={() => onContinueFrom(selectedEntry.run_id)}
                    >
                      <GitBranch className="h-3 w-3" /> Continue from this run
                    </Button>
                  </div>
                </div>
              </Surface>

              {/* Start Gate: Carry-forward Approval */}
              {selIsProposing && (
                <CarryForwardPanel
                  runId={selectedEntry.run_id}
                  isProposing={selIsProposing}
                  onApproved={onRefresh}
                />
              )}

              {/* Author Pause: Dialogue & Decision */}
              {selIsWaiting && (
                <AuthorDialoguePanel
                  runId={selectedEntry.run_id}
                  runWaiting={selIsWaiting}
                  events={liveEvents}
                  dossierUrl={dossierUrl}
                  onDecisionComplete={onRefresh}
                />
              )}

              {/* Outcome & Structured Lessons */}
              <RunOutcomePanel
                runId={selectedEntry.run_id}
                goal={selectedEntry.goal}
                outcome={selectedEntry.outcome}
                lessons={selectedEntry.lessons}
              />

              {!selIsProposing &&
                !selIsWaiting &&
                !selectedEntry.outcome &&
                (selectedEntry.lessons?.length ?? 0) === 0 && (
                  <Surface className="p-4 text-xs text-ink-muted">
                    No outcome or recorded lessons yet for this run. Open <strong>Live Panel</strong> to inspect its real-time timeline and artifacts.
                  </Surface>
                )}
            </>
          )}
        </div>
      </div>
    </div>
  );
}
