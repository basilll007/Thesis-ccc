import React, { useEffect, useMemo, useState } from "react";
import {
  AlertTriangle,
  ArrowRight,
  CheckCircle2,
  GitBranch,
  Terminal,
} from "lucide-react";
import { Badge, Button, StatusDot } from "@/components/ui/primitives";
import { programmeApi } from "@/lib/programmeApi";
import { cn } from "@/lib/utils";
import type { CarryForwardItem, CarryForwardProposal } from "@/types/research";

const KIND_TONES: Record<string, "verified" | "warning" | "accent" | "violet" | "neutral"> = {
  decision: "verified",
  dismissal: "neutral",
  lesson: "warning",
  instruction: "accent",
};

export interface CarryForwardPanelProps {
  runId: string;
  isProposing: boolean;
  onApproved?: () => void;
  className?: string;
}

export function CarryForwardPanel({
  runId,
  isProposing,
  onApproved,
  className,
}: CarryForwardPanelProps) {
  const [proposal, setProposal] = useState<CarryForwardProposal | null>(null);
  const [selectedIds, setSelectedIds] = useState<Set<string>>(new Set());
  const [loading, setLoading] = useState(true);
  const [authorName, setAuthorName] = useState("");
  const [note, setNote] = useState("");
  const [submitting, setSubmitting] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [doneNotice, setDoneNotice] = useState<string | null>(null);

  useEffect(() => {
    const ctrl = new AbortController();
    setLoading(true);
    setError(null);
    setDoneNotice(null);
    programmeApi
      .getCarryForward(runId, ctrl.signal)
      .then((data) => {
        if (ctrl.signal.aborted) return;
        setProposal(data);
        const initial = new Set<string>();
        for (const item of data?.proposes ?? []) {
          if (item.apply !== false) initial.add(item.id);
        }
        setSelectedIds(initial);
      })
      .catch((err: any) => {
        if (!ctrl.signal.aborted) {
          setError(err?.message ?? "Unable to load carry_forward.json.");
        }
      })
      .finally(() => {
        if (!ctrl.signal.aborted) setLoading(false);
      });
    return () => ctrl.abort();
  }, [runId]);

  const toggleItem = (id: string) => {
    setSelectedIds((prev) => {
      const next = new Set(prev);
      if (next.has(id)) next.delete(id);
      else next.add(id);
      return next;
    });
  };

  const droppedIds = useMemo(() => {
    if (!proposal) return [];
    return proposal.proposes
      .filter((item) => !selectedIds.has(item.id))
      .map((item) => item.id);
  }, [proposal, selectedIds]);

  const canApprove =
    isProposing && !submitting && !loading && Boolean(proposal) && authorName.trim().length > 0;

  const handleApprove = async () => {
    if (!canApprove) return;
    setSubmitting(true);
    setError(null);
    setDoneNotice(null);
    try {
      await programmeApi.approveCarryForward(runId, {
        by: authorName.trim(),
        drop: droppedIds,
        note: note.trim(),
      });
      setDoneNotice(
        `Carry-forward approved (${selectedIds.size} inherited, ${droppedIds.length} dropped). Run is proceeding…`
      );
      onApproved?.();
    } catch (err: any) {
      setError(err?.message ?? "Carry-forward approval failed.");
    } finally {
      setSubmitting(false);
    }
  };

  const cliDropFlags = droppedIds.map((id) => `--drop ${id}`).join(" ");

  return (
    <section
      aria-label="Carry-forward approval"
      className={cn(
        "rounded-xl border border-accent/40 bg-surface overflow-hidden",
        className
      )}
    >
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-line bg-accent-soft/45 px-4 py-2.5">
        <div className="flex items-center gap-2 min-w-0">
          <GitBranch className="h-3.5 w-3.5 text-accent shrink-0" />
          <h3 className="text-xs font-semibold text-ink">
            Carry-Forward Approval Gate
          </h3>
          <Badge tone={isProposing ? "accent" : "neutral"}>
            <StatusDot tone={isProposing ? "accent" : "neutral"} pulse={isProposing} />
            {isProposing ? "Proposing (paused before work)" : "Recorded"}
          </Badge>
        </div>
        {proposal?.from && (
          <div className="flex items-center gap-1.5 font-mono text-[11px] text-ink-secondary">
            <span>{proposal.from}</span>
            <ArrowRight className="h-3 w-3 text-accent" />
            <span className="text-ink font-semibold">{runId}</span>
          </div>
        )}
      </div>

      {error && (
        <div
          role="alert"
          className="flex items-center gap-2 border-b border-danger/30 bg-danger/10 px-4 py-2 text-xs text-danger"
        >
          <AlertTriangle className="h-3.5 w-3.5 shrink-0" />
          <span>{error}</span>
        </div>
      )}

      {doneNotice && (
        <div
          role="status"
          className="flex items-center gap-2 border-b border-verified/30 bg-verified/10 px-4 py-2 text-xs text-verified"
        >
          <CheckCircle2 className="h-3.5 w-3.5 shrink-0" />
          <span>{doneNotice}</span>
        </div>
      )}

      <div className="p-4 space-y-3.5 text-xs">
        {loading ? (
          <p className="text-ink-muted">Loading carry_forward.json…</p>
        ) : !proposal ? (
          <p className="text-ink-muted">
            No carry-forward proposal (<code className="font-mono">carry_forward.json</code>) found for this run yet.
          </p>
        ) : (
          <>
            <div className="space-y-1">
              <p className="text-ink-secondary leading-relaxed">
                This run will do <strong>no work</strong> until you review and approve what it inherits from{" "}
                <code className="font-mono text-ink">{proposal.from}</code>. Untick any item you do not want carried forward.
              </p>
              {proposal.goal && (
                <div className="rounded-lg border border-line bg-panel/50 px-3 py-2">
                  <span className="text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
                    Run Goal
                  </span>
                  <p className="mt-0.5 font-editorial text-[13.5px] text-ink">
                    {proposal.goal}
                  </p>
                </div>
              )}
            </div>

            {/* Proposed Items Checklist */}
            <div className="space-y-1.5">
              <div className="flex items-center justify-between text-[11px] text-ink-muted">
                <span>Proposed inherited items</span>
                <span className="font-mono tabular-nums">
                  {selectedIds.size} of {proposal.proposes.length} selected
                </span>
              </div>

              {proposal.proposes.length === 0 ? (
                <div className="rounded-lg border border-line bg-panel/40 p-3 text-ink-muted">
                  No prior items proposed for inheritance. Approving starts the run cleanly.
                </div>
              ) : (
                <ul className="space-y-1.5">
                  {proposal.proposes.map((item: CarryForwardItem) => {
                    const checked = selectedIds.has(item.id);
                    return (
                      <li key={item.id}>
                        <label
                          className={cn(
                            "flex items-start gap-2.5 rounded-lg border px-3 py-2.5 transition-colors cursor-pointer",
                            checked
                              ? "border-line-strong bg-canvas/80"
                              : "border-line bg-panel/35 opacity-65"
                          )}
                        >
                          <input
                            type="checkbox"
                            checked={checked}
                            disabled={!isProposing || submitting}
                            onChange={() => toggleItem(item.id)}
                            className="mt-0.5 h-3.5 w-3.5 rounded accent-[var(--accent-primary)] cursor-pointer"
                          />
                          <div className="min-w-0 flex-1 space-y-0.5">
                            <div className="flex flex-wrap items-center gap-1.5">
                              <Badge tone={KIND_TONES[item.kind] ?? "neutral"} className="text-[10px]">
                                {item.kind}
                              </Badge>
                              <span className="font-mono text-[11px] font-semibold text-ink">
                                {item.id}
                              </span>
                              {!checked && (
                                <span className="text-[10px] text-warning font-medium">
                                  (will drop)
                                </span>
                              )}
                            </div>
                            <p className="text-xs text-ink-secondary leading-relaxed">
                              {item.summary}
                            </p>
                          </div>
                        </label>
                      </li>
                    );
                  })}
                </ul>
              )}
            </div>

            {/* Author Approval Inputs */}
            <div className="grid grid-cols-1 sm:grid-cols-2 gap-2.5 pt-2 border-t border-line">
              <label className="flex flex-col gap-1">
                <span className="text-[10.5px] font-medium text-ink-muted">
                  Author name (required to approve)
                </span>
                <input
                  type="text"
                  value={authorName}
                  disabled={!isProposing || submitting}
                  onChange={(e) => setAuthorName(e.target.value)}
                  placeholder="Type your name (e.g. A. Author)"
                  className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none disabled:opacity-50"
                />
              </label>
              <label className="flex flex-col gap-1">
                <span className="text-[10.5px] font-medium text-ink-muted">
                  Note (optional)
                </span>
                <input
                  type="text"
                  value={note}
                  disabled={!isProposing || submitting}
                  onChange={(e) => setNote(e.target.value)}
                  placeholder="Why items were kept or dropped…"
                  className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none disabled:opacity-50"
                />
              </label>
            </div>

            <div className="flex flex-wrap items-center gap-2.5">
              <Button
                type="button"
                variant="primary"
                size="sm"
                disabled={!canApprove}
                onClick={() => void handleApprove()}
              >
                <CheckCircle2 className="h-3.5 w-3.5" />
                {submitting ? "Approving…" : "Approve carry-forward & start run"}
              </Button>
              {isProposing && authorName.trim().length === 0 && (
                <span className="text-[11px] text-warning">
                  Type your name to approve inheritance.
                </span>
              )}
              {!isProposing && (
                <span className="text-[11px] text-ink-muted">
                  This run is no longer in the proposing state.
                </span>
              )}
            </div>

            <details className="text-[11px] text-ink-muted">
              <summary className="inline-flex items-center gap-1 cursor-pointer hover:text-ink">
                <Terminal className="h-3 w-3" /> CLI equivalent
              </summary>
              <pre className="mt-1.5 rounded border border-line bg-panel px-2.5 py-1.5 font-mono text-[10.5px] text-ink overflow-x-auto">
{`cd publication && .venv/bin/python -m intelligence carry --run-id ${runId} --by "Your Name"${cliDropFlags ? ` ${cliDropFlags}` : ""}`}
              </pre>
            </details>
          </>
        )}
      </div>
    </section>
  );
}
