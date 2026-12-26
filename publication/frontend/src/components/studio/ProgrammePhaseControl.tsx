import React, { useState } from "react";
import { AlertTriangle, CheckCircle2, Lock, Terminal } from "lucide-react";
import { Badge, Button, Surface } from "@/components/ui/primitives";
import { programmeApi } from "@/lib/programmeApi";
import type { SatisfiedRecord } from "@/types/research";

export interface ProgrammePhaseControlProps {
  experimentsSatisfied: SatisfiedRecord | null;
  fastApiOnline: boolean;
  onSatisfied?: () => void;
}

export function ProgrammePhaseControl({
  experimentsSatisfied,
  fastApiOnline,
  onSatisfied,
}: ProgrammePhaseControlProps) {
  const [expanded, setExpanded] = useState(false);
  const [authorName, setAuthorName] = useState("");
  const [note, setNote] = useState("");
  const [submitting, setSubmitting] = useState(false);
  const [error, setError] = useState<string | null>(null);

  if (experimentsSatisfied) {
    return (
      <Surface className="border-verified/35 bg-verified/8 px-4 py-3 text-xs">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <div className="flex items-center gap-2">
            <CheckCircle2 className="h-4 w-4 text-verified shrink-0" />
            <span className="font-semibold text-ink">
              Experiments marked sufficient — Draft phase unlocked
            </span>
          </div>
          <div className="flex items-center gap-2 font-mono text-[10.5px] text-ink-secondary">
            {experimentsSatisfied.by && <span>by {experimentsSatisfied.by}</span>}
            {experimentsSatisfied.at && <span>· {experimentsSatisfied.at}</span>}
          </div>
        </div>
        {experimentsSatisfied.note && (
          <p className="mt-1.5 text-ink-secondary">{experimentsSatisfied.note}</p>
        )}
      </Surface>
    );
  }

  const canSubmit = fastApiOnline && !submitting && authorName.trim().length > 0;

  const handleSubmit = async (e: React.FormEvent) => {
    e.preventDefault();
    if (!canSubmit) return;
    setSubmitting(true);
    setError(null);
    try {
      await programmeApi.markExperimentsSatisfied({
        by: authorName.trim(),
        topic: "experiments",
        note: note.trim(),
      });
      setExpanded(false);
      setAuthorName("");
      setNote("");
      onSatisfied?.();
    } catch (err: any) {
      setError(err?.message ?? "Unable to record phase satisfaction.");
    } finally {
      setSubmitting(false);
    }
  };

  return (
    <Surface className="px-4 py-3 text-xs space-y-3">
      <div className="flex flex-wrap items-center justify-between gap-3">
        <div className="flex items-center gap-2 min-w-0">
          <Lock className="h-3.5 w-3.5 text-ink-muted shrink-0" />
          <div className="min-w-0">
            <span className="font-semibold text-ink">Phase gate · Draft phase locked</span>
            <span className="ml-2 text-ink-muted">
              Only the author decides when experimental evidence is sufficient to start drafting.
            </span>
          </div>
        </div>
        {!expanded && (
          <Button
            type="button"
            variant="secondary"
            size="sm"
            onClick={() => setExpanded(true)}
          >
            I am satisfied with the experiments
          </Button>
        )}
      </div>

      {expanded && (
        <form onSubmit={handleSubmit} className="space-y-3 border-t border-line pt-3">
          <p className="text-ink-secondary leading-relaxed">
            Recording satisfaction with the experiments unlocks <Badge tone="accent">draft</Badge> runs. The engine never advances the phase automatically.
          </p>

          {error && (
            <div
              role="alert"
              className="flex items-center gap-2 rounded-md border border-danger/30 bg-danger/10 px-3 py-2 text-danger"
            >
              <AlertTriangle className="h-3.5 w-3.5 shrink-0" />
              <span>{error}</span>
            </div>
          )}

          <div className="grid grid-cols-1 sm:grid-cols-2 gap-2.5">
            <label className="flex flex-col gap-1">
              <span className="text-[10.5px] font-medium text-ink-muted">
                Author name (required)
              </span>
              <input
                type="text"
                value={authorName}
                onChange={(e) => setAuthorName(e.target.value)}
                placeholder="Type your name (e.g. A. Author)"
                className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none"
              />
            </label>
            <label className="flex flex-col gap-1">
              <span className="text-[10.5px] font-medium text-ink-muted">
                Basis for moving to drafting (optional)
              </span>
              <input
                type="text"
                value={note}
                onChange={(e) => setNote(e.target.value)}
                placeholder="e.g. Calibration and spillover checks are complete"
                className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none"
              />
            </label>
          </div>

          <div className="flex flex-wrap items-center gap-2">
            <Button type="submit" variant="primary" size="sm" disabled={!canSubmit}>
              <CheckCircle2 className="h-3.5 w-3.5" />
              {submitting ? "Recording…" : "Confirm: I am satisfied with the experiments"}
            </Button>
            <Button
              type="button"
              variant="ghost"
              size="sm"
              onClick={() => {
                setExpanded(false);
                setError(null);
              }}
            >
              Cancel
            </Button>
            {!fastApiOnline && (
              <span className="text-ink-muted">Start FastAPI to record this decision.</span>
            )}
          </div>

          <details className="text-[11px] text-ink-muted">
            <summary className="inline-flex items-center gap-1 cursor-pointer hover:text-ink">
              <Terminal className="h-3 w-3" /> CLI equivalent
            </summary>
            <pre className="mt-1.5 rounded border border-line bg-panel px-2.5 py-1.5 font-mono text-[10.5px] text-ink overflow-x-auto">
{`cd publication && .venv/bin/python -m intelligence satisfied --with experiments --by "Your Name"`}
            </pre>
          </details>
        </form>
      )}
    </Surface>
  );
}
