import React from "react";
import { ArrowRight, CheckCircle2, Lightbulb, XCircle } from "lucide-react";
import { Badge, Surface } from "@/components/ui/primitives";
import type { ProgrammeLesson, RunOutcome } from "@/types/research";

const LESSON_TONES: Record<string, "danger" | "warning" | "accent" | "violet" | "neutral"> = {
  model_failure: "danger",
  blocked_experiment: "warning",
  thin_topic: "accent",
  gate_rejection: "danger",
  author_revision: "violet",
};

export interface RunOutcomePanelProps {
  runId: string;
  goal?: string | null;
  outcome?: RunOutcome | null;
  lessons?: ProgrammeLesson[];
}

export function RunOutcomePanel({
  runId,
  goal,
  outcome,
  lessons,
}: RunOutcomePanelProps) {
  const effectiveLessons =
    lessons && lessons.length > 0
      ? lessons
      : outcome?.lessons && outcome.lessons.length > 0
      ? outcome.lessons
      : [];

  if (!outcome && effectiveLessons.length === 0) {
    return null;
  }

  const displayGoal = outcome?.goal || goal;

  return (
    <Surface className="overflow-hidden">
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-line bg-panel/50 px-4 py-2.5">
        <div className="flex items-center gap-2">
          {outcome ? (
            outcome.reached ? (
              <CheckCircle2 className="h-4 w-4 text-verified shrink-0" />
            ) : (
              <XCircle className="h-4 w-4 text-warning shrink-0" />
            )
          ) : (
            <Lightbulb className="h-4 w-4 text-accent shrink-0" />
          )}
          <h3 className="text-xs font-semibold text-ink">
            Outcome &amp; Recorded Lessons
          </h3>
          <span className="font-mono text-[10.5px] text-ink-muted">{runId}</span>
        </div>
        {outcome && (
          <Badge tone={outcome.reached ? "verified" : "warning"}>
            {outcome.reached ? "Goal reached" : "Goal not reached"}
          </Badge>
        )}
      </div>

      <div className="p-4 space-y-3.5 text-xs">
        {displayGoal && (
          <div>
            <div className="text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
              Goal
            </div>
            <p className="mt-0.5 font-editorial text-[14px] text-ink leading-snug">
              {displayGoal}
            </p>
          </div>
        )}

        {outcome?.what && (
          <div className="rounded-lg border border-line bg-panel/45 px-3 py-2.5">
            <div className="text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
              What happened
            </div>
            <p className="mt-1 text-xs leading-relaxed text-ink whitespace-pre-wrap">
              {outcome.what}
            </p>
          </div>
        )}

        <div className="space-y-2">
          <div className="flex items-center justify-between">
            <span className="text-[11px] font-semibold text-ink">
              Lessons recorded for the next run
            </span>
            <Badge tone="neutral" className="tabular-nums text-[10px]">
              {effectiveLessons.length}
            </Badge>
          </div>

          {effectiveLessons.length === 0 ? (
            <p className="text-ink-muted">No lessons recorded for this run.</p>
          ) : (
            <ul className="space-y-2">
              {effectiveLessons.map((lesson) => (
                <li
                  key={lesson.id}
                  className="rounded-lg border border-line bg-canvas/70 p-3 space-y-1.5"
                >
                  <div className="flex flex-wrap items-center gap-1.5">
                    <span className="font-mono text-[11px] font-semibold text-accent">
                      {lesson.id}
                    </span>
                    <Badge tone={LESSON_TONES[lesson.kind] ?? "neutral"} className="text-[10px]">
                      {lesson.kind}
                    </Badge>
                    {lesson.stage && (
                      <span className="font-mono text-[10px] text-ink-muted">
                        stage: {lesson.stage}
                      </span>
                    )}
                  </div>
                  <p className="text-xs text-ink-secondary leading-relaxed">{lesson.what}</p>
                  <div className="flex items-start gap-1.5 rounded-md border border-accent/20 bg-accent-soft/35 px-2.5 py-1.5 text-xs text-ink">
                    <ArrowRight className="h-3.5 w-3.5 text-accent shrink-0 mt-0.5" />
                    <div>
                      <span className="font-semibold mr-1">Next run will do differently:</span>
                      <span>{lesson.do_next}</span>
                    </div>
                  </div>
                </li>
              ))}
            </ul>
          )}
        </div>
      </div>
    </Surface>
  );
}
