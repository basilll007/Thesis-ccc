import React, { useState } from "react";
import { ChevronDown } from "lucide-react";
import { StatusDot } from "@/components/ui/primitives";
import { cn } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type { ReferenceRecord } from "@/types/research";
import { GAP_CATEGORY, gapDetail, gapTitle, groupByTopic, topicLabel } from "../intelligence/evidenceLinks";
import { gapTarget } from "../intelligence/inspectTargets";

export function CoverageStrip({
  references,
  topic,
  onTopic,
  defaultOpen,
}: {
  references: ReferenceRecord[];
  topic: string | null;
  onTopic: (t: string | null) => void;
  defaultOpen: boolean;
}) {
  const { validation, inspect, inspectorTarget } = useWorkspace();
  const [open, setOpen] = useState(defaultOpen);
  const topics = groupByTopic(references);
  const max = Math.max(1, ...topics.map(([, refs]) => refs.length));
  // Limits on the science come first; submission paperwork lives in the validation view.
  const gaps = (validation?.evidenceGaps ?? []).filter((g) => g.category !== "blocking_scope");
  const scopeCount = (validation?.evidenceGaps.length ?? 0) - gaps.length;

  return (
    <section className="shrink-0 border-t border-line bg-surface" aria-label="Research gaps and literature coverage">
      <button
        type="button"
        onClick={() => setOpen(!open)}
        aria-expanded={open}
        className="flex w-full cursor-pointer items-center gap-2 px-4 py-2 text-left"
      >
        <span className="text-xs font-semibold text-ink">Research gaps and literature coverage</span>
        <span className="truncate text-[11px] text-ink-muted">
          {gaps.length} scientific gaps, {topics.length} topics
        </span>
        <ChevronDown className={cn("ml-auto h-3.5 w-3.5 shrink-0 text-ink-muted transition-transform", !open && "rotate-180")} />
      </button>
      {open && (
        <div className="grid h-40 grid-cols-[minmax(170px,1fr)_minmax(0,2.4fr)] border-t border-line">
          <ul className="overflow-y-auto border-r border-line px-2 py-1.5">
            {topics.map(([t, refs]) => (
              <li key={t}>
                <button
                  type="button"
                  aria-pressed={topic === t}
                  onClick={() => onTopic(topic === t ? null : t)}
                  className={cn(
                    "flex w-full cursor-pointer items-center gap-2 rounded px-2 py-0.5 text-[11px]",
                    topic === t ? "bg-accent-soft text-accent" : "text-ink-secondary hover:bg-elevated"
                  )}
                >
                  <span className="w-26 truncate text-left">{topicLabel(t)}</span>
                  <span className="h-1.5 flex-1">
                    <span className="block h-full rounded-full bg-verified/70" style={{ width: `${(refs.length / max) * 100}%` }} />
                  </span>
                  <span className="w-3 text-right tabular-nums">{refs.length}</span>
                </button>
              </li>
            ))}
          </ul>
          <ul className="overflow-y-auto px-2 py-1.5">
            {gaps.map((g) => {
              const target = gapTarget(g);
              const selected = inspectorTarget?.kind === "gap" && inspectorTarget.id === target.id;
              return (
                <li key={g.id}>
                  <button
                    type="button"
                    onClick={() => inspect(target)}
                    className={cn(
                      "flex w-full cursor-pointer items-start gap-2 rounded px-2 py-1 text-left",
                      selected ? "bg-accent-soft" : "hover:bg-elevated"
                    )}
                  >
                    <StatusDot tone={GAP_CATEGORY[g.category].tone} className="mt-1" />
                    <span className="min-w-0 flex-1">
                      <span className="flex gap-2">
                        <span className="truncate text-[11.5px] font-medium text-ink">{gapTitle(g)}</span>
                        <span className="ml-auto shrink-0 text-[10.5px] text-ink-muted">{GAP_CATEGORY[g.category].label}</span>
                      </span>
                      <span className="line-clamp-2 text-[11px] leading-snug text-ink-secondary">{gapDetail(g)}</span>
                    </span>
                  </button>
                </li>
              );
            })}
            {scopeCount > 0 && (
              <li className="px-2 py-1 text-[11px] text-ink-muted">
                {scopeCount} more items block submission. See Scientific Validation.
              </li>
            )}
            {!validation && <li className="px-2 py-1 text-[11px] text-ink-muted">Validation data is not loaded.</li>}
          </ul>
        </div>
      )}
    </section>
  );
}
