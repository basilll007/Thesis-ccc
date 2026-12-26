import React, { useMemo, useState } from "react";
import { CheckCircle2, CircleDashed, Clock, RotateCcw, Search, XCircle } from "lucide-react";
import { Badge, Button, EmptyState } from "@/components/ui/primitives";
import { cn } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type { ExperimentRecord } from "@/types/research";

const STATUS = {
  VERIFIED: { label: "Verified", tone: "verified", icon: CheckCircle2 },
  PRELIMINARY: { label: "Preliminary", tone: "warning", icon: CircleDashed },
  FAILED: { label: "Failed", tone: "danger", icon: XCircle },
  IN_PROGRESS: { label: "In progress", tone: "accent", icon: Clock },
  NOT_REPRODUCIBLE: { label: "Not reproducible", tone: "danger", icon: RotateCcw },
} as const;

const USE_TONE: Record<string, "accent" | "violet" | "warning" | "neutral"> = {
  yes: "accent",
  supplement: "violet",
  "sensitivity only": "warning",
  no: "neutral",
};

export function TriageMatrix() {
  const { experiments, inspect } = useWorkspace();
  const [query, setQuery] = useState("");
  const [status, setStatus] = useState("ALL");

  const matches = useMemo(() => {
    const q = query.trim().toLowerCase();
    return experiments.filter((e) => !q || Object.values(e).some((v) => String(v).toLowerCase().includes(q)));
  }, [experiments, query]);
  const shown = matches.filter((e) => status === "ALL" || e.status === status);

  const open = (e: ExperimentRecord) =>
    inspect({ kind: "experiment", id: e.experiment_id, title: e.description, subtitle: `Workstream ${e.workstream}`, data: e });

  const filters = [["ALL", "All"], ...Object.entries(STATUS).map(([k, s]) => [k, s.label])];

  return (
    <div className="flex h-full min-h-0 flex-col bg-surface">
      <div className="flex shrink-0 flex-wrap items-center gap-x-4 gap-y-2 border-b border-line px-5 py-2.5">
        <label className="relative w-60">
          <span className="sr-only">Search experiments</span>
          <Search className="pointer-events-none absolute left-2.5 top-1/2 h-3.5 w-3.5 -translate-y-1/2 text-ink-muted" />
          <input
            type="search"
            value={query}
            onChange={(e) => setQuery(e.target.value)}
            placeholder="Search ID, description, path"
            className="h-7.5 w-full rounded-md border border-line bg-panel pl-8 pr-2 text-xs text-ink placeholder:text-ink-muted focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent"
          />
        </label>
        <div className="flex flex-wrap gap-1.5" role="group" aria-label="Filter by status">
          {filters.map(([key, label]) => (
            <button
              key={key}
              type="button"
              aria-pressed={status === key}
              onClick={() => setStatus(key)}
              className={cn(
                "cursor-pointer rounded-md border px-2 py-1 text-[11px] font-medium focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent",
                status === key ? "border-accent/50 bg-accent-soft text-ink" : "border-line text-ink-secondary hover:text-ink"
              )}
            >
              {label}{" "}
              <span className="tabular-nums text-ink-muted">
                {key === "ALL" ? matches.length : matches.filter((e) => e.status === key).length}
              </span>
            </button>
          ))}
        </div>
        <span className="ml-auto text-[11px] tabular-nums text-ink-muted">
          {shown.length} of {experiments.length} experiments
        </span>
      </div>
      <div className="min-h-0 flex-1 overflow-auto">
        {shown.length === 0 ? (
          <EmptyState
            title="No matching experiments"
            description="No experiment matches this search and status."
            action={<Button onClick={() => { setQuery(""); setStatus("ALL"); }}>Clear filters</Button>}
          />
        ) : (
          <table className="w-full min-w-[720px] text-left text-xs">
            <thead className="sticky top-0 z-10 bg-panel text-[11px] text-ink-secondary">
              <tr>
                {["ID", "Experiment", "Status", "In manuscript", "Unit of inference"].map((h) => (
                  <th key={h} scope="col" className="whitespace-nowrap px-3 py-2 font-medium first:pl-5">{h}</th>
                ))}
              </tr>
            </thead>
            <tbody className="divide-y divide-line">
              {shown.map((e) => {
                const s = STATUS[e.status as keyof typeof STATUS];
                const Icon = s?.icon ?? CircleDashed;
                return (
                  <tr key={e.experiment_id} onClick={() => open(e)} className="cursor-pointer align-top hover:bg-elevated/60">
                    <td className="py-2.5 pl-5 pr-3">
                      <button
                        type="button"
                        onClick={(ev) => { ev.stopPropagation(); open(e); }}
                        className="cursor-pointer rounded font-mono text-[11px] font-medium text-accent hover:underline focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent"
                      >
                        {e.experiment_id}
                      </button>
                    </td>
                    <td className="max-w-md px-3 py-2.5">
                      <div className="text-ink">{e.description}</div>
                      <div className="mt-0.5 break-all font-mono text-[10.5px] text-ink-muted">{e.location}</div>
                    </td>
                    <td className="whitespace-nowrap px-3 py-2.5">
                      <Badge tone={s?.tone ?? "neutral"}>
                        <Icon className="h-3 w-3" /> {s?.label ?? e.status}
                      </Badge>
                    </td>
                    <td className="whitespace-nowrap px-3 py-2.5">
                      <Badge tone={USE_TONE[e.used_in_manuscript] ?? "neutral"}>{e.used_in_manuscript}</Badge>
                    </td>
                    <td className="px-3 py-2.5 text-ink-secondary">{e.unit_of_inference}</td>
                  </tr>
                );
              })}
            </tbody>
          </table>
        )}
      </div>
    </div>
  );
}
