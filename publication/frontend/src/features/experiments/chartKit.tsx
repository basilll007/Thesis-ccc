import React from "react";
import { useWorkspace } from "@/store/workspaceStore";

export type Row = Record<string, string | number | boolean | null>;

/**
 * Categorical series colours, checked for colour-vision separation on this app's
 * light (#ffffff) and dark (#10131a) surfaces. Order matters: assign from the first slot.
 */
const SERIES = {
  light: ["#257de0", "#f47230", "#00b894", "#6a4ce2"],
  dark: ["#338ced", "#e76624", "#00a888", "#9887ef"],
} as const;

export function useSeriesColors(): readonly string[] {
  return SERIES[useWorkspace().theme];
}

export const GRID = { stroke: "var(--border-line)" };
export const AXIS = {
  tick: { fill: "var(--text-secondary)", fontSize: 11 },
  axisLine: { stroke: "var(--border-strong)" },
  tickLine: false,
} as const;
export const REF_LINE = { stroke: "var(--text-secondary)", strokeWidth: 1.5, strokeDasharray: "6 4" };
export const CURSOR = { fill: "var(--text-muted)", fillOpacity: 0.1 };
export const ERROR_BAR = { stroke: "var(--text-ink)", strokeWidth: 1.25, width: 5 };
export const axisLabel = (value: string, vertical = false) =>
  vertical
    ? { value, angle: -90, position: "insideLeft" as const, fill: "var(--text-secondary)", fontSize: 11, style: { textAnchor: "middle" as const } }
    : { value, position: "insideBottom" as const, offset: -12, fill: "var(--text-secondary)", fontSize: 11 };
export const LEGEND = {
  verticalAlign: "top" as const,
  align: "left" as const,
  iconSize: 9,
  wrapperStyle: { fontSize: 11, paddingBottom: 10 },
  formatter: (value: string) => <span style={{ color: "var(--text-secondary)" }}>{value}</span>,
};

export const num = (v: unknown): number | null => (typeof v === "number" && Number.isFinite(v) ? v : null);
export const fixed = (v: unknown, d = 2): string => num(v)?.toFixed(d) ?? "—";
export const pct = (v: unknown, d = 0): string => (num(v) === null ? "—" : `${(num(v)! * 100).toFixed(d)}%`);
/** Offsets from the point estimate, the form Recharts error bars expect. */
export const ciOffsets = (value: unknown, low: unknown, high: unknown): [number, number] | undefined => {
  const [v, l, h] = [num(value), num(low), num(high)];
  return v === null || l === null || h === null ? undefined : [v - l, h - v];
};

interface TooltipEntry {
  name?: string | number;
  value?: unknown;
  color?: string;
  dataKey?: string | number;
  payload?: Row;
}

export function ChartTooltip({
  active,
  payload,
  label,
  title,
  format = (v) => fixed(v),
  detail,
}: {
  active?: boolean;
  payload?: TooltipEntry[];
  label?: string | number;
  title?: (label: string | number | undefined, row?: Row) => React.ReactNode;
  format?: (v: unknown, key?: string, row?: Row) => React.ReactNode;
  detail?: (row: Row) => React.ReactNode;
}) {
  if (!active || !payload?.length) return null;
  const row = payload[0].payload;
  return (
    <div className="max-w-72 rounded-lg border border-line-strong bg-surface px-3 py-2 text-[11px] text-ink shadow-lg">
      <div className="mb-1 font-semibold">{title ? title(label, row) : label}</div>
      {payload.map((p) => (
        <div key={String(p.dataKey ?? p.name)} className="flex items-center gap-2 py-px">
          <span className="h-2 w-2 shrink-0 rounded-sm" style={{ background: p.color }} />
          <span className="text-ink-secondary">{p.name}</span>
          <span className="ml-auto pl-3 font-mono tabular-nums">{format(p.value, String(p.dataKey), row)}</span>
        </div>
      ))}
      {row && detail && <div className="mt-1 border-t border-line pt-1 text-ink-secondary">{detail(row)}</div>}
    </div>
  );
}

export function ChartBlock({
  title,
  note,
  height = 320,
  children,
}: {
  title: string;
  note?: React.ReactNode;
  height?: number;
  children: React.ReactNode;
}) {
  return (
    <section className="min-w-0">
      <h3 className="text-[13px] font-semibold text-ink">{title}</h3>
      {note && <p className="mt-0.5 max-w-prose text-[11px] leading-relaxed text-ink-secondary">{note}</p>}
      <div className="mt-3" style={{ height }}>
        {children}
      </div>
    </section>
  );
}

export interface Column {
  key: string;
  label: string;
  format?: (v: unknown, row: Row) => React.ReactNode;
}

export function DataTable({ rows, columns }: { rows: Row[]; columns: Column[] }) {
  return (
    <details className="rounded-lg border border-line">
      <summary className="cursor-pointer px-3 py-2 text-xs font-medium text-ink-secondary hover:text-ink">
        Table of plotted values ({rows.length} rows)
      </summary>
      <div className="max-h-80 overflow-auto border-t border-line">
        <table className="w-full text-left text-[11px]">
          <thead className="sticky top-0 bg-panel text-ink-secondary">
            <tr>
              {columns.map((c) => (
                <th key={c.key} scope="col" className="whitespace-nowrap px-3 py-1.5 font-medium">
                  {c.label}
                </th>
              ))}
            </tr>
          </thead>
          <tbody className="divide-y divide-line tabular-nums text-ink">
            {rows.map((r, i) => (
              <tr key={i}>
                {columns.map((c) => (
                  <td key={c.key} className="whitespace-nowrap px-3 py-1.5">
                    {c.format ? c.format(r[c.key], r) : String(r[c.key] ?? "—")}
                  </td>
                ))}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </details>
  );
}

export function PillGroup<T extends string>({
  label,
  value,
  onChange,
  options,
}: {
  label: string;
  value: T;
  onChange: (v: T) => void;
  options: Array<{ value: T; label: string }>;
}) {
  return (
    <div className="flex flex-wrap items-center gap-1.5" role="group" aria-label={label}>
      <span className="mr-1 text-[11px] text-ink-muted">{label}</span>
      {options.map((o) => (
        <button
          key={o.value}
          type="button"
          aria-pressed={o.value === value}
          onClick={() => onChange(o.value)}
          className={`cursor-pointer rounded-md border px-2 py-1 text-[11px] font-medium transition-colors focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent ${
            o.value === value
              ? "border-accent/50 bg-accent-soft text-ink"
              : "border-line text-ink-secondary hover:border-line-strong hover:text-ink"
          }`}
        >
          {o.label}
        </button>
      ))}
    </div>
  );
}
