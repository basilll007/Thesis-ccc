import React from "react";
import { Bar, BarChart, CartesianGrid, ResponsiveContainer, Tooltip, XAxis, YAxis } from "recharts";
import { PanelHeader, Surface } from "@/components/ui/primitives";
import { formatUsd } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type { ModelsPayload, UsageEntry } from "@/types/research";
import { AXIS, ChartTooltip, CURSOR, DataTable, GRID, useSeriesColors, type Row } from "../experiments/chartKit";
import { useRunBackends } from "./useRunBackends";

const sum = (rows: UsageEntry[], k: "usd" | "input" | "output") => rows.reduce((a, r) => a + (Number(r[k]) || 0), 0);

export function UsagePanel({ models }: { models: ModelsPayload }) {
  const { runs } = useWorkspace();
  const colors = useSeriesColors();
  const backends = useRunBackends(runs);
  const { usage } = models;

  // Stub runs log usage at list prices although nothing was billed, so take them out of the total.
  const stub = runs.filter((r) => backends?.[r.runId] === "stub").flatMap((r) => r.usage ?? []);
  const paid = stub.length > 0 ? runs.filter((r) => backends?.[r.runId] !== "stub").flatMap((r) => r.usage ?? []) : usage.entries;
  const totalUsd = stub.length > 0 ? sum(paid, "usd") : usage.totalUsd;
  const totalIn = stub.length > 0 ? sum(paid, "input") : usage.totalInputTokens;
  const totalOut = stub.length > 0 ? sum(paid, "output") : usage.totalOutputTokens;

  const stages: Row[] = [...new Set(paid.map((e) => e.stage))]
    .map((stage) => {
      const own = paid.filter((e) => e.stage === stage);
      return { stage, usd: sum(own, "usd"), input: sum(own, "input"), output: sum(own, "output"), calls: own.length };
    })
    .sort((a, b) => b.usd - a.usd);

  return (
    <Surface>
      <PanelHeader title="API usage" subtitle="From usage.jsonl in publication/runs" />
      <div className="space-y-4 p-4">
        {usage.entries.length > 0 && backends === null ? (
          <p className="text-xs text-ink-muted">Checking which runs were paid…</p>
        ) : paid.length === 0 ? (
          <div className="py-4 text-center">
            <p className="text-sm font-semibold text-ink">$0.00 — No paid runs recorded yet</p>
            <p className="mx-auto mt-1 max-w-sm text-xs leading-relaxed text-ink-muted">
              Cost per stage appears here after the first run that calls a paid model.
            </p>
          </div>
        ) : (
          <>
            <dl className="flex flex-wrap gap-x-8 gap-y-3">
              {[
                ["Total spend", formatUsd(totalUsd)],
                ["Input tokens", totalIn.toLocaleString()],
                ["Output tokens", totalOut.toLocaleString()],
              ].map(([k, v]) => (
                <div key={k}>
                  <dt className="text-[11px] text-ink-secondary">{k}</dt>
                  <dd className="text-lg font-semibold tracking-tight text-ink">{v}</dd>
                </div>
              ))}
            </dl>
            <div>
              <h3 className="text-xs font-semibold text-ink">Cost by stage</h3>
              <div className="mt-2" style={{ height: stages.length * 26 + 36 }}>
                <ResponsiveContainer>
                  <BarChart data={stages} layout="vertical" margin={{ left: 4, right: 16 }}>
                    <CartesianGrid {...GRID} horizontal={false} />
                    <XAxis type="number" {...AXIS} tickFormatter={(v) => formatUsd(Number(v))} />
                    <YAxis type="category" dataKey="stage" {...AXIS} width={128} interval={0} />
                    <Tooltip
                      cursor={CURSOR}
                      content={
                        <ChartTooltip
                          format={(v) => formatUsd(Number(v))}
                          detail={(r) => `${r.calls} calls, ${Number(r.input).toLocaleString()} in / ${Number(r.output).toLocaleString()} out`}
                        />
                      }
                    />
                    <Bar dataKey="usd" name="Cost" fill={colors[0]} radius={[0, 4, 4, 0]} maxBarSize={16} isAnimationActive={false} />
                  </BarChart>
                </ResponsiveContainer>
              </div>
            </div>
            <DataTable
              rows={stages}
              columns={[
                { key: "stage", label: "Stage" },
                { key: "calls", label: "Calls" },
                { key: "input", label: "Input", format: (v) => Number(v).toLocaleString() },
                { key: "output", label: "Output", format: (v) => Number(v).toLocaleString() },
                { key: "usd", label: "Cost", format: (v) => formatUsd(Number(v)) },
              ]}
            />
          </>
        )}
        {stub.length > 0 && (
          <p className="text-[11px] leading-relaxed text-ink-muted">
            Excludes {stub.length} offline stub calls. Their logs list {formatUsd(sum(stub, "usd"))} at list prices, but
            nothing was billed.
          </p>
        )}
      </div>
    </Surface>
  );
}
