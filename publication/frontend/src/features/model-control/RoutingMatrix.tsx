import React from "react";
import { AlertTriangle } from "lucide-react";
import { Badge, PanelHeader, Surface } from "@/components/ui/primitives";
import type { ModelsPayload } from "@/types/research";
import type { RunProfile } from "./costModel";

export interface Routing {
  writer: string;
  critic: string;
  outline: string;
  development: string;
}

const FAMILIES = ["Gemini 4 Flagship", "Flash", "Flash-Lite", "Preview"];
const usd = (n: number) => `$${n.toFixed(2)}`;

export function RoutingMatrix({
  models,
  profile,
  routing,
  onChange,
}: {
  models: ModelsPayload;
  profile: RunProfile;
  routing: Routing;
  onChange: (role: keyof Routing, model: string) => void;
}) {
  const { prices, credentials } = models;
  // Longest name first, so "Flash-Lite" is not filed under "Flash".
  const familyOf = (f: string) =>
    [...FAMILIES].sort((a, b) => b.length - a.length).find((name) => f.startsWith(name)) ?? f;
  const groups = [...new Set([...FAMILIES, ...prices.map((p) => familyOf(p.family))])]
    .map((name) => ({ name, rows: prices.filter((p) => familyOf(p.family) === name) }))
    .filter((g) => g.rows.length > 0);

  const devModel = String(models.profiles.development.writer_model ?? "");
  const all = prices.map((p) => p.model);
  const roles: Array<{ role: keyof Routing; label: string; options: string[]; hint: string }> = [
    { role: "writer", label: "Writer", options: all, hint: `writer_model is ${profile.writerModel}` },
    { role: "critic", label: "Critic / Reviewer", options: all, hint: `critic_model is ${profile.criticModel}` },
    { role: "outline", label: "Outline", options: all, hint: "Preference only: the runner uses the writer model" },
    { role: "development", label: "Development", options: ["stub", ...(devModel ? [devModel] : [])], hint: "stub is offline and free" },
  ];
  const changed = routing.writer !== profile.writerModel || routing.critic !== profile.criticModel;

  return (
    <Surface className="overflow-hidden">
      <PanelHeader title="Model routing and pricing" subtitle="USD per 1M tokens, from config/prices.yaml" />
      <div className="grid grid-cols-2 gap-x-4 gap-y-3 border-b border-line p-4">
        {roles.map((r) => (
          <label key={r.role} className="flex min-w-0 flex-col gap-1 text-[11px] font-medium text-ink-secondary">
            {r.label}
            <select
              value={routing[r.role]}
              onChange={(e) => onChange(r.role, e.target.value)}
              className="h-8 w-full cursor-pointer rounded-md border border-line bg-elevated px-2 font-mono text-xs text-ink focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent"
            >
              {!r.options.includes(routing[r.role]) && <option value={routing[r.role]}>{routing[r.role]} (no price)</option>}
              {r.options.map((m) => (
                <option key={m} value={m}>{m}</option>
              ))}
            </select>
            <span className="font-normal leading-snug text-ink-muted">{r.hint}</span>
          </label>
        ))}
        {changed && (
          <p className="col-span-2 flex gap-2 rounded-lg border border-warning/35 bg-warning/10 px-2.5 py-2 text-[11px] text-ink">
            <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-warning" />
            These choices differ from the profile. They change the estimate only; edit the YAML file to use them in a run.
          </p>
        )}
      </div>
      <table className="w-full text-left text-xs">
        <thead className="bg-panel text-[11px] text-ink-secondary">
          <tr>
            <th scope="col" className="px-4 py-1.5 font-medium">Model</th>
            <th scope="col" className="px-2 py-1.5 text-right font-medium">Input</th>
            <th scope="col" className="px-4 py-1.5 text-right font-medium">Output</th>
          </tr>
        </thead>
        {groups.map((g) => (
          <tbody key={g.name} className="border-t border-line">
            <tr>
              <th scope="colgroup" colSpan={3} className="px-4 pb-1 pt-2.5 text-[11px] font-semibold text-ink-muted">
                {g.name}
                {g.name === "Preview" && <span className="font-normal"> (may be withdrawn; avoid for reproducible work)</span>}
              </th>
            </tr>
            {g.rows.map((p) => (
              <tr key={p.model}>
                <td className="px-4 py-1.5">
                  <span className="flex flex-wrap items-center gap-1.5">
                    <span className="font-mono text-ink">{p.model}</span>
                    {routing.writer === p.model && <Badge tone="accent">writer</Badge>}
                    {routing.critic === p.model && <Badge tone="violet">critic</Badge>}
                    {routing.outline === p.model && <Badge>outline</Badge>}
                  </span>
                </td>
                <td className="px-2 py-1.5 text-right tabular-nums text-ink">{usd(p.inputPer1M)}</td>
                <td className="px-4 py-1.5 text-right tabular-nums text-ink">{usd(p.outputPer1M)}</td>
              </tr>
            ))}
          </tbody>
        ))}
      </table>
      <div className="grid grid-cols-2 gap-3 border-t border-line p-4 text-[11px] leading-relaxed">
        <div className="rounded-lg border border-line p-3">
          <div className="flex items-center justify-between gap-2">
            <span className="text-xs font-semibold text-ink">OpenAI</span>
            <Badge>{credentials.openaiConfigured ? "key present" : "optional"}</Badge>
          </div>
          <p className="mt-1.5 text-ink-secondary">
            Not used by the pipeline. The runner refuses any model without a price in prices.yaml, and none is listed.
          </p>
        </div>
        <div className="rounded-lg border border-line p-3">
          <div className="flex items-center justify-between gap-2">
            <span className="text-xs font-semibold text-ink">Local stub</span>
            <Badge tone="verified">offline, $0.00</Badge>
          </div>
          <p className="mt-1.5 text-ink-secondary">
            Returns canned text to test the pipeline. Works only with the development profile and synthetic material.
          </p>
        </div>
      </div>
    </Surface>
  );
}
