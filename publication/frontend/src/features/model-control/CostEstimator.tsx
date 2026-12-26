import React, { useId, useState } from "react";
import { AlertTriangle, ShieldCheck } from "lucide-react";
import { PanelHeader, SegmentedControl, Surface } from "@/components/ui/primitives";
import { cn, formatUsd } from "@/lib/utils";
import type { ModelsPayload } from "@/types/research";
import { estimateRun, type RunProfile } from "./costModel";
import type { Routing } from "./RoutingMatrix";

export type ProfileId = "manuscript" | "development";

function Slider({
  label,
  value,
  onChange,
  min,
  max,
  step,
  format,
  hint,
}: {
  label: string;
  value: number;
  onChange: (n: number) => void;
  min: number;
  max: number;
  step: number;
  format: (n: number) => string;
  hint?: string;
}) {
  const id = useId();
  return (
    <div>
      <div className="flex items-baseline justify-between gap-3">
        <label htmlFor={id} className="text-xs font-medium text-ink">{label}</label>
        <output htmlFor={id} className="font-mono text-xs tabular-nums text-ink">{format(value)}</output>
      </div>
      <input
        id={id}
        type="range"
        min={min}
        max={max}
        step={step}
        value={value}
        aria-valuetext={format(value)}
        onChange={(e) => onChange(Number(e.target.value))}
        className="mt-1.5 w-full cursor-pointer accent-accent"
      />
      {hint && <p className="text-[11px] leading-snug text-ink-muted">{hint}</p>}
    </div>
  );
}

const tokens = (n: number) => n.toLocaleString("en-US");

export function CostEstimator({
  models,
  routing,
  profile,
  profileId,
  onProfileChange,
}: {
  models: ModelsPayload;
  routing: Routing;
  profile: RunProfile;
  profileId: ProfileId;
  onProfileChange: (p: ProfileId) => void;
}) {
  const [maxUsd, setMaxUsd] = useState(6);
  const [input, setInput] = useState(20_000);
  const [output, setOutput] = useState(5_000);

  const writer = models.prices.find((p) => p.model === routing.writer);
  const critic = models.prices.find((p) => p.model === routing.critic);
  // The runner applies the lower of --max-usd and the profile's own cap (0 means none set).
  const cap = profile.spendCapUsd > 0 ? Math.min(maxUsd, profile.spendCapUsd) : maxUsd;
  const est = writer && critic ? estimateRun(writer, critic, profile, input, output) : null;

  const verdict = !est
    ? null
    : est.parallelReserve > cap
      ? { ok: false, text: "The run would stop at Wave 3. The four parallel writers reserve more than the cap allows." }
      : est.expected > cap
        ? { ok: false, text: "The expected cost is above the cap, so the run would stop before it finishes." }
        : est.worst > cap
          ? { ok: true, text: "The expected cost fits. If calls run long, the runner stops before a call that could exceed the cap." }
          : { ok: true, text: "Even the worst case fits under the cap." };

  return (
    <Surface>
      <PanelHeader
        title="Preflight cost estimate"
        actions={
          <SegmentedControl
            value={profileId}
            onChange={onProfileChange}
            options={[{ value: "manuscript", label: "Manuscript" }, { value: "development", label: "Development" }]}
          />
        }
      />
      <div className="space-y-5 p-4">
        {est && verdict ? (
          <div>
            <div className="flex flex-wrap items-end gap-x-8 gap-y-3">
              <div>
                <div className="text-[11px] text-ink-secondary">Worst case</div>
                <div className="text-3xl font-semibold tracking-tight text-ink">{formatUsd(est.worst)}</div>
              </div>
              <div>
                <div className="text-[11px] text-ink-secondary">Expected</div>
                <div className="text-lg font-semibold tracking-tight text-ink">{formatUsd(est.expected)}</div>
              </div>
              <div>
                <div className="text-[11px] text-ink-secondary">Spend cap in force</div>
                <div className="text-lg font-semibold tracking-tight text-ink">{formatUsd(cap)}</div>
              </div>
            </div>
            <p
              className={cn(
                "mt-3 flex gap-2 rounded-lg border px-3 py-2 text-xs leading-relaxed text-ink",
                verdict.ok ? "border-verified/35 bg-verified/10" : "border-danger/35 bg-danger/10"
              )}
            >
              {verdict.ok ? (
                <ShieldCheck className="mt-0.5 h-3.5 w-3.5 shrink-0 text-verified" />
              ) : (
                <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-danger" />
              )}
              {verdict.text}
            </p>
          </div>
        ) : (
          <p className="rounded-lg border border-danger/35 bg-danger/10 px-3 py-2 text-xs text-ink">
            No price is recorded for the selected writer or critic, so the runner would refuse this run.
          </p>
        )}

        <Slider
          label="Hard spend cap (--max-usd)"
          value={maxUsd}
          onChange={setMaxUsd}
          min={0.25}
          max={20}
          step={0.25}
          format={(n) => `$${n.toFixed(2)}`}
          hint={
            profile.spendCapUsd > 0
              ? `This profile also caps spend at ${formatUsd(profile.spendCapUsd)}; the lower value applies.`
              : "This profile sets no cap of its own, so a paid run needs --max-usd."
          }
        />
        <Slider label="Input tokens per call" value={input} onChange={setInput} min={1_000} max={200_000} step={1_000} format={tokens} />
        <Slider
          label="Expected output tokens per call"
          value={Math.min(output, profile.maxOutputTokens || output)}
          onChange={setOutput}
          min={500}
          max={profile.maxOutputTokens || 40_000}
          step={500}
          format={tokens}
          hint="Includes thinking tokens. The worst case uses the profile maximum for every call."
        />

        {est && writer && critic && (
          <table className="w-full text-left text-[11px]">
            <thead className="border-b border-line text-ink-secondary">
              <tr>
                <th scope="col" className="py-1.5 font-medium">Role</th>
                <th scope="col" className="py-1.5 text-right font-medium">Calls</th>
                <th scope="col" className="py-1.5 text-right font-medium">Input / output rate</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-line tabular-nums text-ink">
              {[
                { role: "Writer, outline and revision", calls: est.writerCalls, p: writer },
                { role: "Reviewers", calls: est.criticCalls, p: critic },
              ].map((r) => (
                <tr key={r.role}>
                  <td className="py-1.5 pr-2">
                    {r.role}
                    <span className="block font-mono text-[10.5px] text-ink-muted">{r.p.model}</span>
                  </td>
                  <td className="py-1.5 text-right">{r.calls}</td>
                  <td className="py-1.5 text-right">${r.p.inputPer1M.toFixed(2)} / ${r.p.outputPer1M.toFixed(2)}</td>
                </tr>
              ))}
            </tbody>
          </table>
        )}
        <p className="text-[11px] leading-relaxed text-ink-muted">
          Failed calls and retries are not included. The runner's own preflight uses the real material sizes and is the
          figure to rely on.
        </p>

        <details className="rounded-lg border border-line">
          <summary className="cursor-pointer px-3 py-2 text-xs font-medium text-ink-secondary hover:text-ink">
            Parameters in {profileId}.yaml
          </summary>
          <dl className="grid grid-cols-[auto_1fr] gap-x-4 gap-y-1 border-t border-line px-3 py-2.5 font-mono text-[11px]">
            {Object.entries(models.profiles[profileId]).map(([k, v]) => (
              <React.Fragment key={k}>
                <dt className="text-ink-muted">{k}</dt>
                <dd className="break-all text-right text-ink">{String(v)}</dd>
              </React.Fragment>
            ))}
          </dl>
        </details>
      </div>
    </Surface>
  );
}
