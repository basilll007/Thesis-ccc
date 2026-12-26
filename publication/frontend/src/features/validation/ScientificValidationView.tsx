import { useState } from "react";
import {
  Copy,
  FileText,
  LockKeyhole,
  ShieldAlert,
  ShieldCheck,
} from "lucide-react";
import {
  Badge,
  Button,
  EmptyState,
  ErrorState,
  LoadingState,
  PanelHeader,
  SegmentedControl,
  StatusDot,
  Surface,
} from "@/components/ui/primitives";
import { useWorkspace } from "@/store/workspaceStore";
import type { ValidationPayload } from "@/types/research";
import { EngineCriticismsPanel } from "./EngineCriticismsPanel";

const tones = { RED: "danger", AMBER: "warning", GREEN: "verified" } as const;
const groupNames = {
  blocking_scope: "Blocking for Scope",
  blocking_wider: "Blocking for Wider Scope",
  withdrawn_defect: "Withdrawn Defects",
};
const tableStyle =
  "w-full text-left text-xs leading-relaxed [&_td]:align-top [&_td]:px-3 [&_td]:py-3 [&_th]:font-medium [&_th]:text-ink-muted [&_th]:bg-panel [&_th]:p-3 [&_tr]:border-b [&_tbody_tr:last-child]:border-0";

function inline(text: string) {
  return text.split(/(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)/g).map((part, i) =>
    part.startsWith("**") ? (
      <strong key={i}>{part.slice(2, -2)}</strong>
    ) : part.startsWith("*") && part.endsWith("*") ? (
      <em key={i}>{part.slice(1, -1)}</em>
    ) : part.startsWith("`") ? (
      <code key={i} className="rounded bg-panel px-1 text-[.9em]">
        {part.slice(1, -1)}
      </code>
    ) : (
      part
    ),
  );
}

function Filters({
  options,
  active,
  select,
}: {
  options: [string, number][];
  active: string;
  select: (s: string) => void;
}) {
  return (
    <div className="flex flex-wrap gap-1.5 px-3 py-3">
      {options.map(([name, count]) => (
        <button
          key={name}
          aria-pressed={name === active}
          onClick={() => select(name)}
          className="cursor-pointer rounded-full border px-3 py-1 text-[11px] font-medium text-ink-secondary hover:bg-panel aria-pressed:border-accent/40 aria-pressed:bg-accent-soft aria-pressed:text-accent"
        >
          {name} <span className="ml-1 tabular-nums opacity-75">{count}</span>
        </button>
      ))}
    </div>
  );
}

function Readiness({ data }: { data: ValidationPayload }) {
  const [filter, setFilter] = useState("All");
  const {
    checklist,
    overallReadiness,
    articleType,
    reviewerRisks,
    evidenceGaps,
  } = data;
  const rows = checklist.filter(
    (row) => filter === "All" || row.state === filter,
  );
  return (
    <div className="space-y-4">
      <Surface className="p-5">
        <div className="flex flex-wrap items-center gap-2">
          <Badge tone={tones[overallReadiness]}>
            <StatusDot tone={tones[overallReadiness]} />
            {overallReadiness}
          </Badge>
          <h2 className="text-base font-semibold tracking-tight">
            PLOS Computational Biology
          </h2>
        </div>
        <p className="my-3 max-w-3xl text-sm leading-relaxed">
          {data.overallSummary}
        </p>
        <p className="text-xs leading-relaxed text-ink-secondary">
          <strong>Article type · </strong>
          {inline(articleType)}
        </p>
        <div className="mt-4 flex h-1.5 gap-1" aria-hidden>
          {checklist.map((r, i) => (
            <span
              key={i}
              className={
                "flex-1 rounded-sm " +
                { RED: "bg-danger", GREEN: "bg-verified", AMBER: "bg-warning" }[
                  r.state
                ]
              }
            />
          ))}
        </div>
      </Surface>
      <div className="grid items-start gap-4 @min-[900px]:grid-cols-[1.7fr_1fr]">
        <Surface className="overflow-hidden">
          <PanelHeader title="Readiness Checklist" />
          <Filters
            options={["All", "RED", "AMBER", "GREEN"].map((s) => [
              s,
              checklist.filter((r) => s === "All" || r.state === s).length,
            ])}
            active={filter}
            select={setFilter}
          />
          <table className={tableStyle}>
            <thead>
              <tr>
                <th>State</th>
                <th>Requirement</th>
                <th>Action</th>
              </tr>
            </thead>
            <tbody>
              {rows.map((r) => (
                <tr key={r.requirement} className="hover:bg-panel/60">
                  <td>
                    <Badge tone={tones[r.state]}>{r.state}</Badge>
                  </td>
                  <td className="font-medium">{inline(r.requirement)}</td>
                  <td className="text-ink-secondary">{inline(r.action)}</td>
                </tr>
              ))}
            </tbody>
          </table>
          {!rows.length && (
            <p className="p-4 text-ink-muted">No matching requirements.</p>
          )}
        </Surface>
        <div className="space-y-4">
          <Surface>
            <PanelHeader
              title="Reviewer Risks"
              actions={<Badge>{reviewerRisks.length}</Badge>}
            />
            {reviewerRisks.map((r, i) => (
              <details
                key={r.title}
                open={i === 0}
                className="border-b p-4 last:border-0"
              >
                <summary className="cursor-pointer font-medium marker:text-warning">
                  {r.title}
                </summary>
                <p className="mt-2 leading-relaxed text-ink-secondary">
                  {inline(r.mitigation)}
                </p>
              </details>
            ))}
          </Surface>
          <Surface>
            <PanelHeader title="Evidence Gaps" />
            {Object.entries(groupNames).map(([key, label]) => {
              const gaps = evidenceGaps.filter((g) => g.category === key);
              return (
                <section key={key} className="border-b p-4 last:border-0">
                  <h3 className="mb-2 flex items-center justify-between font-semibold">
                    {label}
                    <Badge
                      tone={key === "blocking_scope" ? "danger" : "neutral"}
                    >
                      {gaps.length}
                    </Badge>
                  </h3>
                  {gaps.map((g) => (
                    <details key={g.id} className="py-1.5">
                      <summary className="cursor-pointer text-ink-secondary marker:text-ink-muted">
                        {inline(g.title)}
                      </summary>
                      <p className="mt-2 leading-relaxed">{inline(g.detail)}</p>
                    </details>
                  ))}
                </section>
              );
            })}
          </Surface>
        </div>
      </div>
    </div>
  );
}

function Ledger({ data }: { data: ValidationPayload }) {
  const { claims, inspect } = useWorkspace();
  const [filter, setFilter] = useState("All");
  const [feedback, setFeedback] = useState("");
  const groups: Record<string, string> = {
    Main: "main",
    Supplement: "supplement",
    "Quarantined/Excluded": "exclude",
  };
  const matching = (name: string) =>
    claims.filter((c) => name === "All" || c.manuscript_use === groups[name]);
  async function copyCommand() {
    try {
      await navigator.clipboard.writeText(data.approvalCommand);
      setFeedback("Copied");
    } catch {
      setFeedback("Select the command below to copy manually.");
    }
  }
  return (
    <div className="space-y-4">
      <div className="grid gap-3 @min-[800px]:grid-cols-[1.2fr_1fr]">
        <Surface className="min-w-0 space-y-3 border-warning/30 p-4">
          <div className="flex flex-wrap items-center gap-2">
            <LockKeyhole size={15} className="text-warning" />
            <h2 className="font-semibold">Human Author Approval Gate</h2>
            <Badge tone="warning">{data.claimsSummary.pending} pending</Badge>
          </div>
          <p className="leading-relaxed text-ink-secondary">
            Only a human author may approve claims. Review each record and
            replace the example name before running the command.
          </p>
          <div className="flex flex-wrap items-center gap-2">
            <Button size="xs" onClick={copyCommand}>
              <Copy size={12} /> Copy Command
            </Button>
            <span role="status">{feedback}</span>
          </div>
          <code className="block select-all rounded-md bg-panel p-2 text-[11px] leading-relaxed break-all">
            {data.approvalCommand}
          </code>
        </Surface>
        <Surface className="space-y-3 border-danger/30 p-4 leading-relaxed text-ink-secondary">
          <h2 className="flex items-center gap-2 font-semibold text-danger">
            <ShieldAlert size={16} />
            Quarantined Claims Guard (C15–C18)
          </h2>
          <p>
            Keep all four claims out of manuscript text. Two results are
            permanently excluded.
          </p>
          <p>
            <strong className="text-ink">C17</strong> pooled overlapping cohorts
            and counted the same tumours twice. GSE28735 is part of GSE62452.
          </p>
          <p>
            <strong className="text-ink">C18</strong> used a graph that dropped
            each cell’s nearest neighbour. The fix does not validate the original verdicts.
          </p>
        </Surface>
      </div>
      <Surface className="overflow-hidden">
        <PanelHeader
          title="Claims Evidence Ledger"
          subtitle="Select a record to inspect its full provenance."
        />
        <Filters
          options={["All", ...Object.keys(groups)].map((s) => [
            s,
            matching(s).length,
          ])}
          active={filter}
          select={setFilter}
        />
        <div className="overflow-x-auto">
          <table className={tableStyle + " min-w-[760px]"}>
            <thead>
              <tr>
                <th className="w-[31%]">Claim / Dataset</th>
                <th>Verification / Author</th>
                <th>Statistical test</th>
                <th>Uncertainty</th>
                <th>Commit / Artifact SHA-256</th>
              </tr>
            </thead>
            <tbody>
              {matching(filter).map((c) => {
                const open = () =>
                  inspect({
                    kind: "claim",
                    id: c.claim_id,
                    title: c.claim_id,
                    subtitle: c.dataset_id,
                    data: c,
                  });
                return (
                  <tr
                    key={c.claim_id}
                    className="cursor-pointer text-ink-secondary hover:bg-accent-soft focus-within:bg-accent-soft"
                    onClick={open}
                  >
                    <td>
                      <button className="cursor-pointer font-mono font-bold text-accent">
                        {c.claim_id} ↗
                      </button>{" "}
                      <span className="text-ink-muted">{c.manuscript_use}</span>
                      <p className="my-1 line-clamp-3 text-ink">
                        {c.claim_text}
                      </p>
                      {c.dataset_id}
                    </td>
                    <td>
                      <Badge
                        tone={
                          c.verification_status === "VERIFIED"
                            ? "verified"
                            : c.verification_status === "PRELIMINARY"
                              ? "warning"
                              : "danger"
                        }
                      >
                        {c.verification_status}
                      </Badge>
                      <br />
                      <Badge
                        className="mt-2"
                        tone={
                          c.author_approval === "APPROVED"
                            ? "verified"
                            : "warning"
                        }
                      >
                        {c.author_approval}
                      </Badge>
                    </td>
                    <td>{c.statistical_test}</td>
                    <td>{c.uncertainty}</td>
                    <td className="font-mono text-[11px]">
                      <span title={c.git_commit}>
                        {c.git_commit.slice(0, 12)}
                      </span>
                      <div
                        className="mt-2 text-ink-muted"
                        title={c.artifact_sha256}
                      >
                        {c.artifact_sha256.slice(0, 12) || "—"}
                      </div>
                    </td>
                  </tr>
                );
              })}
            </tbody>
          </table>
        </div>
      </Surface>
    </div>
  );
}

function Reports({ data }: { data: ValidationPayload }) {
  const [id, setId] = useState("");
  const current = data.critiques.find((d) => d.id === id) ?? data.critiques[0];
  if (!current)
    return (
      <EmptyState
        title="No reports"
        description="No critique documents are available."
      />
    );
  return (
    <Surface className="grid h-full min-h-0 grid-rows-[auto_1fr] overflow-hidden @min-[650px]:grid-cols-[26%_1fr] @min-[650px]:grid-rows-1">
      <nav className="max-h-40 overflow-auto border-r bg-panel/40 p-2 @min-[650px]:max-h-none">
        {data.critiques.map((d) => (
          <button
            key={d.id}
            onClick={() => setId(d.id)}
            aria-pressed={current === d}
            className="flex w-full cursor-pointer items-start gap-2 rounded-lg p-3 text-left font-medium leading-relaxed hover:bg-panel aria-pressed:bg-accent-soft aria-pressed:text-accent"
          >
            <FileText size={14} className="mt-0.5 shrink-0" />
            {d.title}
          </button>
        ))}
      </nav>
      <article
        key={current.id}
        className="min-w-0 overflow-auto p-6 text-sm leading-7 [overflow-wrap:anywhere]"
      >
        <div className="font-mono text-[11px] text-ink-muted">
          {current.path}
        </div>
        {current.content
          .trim()
          .split(/\n\s*\n/)
          .map((block, i) => {
            if (block.startsWith("|")) {
              const [header, ...rows] = block
                .split("\n")
                .map((line) => line.split("|").slice(1, -1));
              return (
                <div key={i} className="my-4 overflow-auto">
                  <table className={tableStyle + " min-w-[480px]"}>
                    <thead>
                      <tr>
                        {header.map((h, j) => (
                          <th key={j}>{h}</th>
                        ))}
                      </tr>
                    </thead>
                    <tbody>
                      {rows.slice(1).map((row, k) => (
                        <tr key={k}>
                          {row.map((cell, j) => (
                            <td key={j}>{inline(cell)}</td>
                          ))}
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              );
            }
            return block.split("\n").map((line, j) => {
              const key = i + "-" + j;
              if (line.startsWith("# "))
                return (
                  <h2 key={key} className="mt-3 mb-5 font-editorial text-3xl">
                    {line.slice(2)}
                  </h2>
                );
              if (line.startsWith("##"))
                return (
                  <h3
                    key={key}
                    className="mt-6 mb-2 border-t pt-4 font-semibold"
                  >
                    {inline(line.replace(/^#+ /, ""))}
                  </h3>
                );
              return (
                <p key={key} className="mb-3 text-ink-secondary">
                  {inline(line)}
                </p>
              );
            });
          })}
      </article>
    </Surface>
  );
}

export function ScientificValidationView() {
  const { validation, error, refreshAll } = useWorkspace();
  const [tab, setTab] = useState("ready");
  if (!validation)
    return error ? (
      <ErrorState message={error} onRetry={refreshAll} />
    ) : (
      <LoadingState />
    );
  return (
    <div className="@container flex h-full flex-col text-xs">
      <div className="flex shrink-0 items-center gap-3 overflow-auto border-b bg-surface px-4 py-3">
        <ShieldCheck size={18} className="shrink-0 text-accent" />
        <SegmentedControl
          className="whitespace-nowrap"
          value={tab}
          onChange={setTab}
          options={[
            { value: "ready", label: "Readiness & Risks" },
            {
              value: "ledger",
              label: "Claims Evidence Ledger",
              count: validation.claimsSummary.total,
            },
            {
              value: "reports",
              label: "Peer Critique Reports",
              count: validation.critiques.length,
            },
            {
              value: "engine-criticisms",
              label: "Engine Criticisms & Materiality",
            },
          ]}
        />
      </div>
      <div key={tab} className="min-h-0 flex-1 overflow-auto p-4">
        {tab === "ready" ? (
          <Readiness data={validation} />
        ) : tab === "ledger" ? (
          <Ledger data={validation} />
        ) : tab === "engine-criticisms" ? (
          <EngineCriticismsPanel />
        ) : (
          <Reports data={validation} />
        )}
      </div>
    </div>
  );
}
