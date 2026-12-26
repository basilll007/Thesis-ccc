import React, { useMemo } from "react";
import { Command } from "cmdk";
import {
  Activity,
  BookOpen,
  Cpu,
  FileCode2,
  FlaskConical,
  FolderGit2,
  GitBranch,
  Moon,
  Network,
  PanelRight,
  RefreshCw,
  Search,
  ShieldCheck,
  Sun,
  X,
  ExternalLink,
  Hash,
  FileText,
  Sparkles,
} from "lucide-react";
import { Panel, PanelGroup, PanelResizeHandle } from "react-resizable-panels";
import { Badge, Button, StatusDot } from "@/components/ui/primitives";
import { cn, formatUsd, shortSha } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type {
  ClaimRecord,
  ExperimentRecord,
  FigureRecord,
  ReferenceRecord,
  ViewId,
} from "@/types/research";

const NAV_ITEMS: Array<{
  id: ViewId;
  label: string;
  shortLabel: string;
  shortcut: string;
  icon: React.ComponentType<{ className?: string }>;
  description: string;
}> = [
  {
    id: "workspace",
    label: "Project Workspace",
    shortLabel: "Workspace",
    shortcut: "1",
    icon: FolderGit2,
    description: "Browse repository files, datasets, artifacts & workstreams",
  },
  {
    id: "intelligence",
    label: "Research Intelligence",
    shortLabel: "Graph",
    shortcut: "2",
    icon: Network,
    description: "Interactive knowledge graph & mind map linking claims, experiments & refs",
  },
  {
    id: "agents",
    label: "Agent Mission Control",
    shortLabel: "Agents",
    shortcut: "3",
    icon: Activity,
    description: "Live agent activity, real-time SSE timeline, Frame & Write launcher",
  },
  {
    id: "literature",
    label: "Literature Explorer",
    shortLabel: "Literature",
    shortcut: "4",
    icon: BookOpen,
    description: "Verified Crossref/Europe PMC references, citation graph & research gaps",
  },
  {
    id: "manuscript",
    label: "Manuscript Studio",
    shortLabel: "Manuscript",
    shortcut: "5",
    icon: FileCode2,
    description: "LaTeX editor, live TinyTeX PDF preview, anti-slop & evidence linking",
  },
  {
    id: "experiments",
    label: "Experiment Explorer",
    shortLabel: "Experiments",
    shortcut: "6",
    icon: FlaskConical,
    description: "Compare 32 experiments, real calibration & spillover plots, figure audit",
  },
  {
    id: "validation",
    label: "Scientific Validation",
    shortLabel: "Validation",
    shortcut: "7",
    icon: ShieldCheck,
    description: "PLOS readiness matrix, claim provenance ledger & withdrawn guards",
  },
  {
    id: "models",
    label: "Model Control Center",
    shortLabel: "Models",
    shortcut: "8",
    icon: Cpu,
    description: "Gemini, OpenAI & local model routing, spend caps & credential safety",
  },
];

function InspectorPanel() {
  const { inspectorTarget, inspect, setActiveView, workspace, claims, validation } = useWorkspace();

  if (!inspectorTarget) {
    return (
      <div className="flex h-full flex-col bg-surface">
        <div className="flex items-center justify-between border-b border-line px-3.5 py-2.5">
          <span className="text-[11px] font-semibold uppercase tracking-wider text-ink-muted">
            Scientific Inspector
          </span>
          <span className="font-mono text-[10px] text-ink-muted">⌘.</span>
        </div>
        <div className="flex-1 overflow-y-auto p-4 space-y-4">
          <div className="rounded-lg border border-line bg-panel/60 p-3">
            <div className="text-[11px] font-medium text-ink-muted">Active Publication Target</div>
            <div className="mt-1 font-editorial text-base font-medium text-ink">
              {workspace?.journal?.name ?? "PLOS Computational Biology"}
            </div>
            <div className="mt-1 text-xs text-ink-secondary">
              {workspace?.journal?.article_type ?? "Research Article"}
            </div>
          </div>

          <div className="space-y-2">
            <div className="text-[11px] font-semibold uppercase tracking-wider text-ink-muted">
              Integrity Guardrails
            </div>
            <div className="rounded-lg border border-line bg-panel/40 p-3 space-y-2 text-xs">
              <div className="flex items-center justify-between">
                <span className="text-ink-secondary">Verified usable claims</span>
                <span className="font-mono tabular-nums text-verified">
                  {claims.filter((c) => c.manuscript_use !== "exclude" && c.verification_status === "VERIFIED").length} /{" "}
                  {claims.filter((c) => c.manuscript_use !== "exclude").length}
                </span>
              </div>
              <div className="flex items-center justify-between">
                <span className="text-ink-secondary">Quarantined (do not cite)</span>
                <span className="font-mono tabular-nums text-danger">
                  {claims.filter((c) => c.manuscript_use === "exclude").length}
                </span>
              </div>
              <div className="flex items-center justify-between">
                <span className="text-ink-secondary">Pending author approvals</span>
                <span className="font-mono tabular-nums text-warning">
                  {validation?.claimsSummary.pending ?? 0}
                </span>
              </div>
            </div>
          </div>

          <div className="rounded-lg border border-dashed border-line-strong p-3 text-xs text-ink-muted leading-relaxed">
            Select any claim, graph node, reference, experiment, or agent wave anywhere in the workspace to inspect full SHA-256 provenance, statistical tests, and citations here.
          </div>

          <div className="pt-2 space-y-1.5">
            <div className="text-[11px] font-semibold uppercase tracking-wider text-ink-muted">
              Keyboard Shortcuts
            </div>
            <div className="grid grid-cols-2 gap-1.5 text-[11px] text-ink-secondary">
              <div className="flex items-center justify-between rounded bg-panel px-2 py-1">
                <span>Command</span>
                <kbd className="font-mono text-[10px] text-ink-muted">⌘K</kbd>
              </div>
              <div className="flex items-center justify-between rounded bg-panel px-2 py-1">
                <span>Inspector</span>
                <kbd className="font-mono text-[10px] text-ink-muted">⌘.</kbd>
              </div>
              <div className="flex items-center justify-between rounded bg-panel px-2 py-1">
                <span>Theme</span>
                <kbd className="font-mono text-[10px] text-ink-muted">⌘⇧L</kbd>
              </div>
              <div className="flex items-center justify-between rounded bg-panel px-2 py-1">
                <span>Views</span>
                <kbd className="font-mono text-[10px] text-ink-muted">1–8</kbd>
              </div>
            </div>
          </div>
        </div>
      </div>
    );
  }

  return (
    <div className="flex h-full flex-col bg-surface">
      <div className="flex items-center justify-between gap-2 border-b border-line px-3.5 py-2.5">
        <div className="flex items-center gap-2 min-w-0">
          <Badge tone="accent" className="uppercase text-[10px]">
            {inspectorTarget.kind}
          </Badge>
          <span className="text-xs font-semibold text-ink truncate">{inspectorTarget.id}</span>
        </div>
        <button
          type="button"
          onClick={() => inspect(null)}
          className="rounded p-1 text-ink-muted hover:bg-elevated hover:text-ink cursor-pointer"
          aria-label="Clear inspector"
        >
          <X className="h-3.5 w-3.5" />
        </button>
      </div>

      <div className="flex-1 overflow-y-auto p-4 space-y-4">
        <div>
          <h3 className="font-editorial text-[15px] font-medium leading-snug text-ink">
            {inspectorTarget.title}
          </h3>
          {inspectorTarget.subtitle && (
            <p className="mt-1 text-xs text-ink-muted">{inspectorTarget.subtitle}</p>
          )}
        </div>

        {inspectorTarget.kind === "claim" && (() => {
          const c = inspectorTarget.data as ClaimRecord;
          const isExcluded = c.manuscript_use === "exclude";
          return (
            <div className="space-y-3 text-xs">
              <div className="flex flex-wrap gap-1.5">
                <Badge tone={c.verification_status === "VERIFIED" ? "verified" : c.verification_status === "NOT_REPRODUCIBLE" ? "danger" : "warning"}>
                  {c.verification_status}
                </Badge>
                <Badge tone={isExcluded ? "danger" : c.manuscript_use === "main" ? "accent" : "violet"}>
                  use: {c.manuscript_use}
                </Badge>
                <Badge tone={c.author_approval === "APPROVED" ? "verified" : "warning"}>
                  approval: {c.author_approval}
                </Badge>
              </div>
              <p className="font-editorial text-[13.5px] leading-relaxed text-ink bg-panel/60 rounded-lg p-3 border border-line">
                {c.claim_text}
              </p>
              <dl className="space-y-2 border-t border-line pt-3">
                <div>
                  <dt className="text-[10px] uppercase tracking-wider text-ink-muted">Dataset &amp; Sample</dt>
                  <dd className="mt-0.5 text-ink-secondary">{c.dataset_id} · {c.sample_count}</dd>
                </div>
                <div>
                  <dt className="text-[10px] uppercase tracking-wider text-ink-muted">Statistical Test</dt>
                  <dd className="mt-0.5 text-ink-secondary">{c.statistical_test}</dd>
                </div>
                <div>
                  <dt className="text-[10px] uppercase tracking-wider text-ink-muted">Uncertainty / Caveat</dt>
                  <dd className="mt-0.5 text-ink-secondary">{c.uncertainty}</dd>
                </div>
                <div>
                  <dt className="text-[10px] uppercase tracking-wider text-ink-muted">Evidence Artifact</dt>
                  <dd className="mt-0.5 font-mono text-[11px] text-accent break-all">{c.evidence_artifact}</dd>
                </div>
                <div>
                  <dt className="text-[10px] uppercase tracking-wider text-ink-muted">Producing Script</dt>
                  <dd className="mt-0.5 font-mono text-[11px] text-ink-secondary break-all">{c.producing_script}</dd>
                </div>
                <div className="grid grid-cols-2 gap-2 pt-1">
                  <div className="rounded bg-panel p-2">
                    <div className="text-[10px] text-ink-muted flex items-center gap-1"><GitBranch className="h-3 w-3" /> Commit</div>
                    <div className="font-mono text-[11px] text-ink mt-0.5">{c.git_commit}</div>
                  </div>
                  <div className="rounded bg-panel p-2">
                    <div className="text-[10px] text-ink-muted flex items-center gap-1"><Hash className="h-3 w-3" /> Artifact SHA</div>
                    <div className="font-mono text-[11px] text-ink mt-0.5">{shortSha(c.artifact_sha256)}</div>
                  </div>
                </div>
              </dl>
              <Button size="sm" variant="outline" className="w-full" onClick={() => setActiveView("validation")}>
                Open in Validation Ledger
              </Button>
            </div>
          );
        })()}

        {inspectorTarget.kind === "reference" && (() => {
          const r = inspectorTarget.data as ReferenceRecord;
          return (
            <div className="space-y-3 text-xs">
              <div className="flex flex-wrap gap-1.5">
                <Badge tone="verified">{r.status}</Badge>
                <Badge tone="neutral">{r.topic}</Badge>
                <Badge tone="neutral">{r.year}</Badge>
              </div>
              <div className="text-ink-secondary">{r.authors}</div>
              <div className="font-medium text-ink">
                {r.venue} {r.volume ? `${r.volume}` : ""}{r.issue ? `(${r.issue})` : ""}{r.pages ? `, ${r.pages}` : ""}
              </div>
              {r.supports && (
                <div className="rounded-lg bg-accent-soft border border-accent/20 p-2.5 text-ink">
                  <div className="text-[10px] uppercase tracking-wider text-accent font-semibold">Supports</div>
                  <div className="mt-1">{r.supports}</div>
                </div>
              )}
              {r.abstract && (
                <div>
                  <div className="text-[10px] uppercase tracking-wider text-ink-muted mb-1">Abstract</div>
                  <p className="font-editorial text-[13px] leading-relaxed text-ink-secondary">{r.abstract}</p>
                </div>
              )}
              <div className="flex flex-col gap-1.5 pt-2 border-t border-line font-mono text-[11px]">
                <a
                  href={`https://doi.org/${r.doi}`}
                  target="_blank"
                  rel="noreferrer"
                  className="inline-flex items-center gap-1 text-accent hover:underline"
                >
                  DOI: {r.doi} <ExternalLink className="h-3 w-3" />
                </a>
                {r.pmid && <span className="text-ink-muted">PMID: {r.pmid}</span>}
                <span className="text-verified">Retraction check: {r.retraction_status}</span>
              </div>
            </div>
          );
        })()}

        {inspectorTarget.kind === "experiment" && (() => {
          const e = inspectorTarget.data as ExperimentRecord;
          return (
            <div className="space-y-3 text-xs">
              <div className="flex flex-wrap gap-1.5">
                <Badge tone={e.status === "VERIFIED" ? "verified" : e.status === "FAILED" || e.status === "NOT_REPRODUCIBLE" ? "danger" : "warning"}>
                  {e.status}
                </Badge>
                <Badge tone={e.used_in_manuscript === "yes" ? "accent" : "neutral"}>
                  manuscript: {e.used_in_manuscript}
                </Badge>
              </div>
              <p className="text-ink-secondary leading-relaxed">{e.reason}</p>
              <dl className="space-y-2 border-t border-line pt-3">
                <div>
                  <dt className="text-[10px] uppercase tracking-wider text-ink-muted">Unit of Inference</dt>
                  <dd className="mt-0.5 text-ink">{e.unit_of_inference}</dd>
                </div>
                <div>
                  <dt className="text-[10px] uppercase tracking-wider text-ink-muted">Location</dt>
                  <dd className="mt-0.5 font-mono text-[11px] text-accent break-all">{e.location}</dd>
                </div>
              </dl>
            </div>
          );
        })()}

        {inspectorTarget.kind === "figure" && (() => {
          const f = inspectorTarget.data as FigureRecord;
          return (
            <div className="space-y-3 text-xs">
              <div className="overflow-hidden rounded-lg border border-line bg-white p-1">
                <img src={f.assetUrl} alt={f.figure_id} className="w-full h-auto object-contain rounded" />
              </div>
              <p className="font-editorial text-[13px] leading-relaxed text-ink">{f.caption}</p>
              {f.submission_issues && (
                <div className="rounded-lg border border-warning/30 bg-warning/10 p-2.5 text-warning">
                  <div className="text-[10px] font-semibold uppercase tracking-wider">PLOS Submission Action</div>
                  <div className="mt-1 text-ink">{f.submission_issues}</div>
                </div>
              )}
              <div className="font-mono text-[11px] text-ink-muted space-y-1">
                <div>Script: {f.producing_script}</div>
                <div>Data: {f.data_source}</div>
                <div>SHA: {shortSha(f.sha256)}</div>
              </div>
            </div>
          );
        })()}

        {!["claim", "reference", "experiment", "figure"].includes(inspectorTarget.kind) && (
          <pre className="rounded-lg border border-line bg-panel p-3 font-mono text-[11px] text-ink-secondary whitespace-pre-wrap break-words overflow-x-auto">
            {JSON.stringify(inspectorTarget.data, null, 2)}
          </pre>
        )}
      </div>
    </div>
  );
}

function CommandPalette() {
  const {
    commandOpen,
    setCommandOpen,
    setActiveView,
    toggleTheme,
    claims,
    references,
    experiments,
    inspect,
  } = useWorkspace();

  if (!commandOpen) return null;

  return (
    <div
      className="fixed inset-0 z-50 flex items-start justify-center bg-black/55 pt-[14vh] backdrop-blur-[2px]"
      onClick={() => setCommandOpen(false)}
    >
      <div
        className="w-full max-w-xl overflow-hidden rounded-xl border border-line-strong bg-surface shadow-2xl"
        onClick={(e) => e.stopPropagation()}
      >
        <Command className="flex flex-col">
          <div className="flex items-center gap-2 border-b border-line px-3.5 py-2.5">
            <Search className="h-4 w-4 text-ink-muted" />
            <Command.Input
              autoFocus
              placeholder="Jump to workspace, claim (C01–C18), experiment, citation, or action…"
              className="w-full bg-transparent text-sm text-ink placeholder:text-ink-muted focus:outline-none"
            />
            <kbd className="rounded border border-line bg-panel px-1.5 py-0.5 font-mono text-[10px] text-ink-muted">
              ESC
            </kbd>
          </div>
          <Command.List className="max-h-[380px] overflow-y-auto p-2 text-xs">
            <Command.Empty className="py-8 text-center text-ink-muted">
              No matching research artifact or command.
            </Command.Empty>

            <Command.Group heading="Workspaces" className="px-2 py-1 text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
              {NAV_ITEMS.map((item) => {
                const Icon = item.icon;
                return (
                  <Command.Item
                    key={item.id}
                    value={`${item.label} ${item.description}`}
                    onSelect={() => {
                      setActiveView(item.id);
                      setCommandOpen(false);
                    }}
                    className="flex items-center justify-between rounded-lg px-2.5 py-2 text-ink cursor-pointer aria-selected:bg-accent-soft aria-selected:text-accent"
                  >
                    <div className="flex items-center gap-2.5">
                      <Icon className="h-3.5 w-3.5" />
                      <span className="font-medium">{item.label}</span>
                    </div>
                    <kbd className="font-mono text-[10px] opacity-60">{item.shortcut}</kbd>
                  </Command.Item>
                );
              })}
            </Command.Group>

            <Command.Group heading="Verified Claims" className="mt-2 px-2 py-1 text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
              {claims.slice(0, 18).map((c) => (
                <Command.Item
                  key={c.claim_id}
                  value={`${c.claim_id} ${c.claim_text} ${c.dataset_id}`}
                  onSelect={() => {
                    inspect({
                      kind: "claim",
                      id: c.claim_id,
                      title: `${c.claim_id} · ${c.claim_type}`,
                      subtitle: c.dataset_id,
                      data: c,
                    });
                    setCommandOpen(false);
                  }}
                  className="flex items-center gap-2.5 rounded-lg px-2.5 py-2 text-ink cursor-pointer aria-selected:bg-accent-soft"
                >
                  <FileText className="h-3.5 w-3.5 text-ink-muted shrink-0" />
                  <span className="font-mono text-[11px] font-semibold text-accent shrink-0">{c.claim_id}</span>
                  <span className="truncate text-ink-secondary">{c.claim_text}</span>
                </Command.Item>
              ))}
            </Command.Group>

            <Command.Group heading="Verified References" className="mt-2 px-2 py-1 text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
              {references.slice(0, 12).map((r) => (
                <Command.Item
                  key={r.key}
                  value={`${r.key} ${r.title} ${r.authors} ${r.venue}`}
                  onSelect={() => {
                    inspect({
                      kind: "reference",
                      id: r.key,
                      title: r.title,
                      subtitle: `${r.venue} (${r.year})`,
                      data: r,
                    });
                    setActiveView("literature");
                    setCommandOpen(false);
                  }}
                  className="flex items-center gap-2.5 rounded-lg px-2.5 py-2 text-ink cursor-pointer aria-selected:bg-accent-soft"
                >
                  <BookOpen className="h-3.5 w-3.5 text-ink-muted shrink-0" />
                  <span className="font-mono text-[11px] text-verified shrink-0">{r.key}</span>
                  <span className="truncate text-ink-secondary">{r.title}</span>
                </Command.Item>
              ))}
            </Command.Group>

            <Command.Group heading="Experiments" className="mt-2 px-2 py-1 text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
              {experiments.slice(0, 10).map((e) => (
                <Command.Item
                  key={e.experiment_id}
                  value={`${e.experiment_id} ${e.description} ${e.status}`}
                  onSelect={() => {
                    inspect({
                      kind: "experiment",
                      id: e.experiment_id,
                      title: e.description,
                      subtitle: `Workstream ${e.workstream} · ${e.unit_of_inference}`,
                      data: e,
                    });
                    setActiveView("experiments");
                    setCommandOpen(false);
                  }}
                  className="flex items-center gap-2.5 rounded-lg px-2.5 py-2 text-ink cursor-pointer aria-selected:bg-accent-soft"
                >
                  <FlaskConical className="h-3.5 w-3.5 text-ink-muted shrink-0" />
                  <span className="font-mono text-[11px] text-violet shrink-0">{e.experiment_id}</span>
                  <span className="truncate text-ink-secondary">{e.description}</span>
                </Command.Item>
              ))}
            </Command.Group>

            <Command.Group heading="Actions" className="mt-2 px-2 py-1 text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
              <Command.Item
                value="toggle theme dark light"
                onSelect={() => {
                  toggleTheme();
                  setCommandOpen(false);
                }}
                className="flex items-center gap-2.5 rounded-lg px-2.5 py-2 text-ink cursor-pointer aria-selected:bg-accent-soft"
              >
                <Sparkles className="h-3.5 w-3.5 text-accent" />
                <span>Toggle Dark / Light Editorial Theme</span>
              </Command.Item>
            </Command.Group>
          </Command.List>
        </Command>
      </div>
    </div>
  );
}

export function AppShell({ children }: { children: React.ReactNode }) {
  const {
    activeView,
    setActiveView,
    theme,
    toggleTheme,
    setCommandOpen,
    inspectorOpen,
    setInspectorOpen,
    health,
    workspace,
    models,
    runs,
    setActiveRunId,
    refreshAll,
    loading,
  } = useWorkspace();

  const attentionRun = useMemo(
    () =>
      runs.find(
        (r) =>
          r.status === "proposing" ||
          r.status === "waiting_approval" ||
          r.status === "waiting"
      ) ?? null,
    [runs]
  );

  const currentNav = useMemo(
    () => NAV_ITEMS.find((n) => n.id === activeView) ?? NAV_ITEMS[0],
    [activeView]
  );

  const totalSpend = models?.usage.totalUsd ?? 0;

  return (
    <div className="flex h-screen w-screen flex-col overflow-hidden bg-canvas text-ink">
      {/* Top Mission Control Bar */}
      <header className="flex h-11 shrink-0 items-center justify-between gap-3 border-b border-line bg-surface px-3">
        <div className="flex items-center gap-3 min-w-0">
          <div className="flex items-center gap-2">
            <div className="flex h-6.5 w-6.5 items-center justify-center rounded-md border border-accent/35 bg-accent-soft text-accent font-mono text-[11px] font-bold">
              BP
            </div>
            <div className="flex items-baseline gap-1.5">
              <span className="text-[13px] font-semibold tracking-tight text-ink">
                BioPaperStudio
              </span>
              <span className="hidden sm:inline text-[11px] text-ink-muted font-mono">
                / {workspace?.projectName ?? "Thesis-ccc"}
              </span>
            </div>
          </div>

          <div className="hidden md:flex items-center gap-2 pl-2 border-l border-line">
            <Badge tone="neutral" className="font-mono text-[10px]">
              <GitBranch className="h-3 w-3 text-ink-muted" />
              {health?.gitHead ? health.gitHead.slice(0, 7) : "main"}
            </Badge>
            <Badge tone="accent" className="text-[11px]">
              {workspace?.journal?.name ?? "PLOS Computational Biology"}
            </Badge>
            {workspace?.readinessSummary && (
              <Badge
                tone={
                  workspace.readinessSummary.overall === "GREEN"
                    ? "verified"
                    : workspace.readinessSummary.overall === "RED"
                    ? "danger"
                    : "warning"
                }
              >
                Readiness: {workspace.readinessSummary.overall}
              </Badge>
            )}
          </div>
        </div>

        <div className="flex items-center gap-2 shrink-0">
          {/* Global Author Gate Jump Pill (surfaces carry-forward proposing or waiting_approval everywhere) */}
          {attentionRun && activeView !== "agents" && (
            <button
              type="button"
              onClick={() => {
                setActiveRunId(attentionRun.runId);
                setActiveView("agents");
              }}
              className={cn(
                "flex items-center gap-1.5 rounded-md border px-2 py-1 text-[11px] font-medium cursor-pointer",
                attentionRun.status === "proposing"
                  ? "border-accent/40 bg-accent-soft text-accent hover:opacity-90"
                  : "border-warning/40 bg-warning/12 text-warning hover:bg-warning/20"
              )}
              title={
                attentionRun.status === "proposing"
                  ? `Run ${attentionRun.runId} is awaiting carry-forward approval`
                  : `Run ${attentionRun.runId} is waiting for your dialogue or decision`
              }
            >
              <StatusDot
                tone={attentionRun.status === "proposing" ? "accent" : "warning"}
                pulse
              />
              <span className="hidden xl:inline">
                {attentionRun.status === "proposing"
                  ? "Carry-forward approval needed"
                  : "Waiting for author · Open Dialogue"}
              </span>
              <span className="xl:hidden">Author gate</span>
            </button>
          )}

          {/* Backend Connection Mode Pill */}
          <div
            className="hidden lg:flex items-center gap-1.5 rounded-md border border-line bg-panel px-2 py-1 text-[11px]"
            title={
              health?.mode === "fastapi"
                ? `Connected to live FastAPI backend at ${health.fastApiUrl}`
                : "Serving real on-disk repository artifacts via local Repo Bridge. Start FastAPI for live multi-agent execution & SSE."
            }
          >
            <StatusDot
              tone={health?.mode === "fastapi" ? "verified" : "accent"}
              pulse={health?.mode === "fastapi"}
            />
            <span className="text-ink-secondary">
              {health?.mode === "fastapi" ? "Live FastAPI" : "Repo Bridge (Real Data)"}
            </span>
          </div>

          {/* Real API Spend Meter */}
          <button
            type="button"
            onClick={() => setActiveView("models")}
            className="hidden sm:flex items-center gap-1.5 rounded-md border border-line bg-panel px-2 py-1 text-[11px] text-ink-secondary hover:border-line-strong cursor-pointer tabular-nums"
            title="Billed API spend from paid runs only (offline and stub runs are excluded)"
          >
            <span className="text-ink-muted">Billed</span>
            <span className="font-mono font-medium text-ink">{formatUsd(totalSpend)}</span>
          </button>

          {/* Command Palette Trigger */}
          <button
            type="button"
            onClick={() => setCommandOpen(true)}
            className="flex items-center gap-2 rounded-md border border-line bg-panel px-2.5 py-1 text-[11px] text-ink-muted hover:border-line-strong hover:text-ink cursor-pointer"
          >
            <Search className="h-3.5 w-3.5" />
            <span className="hidden md:inline">Search claims, papers, views…</span>
            <kbd className="rounded border border-line bg-surface px-1 font-mono text-[10px]">
              ⌘K
            </kbd>
          </button>

          <Button
            variant="ghost"
            size="xs"
            onClick={() => void refreshAll()}
            title="Refresh real repository data"
            aria-label="Refresh repository data"
          >
            <RefreshCw className={cn("h-3.5 w-3.5", loading && "animate-spin")} />
          </Button>

          <Button
            variant="ghost"
            size="xs"
            onClick={toggleTheme}
            title={`Switch to ${theme === "dark" ? "Editorial Light" : "Obsidian Dark"} theme (⌘⇧L)`}
            aria-label="Toggle theme"
          >
            {theme === "dark" ? <Sun className="h-3.5 w-3.5" /> : <Moon className="h-3.5 w-3.5" />}
          </Button>

          <Button
            variant={inspectorOpen ? "secondary" : "ghost"}
            size="xs"
            onClick={() => setInspectorOpen(!inspectorOpen)}
            title="Toggle Scientific Inspector (⌘.)"
            aria-label="Toggle Inspector"
          >
            <PanelRight className="h-3.5 w-3.5" />
          </Button>
        </div>
      </header>

      {/* Main Workspace Body: Slim Left Rail + Resizable Canvas & Inspector */}
      <div className="flex flex-1 min-h-0 overflow-hidden">
        {/* Left Navigation Rail */}
        <nav
          aria-label="Primary workspaces"
          className="flex w-[64px] lg:w-[208px] shrink-0 flex-col justify-between border-r border-line bg-surface py-2.5 px-2"
        >
          <div className="space-y-0.5">
            {NAV_ITEMS.map((item) => {
              const Icon = item.icon;
              const active = activeView === item.id;
              return (
                <button
                  key={item.id}
                  type="button"
                  onClick={() => setActiveView(item.id)}
                  title={`${item.label} (${item.shortcut}) — ${item.description}`}
                  className={cn(
                    "group flex w-full items-center justify-center lg:justify-between rounded-lg px-2 lg:px-2.5 py-2 text-xs transition-colors cursor-pointer",
                    active
                      ? "bg-accent-soft text-accent font-medium"
                      : "text-ink-secondary hover:bg-elevated/70 hover:text-ink"
                  )}
                >
                  <div className="flex items-center gap-2.5 min-w-0">
                    <Icon
                      className={cn(
                        "h-4 w-4 shrink-0",
                        active ? "text-accent" : "text-ink-muted group-hover:text-ink"
                      )}
                    />
                    <span className="hidden lg:inline truncate">{item.label}</span>
                  </div>
                  <kbd
                    className={cn(
                      "hidden lg:inline font-mono text-[10px]",
                      active ? "text-accent/80" : "text-ink-muted/60"
                    )}
                  >
                    {item.shortcut}
                  </kbd>
                </button>
              );
            })}
          </div>

          <div className="hidden lg:block rounded-lg border border-line bg-panel/60 p-2.5 text-[11px] space-y-1.5">
            <div className="flex items-center justify-between text-ink-muted">
              <span>Claims verified</span>
              <span className="font-mono tabular-nums text-verified">
                {workspace?.stats ? `${workspace.stats.n_main_claims}+${workspace.stats.n_supp_claims}` : "—"}
              </span>
            </div>
            <div className="flex items-center justify-between text-ink-muted">
              <span>Verified refs</span>
              <span className="font-mono tabular-nums text-ink">
                {workspace?.stats ? workspace.stats.n_verified_refs : "—"}
              </span>
            </div>
            <div className="flex items-center justify-between text-ink-muted">
              <span>Experiments</span>
              <span className="font-mono tabular-nums text-ink">
                {workspace?.stats ? workspace.stats.n_experiments : "—"}
              </span>
            </div>
          </div>
        </nav>

        {/* Center Canvas + Resizable Inspector Drawer */}
        <div className="flex-1 min-w-0 h-full">
          <PanelGroup direction="horizontal" autoSaveId="bps-main-layout">
            <Panel minSize={55} defaultSize={inspectorOpen ? 76 : 100}>
              <main className="flex h-full w-full flex-col overflow-hidden bg-canvas">
                {/* Subtle contextual sub-header */}
                <div className="flex h-9 shrink-0 items-center justify-between border-b border-line bg-surface/60 px-4">
                  <div className="flex items-center gap-2 min-w-0">
                    <currentNav.icon className="h-3.5 w-3.5 text-accent shrink-0" />
                    <h1 className="text-xs font-semibold text-ink truncate">
                      {currentNav.label}
                    </h1>
                    <span className="hidden md:inline text-[11px] text-ink-muted truncate">
                      — {currentNav.description}
                    </span>
                  </div>
                </div>
                <div className="flex-1 min-h-0 overflow-hidden">{children}</div>
              </main>
            </Panel>

            {inspectorOpen && (
              <>
                <PanelResizeHandle className="w-[1px] bg-line hover:w-[3px]" />
                <Panel minSize={18} defaultSize={24} maxSize={42}>
                  <InspectorPanel />
                </Panel>
              </>
            )}
          </PanelGroup>
        </div>
      </div>

      <CommandPalette />
    </div>
  );
}
