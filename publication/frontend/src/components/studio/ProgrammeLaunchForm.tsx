import React, { useEffect, useMemo, useState } from "react";
import {
  AlertTriangle,
  CheckCircle2,
  FileCode2,
  GitBranch,
  Lock,
  Play,
  Target,
} from "lucide-react";
import { Badge, Button, SegmentedControl, Surface } from "@/components/ui/primitives";
import { programmeApi } from "@/lib/programmeApi";
import { studioClient, type Preflight } from "@/studioClient";
import { cn, formatUsd } from "@/lib/utils";
import type { ProgrammePhase, ProgrammeRunEntry, RunSummary, SatisfiedRecord } from "@/types/research";

function deriveSlug(goal: string): string {
  const words = goal
    .toLowerCase()
    .replace(/[^a-z0-9\s-]+/g, " ")
    .trim()
    .split(/\s+/)
    .filter(Boolean)
    .slice(0, 6);
  return words.join("-").slice(0, 48);
}

export interface ProgrammeLaunchFormProps {
  repoRoot?: string;
  fastApiOnline: boolean;
  earlierRuns: ProgrammeRunEntry[];
  allRuns: RunSummary[];
  experimentsSatisfied: SatisfiedRecord | null;
  initialContinues?: string | null;
  onRunStarted: (runId: string) => void;
}

export function ProgrammeLaunchForm({
  repoRoot,
  fastApiOnline,
  earlierRuns,
  allRuns,
  experimentsSatisfied,
  initialContinues = null,
  onRunStarted,
}: ProgrammeLaunchFormProps) {
  const [stage, setStage] = useState<"programme" | "write">("programme");

  // Programme run fields
  const [goal, setGoal] = useState("");
  const [name, setName] = useState("");
  const [phase, setPhase] = useState<ProgrammePhase>("explore");
  const [continues, setContinues] = useState<string>(initialContinues ?? "");
  const [frameBackend, setFrameBackend] = useState<"offline" | "live">("offline");
  const [literature, setLiterature] = useState<"online" | "cached" | "off">("online");

  // Write stage fields
  const [writeConfig, setWriteConfig] = useState<"development" | "manuscript">("development");
  const [writeBackend, setWriteBackend] = useState<"stub" | "gemini">("stub");
  const [researchFolder, setResearchFolder] = useState<string>(
    repoRoot ? `${repoRoot}/publication/tests/fixtures/raw_materials` : ""
  );

  const [maxUsd, setMaxUsd] = useState("2.00");
  const [requestId, setRequestId] = useState<string>(() => crypto.randomUUID());
  const [preflight, setPreflight] = useState<Preflight | null>(null);
  const [busy, setBusy] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    if (initialContinues) {
      setContinues(initialContinues);
      setStage("programme");
    }
  }, [initialContinues]);

  const parentChoices = useMemo(() => {
    const byId = new Map<string, { id: string; label: string }>();
    for (const r of earlierRuns) {
      const summary = r.goal ? ` — ${r.goal.slice(0, 64)}` : "";
      byId.set(r.run_id, {
        id: r.run_id,
        label: `${r.run_id} (${r.status}${r.phase ? `, ${r.phase}` : ""})${summary}`,
      });
    }
    for (const r of allRuns) {
      if (
        !byId.has(r.runId) &&
        (r.path?.includes("/runs/intelligence/") || r.configMode === "frame")
      ) {
        byId.set(r.runId, {
          id: r.runId,
          label: `${r.runId} (${r.status})`,
        });
      }
    }
    return [...byId.values()];
  }, [earlierRuns, allRuns]);

  const draftUnlocked = Boolean(experimentsSatisfied);
  const derivedSlug = useMemo(() => deriveSlug(goal), [goal]);
  const goalValid = goal.trim().length >= 8;

  const resetIntent = () => {
    setRequestId(crypto.randomUUID());
    setPreflight(null);
    setError(null);
  };

  const parsedMaxUsd = () => {
    const n = Number(maxUsd);
    return Number.isFinite(n) && n > 0 ? n : undefined;
  };

  const handlePreflight = async () => {
    setBusy("Checking preflight…");
    setError(null);
    try {
      if (stage === "programme") {
        const res = await programmeApi.preflightProgrammeRun({
          engine: "intelligence",
          backend: frameBackend,
          literature,
          researchFolder: repoRoot,
          requestId,
          maxUsd: frameBackend === "live" ? parsedMaxUsd() : undefined,
          name: name.trim() || undefined,
          goal: goal.trim(),
          phase,
          continues: continues || null,
        });
        setPreflight(res);
      } else {
        const res = await studioClient.preflight({
          engine: "run_manuscript",
          config: writeConfig,
          backend: writeBackend,
          researchFolder: researchFolder.trim(),
          requestId,
          maxUsd: writeBackend === "gemini" ? parsedMaxUsd() : undefined,
        });
        setPreflight(res);
      }
    } catch (err: any) {
      setError(err?.message ?? "Preflight failed.");
    } finally {
      setBusy(null);
    }
  };

  const handleStart = async () => {
    setBusy("Starting run…");
    setError(null);
    try {
      if (stage === "programme") {
        const res = await programmeApi.startProgrammeRun({
          engine: "intelligence",
          backend: frameBackend,
          literature,
          researchFolder: repoRoot,
          requestId,
          maxUsd: frameBackend === "live" ? parsedMaxUsd() : undefined,
          name: name.trim() || undefined,
          goal: goal.trim(),
          phase,
          continues: continues || null,
        });
        setRequestId(crypto.randomUUID());
        setPreflight(null);
        onRunStarted(res.runId);
      } else {
        const res = await studioClient.startRun({
          engine: "run_manuscript",
          config: writeConfig,
          backend: writeBackend,
          researchFolder: researchFolder.trim(),
          requestId,
          maxUsd: writeBackend === "gemini" ? parsedMaxUsd() : undefined,
        });
        setRequestId(crypto.randomUUID());
        setPreflight(null);
        onRunStarted(res.runId);
      }
    } catch (err: any) {
      setError(err?.message ?? "Launch failed.");
    } finally {
      setBusy(null);
    }
  };

  const canActProgramme =
    fastApiOnline && !busy && goalValid && !(phase === "draft" && !draftUnlocked);
  const canActWrite = fastApiOnline && !busy && researchFolder.trim().length > 0;
  const canPreflight = stage === "programme" ? canActProgramme : canActWrite;
  const canStart = canPreflight && (preflight === null || preflight.ready);

  return (
    <div className="p-5 max-w-3xl space-y-5 text-xs">
      <div className="flex flex-wrap items-start justify-between gap-3">
        <div className="space-y-1">
          <h3 className="text-sm font-semibold text-ink">
            Start an Incremental Research Run
          </h3>
          <p className="text-ink-secondary leading-relaxed">
            Each programme run pursues <strong>one explicit goal</strong> and records lessons for the next run.
            Continuing from an earlier run pauses at a carry-forward gate before doing any work.
          </p>
        </div>
        <SegmentedControl
          value={stage}
          onChange={(v) => {
            setStage(v);
            resetIntent();
          }}
          options={[
            { value: "programme", label: "Programme Run (Intelligence)" },
            { value: "write", label: "Write Manuscript (LaTeX)" },
          ]}
        />
      </div>

      {error && (
        <div
          role="alert"
          className="flex items-center gap-2 rounded-lg border border-danger/30 bg-danger/10 px-3.5 py-2.5 text-danger"
        >
          <AlertTriangle className="h-4 w-4 shrink-0" />
          <span>{error}</span>
        </div>
      )}

      {stage === "programme" ? (
        <Surface className="p-4 space-y-4">
          {/* Goal (required) */}
          <label className="flex flex-col gap-1.5">
            <span className="flex items-center justify-between text-[11px] font-semibold text-ink">
              <span className="flex items-center gap-1.5">
                <Target className="h-3.5 w-3.5 text-accent" />
                One-sentence goal <span className="text-danger">*</span>
              </span>
              {!goalValid && (
                <span className="font-normal text-warning">
                  Required — the run&apos;s outcome is judged against this goal
                </span>
              )}
            </span>
            <input
              type="text"
              aria-label="Run goal"
              value={goal}
              onChange={(e) => {
                setGoal(e.target.value);
                resetIntent();
              }}
              placeholder="e.g. Test whether the 200 um block null holds false positives across 50, 100 and 400 um planted gradients."
              className="w-full rounded-lg border border-line-strong bg-canvas px-3 py-2 text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none"
            />
          </label>

          {/* Name / Slug + Continues From */}
          <div className="grid grid-cols-1 sm:grid-cols-2 gap-3">
            <label className="flex flex-col gap-1">
              <span className="text-[11px] font-medium text-ink-muted">
                Run name / slug (optional)
              </span>
              <input
                type="text"
                aria-label="Run name"
                value={name}
                onChange={(e) => {
                  setName(e.target.value);
                  resetIntent();
                }}
                placeholder={derivedSlug || "null-model-at-other-scales"}
                className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 font-mono text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none"
              />
              <span className="font-mono text-[10px] text-ink-muted">
                ID format: NNN-{name.trim() || derivedSlug || "slug"}
              </span>
            </label>

            <label className="flex flex-col gap-1">
              <span className="flex items-center gap-1 text-[11px] font-medium text-ink-muted">
                <GitBranch className="h-3 w-3" /> Continues from
              </span>
              <select
                aria-label="Continues from run"
                value={continues}
                onChange={(e) => {
                  setContinues(e.target.value);
                  resetIntent();
                }}
                className="rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 font-mono text-xs text-ink focus:border-accent focus:outline-none"
              >
                <option value="">Start fresh (no parent run)</option>
                {parentChoices.map((p) => (
                  <option key={p.id} value={p.id}>
                    {p.label}
                  </option>
                ))}
              </select>
              {continues && (
                <span className="text-[10.5px] text-accent">
                  Will pause at carry-forward approval before running.
                </span>
              )}
            </label>
          </div>

          {/* Phase selector */}
          <div className="space-y-1.5">
            <div className="flex items-center justify-between">
              <span className="text-[11px] font-medium text-ink-muted">Phase</span>
              {!draftUnlocked && (
                <span className="inline-flex items-center gap-1 text-[10.5px] text-ink-muted">
                  <Lock className="h-3 w-3" /> Mark experiments satisfactory in Programme to unlock draft
                </span>
              )}
            </div>
            <div className="grid grid-cols-3 gap-2">
              {(["explore", "experiment", "draft"] as ProgrammePhase[]).map((p) => {
                const locked = p === "draft" && !draftUnlocked;
                const active = phase === p;
                return (
                  <button
                    key={p}
                    type="button"
                    disabled={locked}
                    onClick={() => {
                      setPhase(p);
                      resetIntent();
                    }}
                    className={cn(
                      "rounded-lg border px-3 py-2 text-left transition-colors cursor-pointer disabled:opacity-45 disabled:cursor-not-allowed",
                      active
                        ? "border-accent bg-accent-soft text-accent"
                        : "border-line bg-panel/40 text-ink hover:border-line-strong"
                    )}
                  >
                    <div className="flex items-center justify-between font-semibold capitalize">
                      <span>{p}</span>
                      {locked && <Lock className="h-3 w-3 text-ink-muted" />}
                    </div>
                    <div className="mt-0.5 text-[10.5px] text-ink-muted">
                      {p === "explore"
                        ? "Audit evidence & frame scope"
                        : p === "experiment"
                        ? "Target gaps & calibration checks"
                        : "Draft manuscript sections"}
                    </div>
                  </button>
                );
              })}
            </div>
          </div>

          {/* Backend + Literature + Spend cap */}
          <div className="grid grid-cols-1 sm:grid-cols-2 gap-3 pt-2 border-t border-line">
            <label className="space-y-1">
              <span className="text-[11px] font-medium text-ink-muted">Backend</span>
              <select
                value={frameBackend}
                onChange={(e) => {
                  setFrameBackend(e.target.value as "offline" | "live");
                  resetIntent();
                }}
                className="w-full rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink"
              >
                <option value="offline">offline (zero model spend)</option>
                <option value="live">live (requires .env + maxUsd)</option>
              </select>
            </label>

            <label className="space-y-1">
              <span className="text-[11px] font-medium text-ink-muted">Literature Mode</span>
              <select
                value={literature}
                onChange={(e) => {
                  setLiterature(e.target.value as "online" | "cached" | "off");
                  resetIntent();
                }}
                className="w-full rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink"
              >
                <option value="online">online (default, free metadata search)</option>
                <option value="cached">cached</option>
                <option value="off">off (strictly local)</option>
              </select>
            </label>

            {frameBackend === "live" && (
              <label className="space-y-1 sm:col-span-2">
                <span className="text-[11px] font-medium text-ink-muted">
                  Hard Spend Cap (--max-usd)
                </span>
                <input
                  type="number"
                  step="0.25"
                  min="0.25"
                  value={maxUsd}
                  onChange={(e) => {
                    setMaxUsd(e.target.value);
                    resetIntent();
                  }}
                  className="w-full rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 font-mono text-xs text-ink"
                />
              </label>
            )}
          </div>
        </Surface>
      ) : (
        <Surface className="p-4 grid grid-cols-1 sm:grid-cols-2 gap-3">
          <label className="space-y-1">
            <span className="text-[11px] font-medium text-ink-muted">Config Profile</span>
            <select
              value={writeConfig}
              onChange={(e) => {
                setWriteConfig(e.target.value as "development" | "manuscript");
                resetIntent();
              }}
              className="w-full rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink"
            >
              <option value="development">development (fixture smoke test)</option>
              <option value="manuscript">manuscript (approved claims only)</option>
            </select>
          </label>

          <label className="space-y-1">
            <span className="text-[11px] font-medium text-ink-muted">Backend</span>
            <select
              value={writeBackend}
              onChange={(e) => {
                setWriteBackend(e.target.value as "stub" | "gemini");
                resetIntent();
              }}
              className="w-full rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 text-xs text-ink"
            >
              <option value="stub">stub (offline, $0.00)</option>
              <option value="gemini">gemini (paid, requires maxUsd)</option>
            </select>
          </label>

          <label className="space-y-1 sm:col-span-2">
            <span className="text-[11px] font-medium text-ink-muted">
              Prepared Materials Folder (absolute path)
            </span>
            <input
              type="text"
              value={researchFolder}
              onChange={(e) => {
                setResearchFolder(e.target.value);
                resetIntent();
              }}
              placeholder="/abs/path/to/prepared_raw_materials"
              className="w-full rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 font-mono text-xs text-ink"
            />
          </label>

          {writeBackend === "gemini" && (
            <label className="space-y-1 sm:col-span-2">
              <span className="text-[11px] font-medium text-ink-muted">
                Hard Spend Cap (--max-usd)
              </span>
              <input
                type="number"
                step="0.50"
                min="0.25"
                value={maxUsd}
                onChange={(e) => {
                  setMaxUsd(e.target.value);
                  resetIntent();
                }}
                className="w-full rounded-md border border-line-strong bg-canvas px-2.5 py-1.5 font-mono text-xs text-ink"
              />
            </label>
          )}
        </Surface>
      )}

      <div className="flex flex-wrap items-center gap-2">
        <Button variant="secondary" disabled={!canPreflight} onClick={() => void handlePreflight()}>
          <FileCode2 className="h-3.5 w-3.5" />
          Run Preflight (execute: false)
        </Button>
        <Button variant="primary" disabled={!canStart} onClick={() => void handleStart()}>
          <Play className="h-3.5 w-3.5" />
          {stage === "programme" ? "Start Programme Run" : "Start Write Run"}
        </Button>
        {!fastApiOnline && (
          <span className="text-ink-muted">
            Start the local FastAPI backend to launch runs.
          </span>
        )}
      </div>

      {preflight && (
        <Surface className="bg-panel/50 p-4 space-y-2.5">
          <div className="flex items-center justify-between">
            <span className="font-semibold text-ink flex items-center gap-1.5">
              {preflight.ready ? (
                <CheckCircle2 className="h-4 w-4 text-verified" />
              ) : (
                <AlertTriangle className="h-4 w-4 text-danger" />
              )}
              Preflight: {preflight.ready ? "Ready to launch" : "Blocked"}
            </span>
            {preflight.estimate && (
              <Badge tone="neutral" className="font-mono text-[10px]">
                {preflight.estimate.calls} calls · est. {formatUsd(preflight.estimate.expected_usd)} (ceil{" "}
                {formatUsd(preflight.estimate.ceiling_usd)})
              </Badge>
            )}
          </div>
          {preflight.blockers.length > 0 && (
            <ul className="space-y-1 text-danger">
              {preflight.blockers.map((b, i) => (
                <li key={i} className="font-mono text-[11px]">
                  [{b.code}] {b.message} ({b.owner})
                </li>
              ))}
            </ul>
          )}
          {preflight.notes.length > 0 && (
            <ul className="space-y-1 text-ink-secondary">
              {preflight.notes.map((n, i) => (
                <li key={i}>• {n}</li>
              ))}
            </ul>
          )}
        </Surface>
      )}
    </div>
  );
}
