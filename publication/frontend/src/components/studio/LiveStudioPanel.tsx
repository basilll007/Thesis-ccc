import React, { useCallback, useEffect, useMemo, useState } from "react";
import {
  AlertTriangle,
  CheckCircle2,
  ExternalLink,
  Pause,
  Play,
  RefreshCw,
  Square,
  Radio,
} from "lucide-react";
import LivePanel from "@/live";
import ManuscriptEditor from "@/editor";
import {
  studioClient,
  useStudioEvents,
  type RunSnapshot,
  type RunUsage,
} from "@/studioClient";
import {
  Badge,
  Button,
  EmptyState,
  PanelHeader,
  SegmentedControl,
  StatusDot,
} from "@/components/ui/primitives";
import { AuthorDialoguePanel } from "@/components/studio/AuthorDialoguePanel";
import { CarryForwardPanel } from "@/components/studio/CarryForwardPanel";
import { ProgrammeLaunchForm } from "@/components/studio/ProgrammeLaunchForm";
import { ProgrammeTimeline } from "@/components/studio/ProgrammeTimeline";
import { RunOutcomePanel } from "@/components/studio/RunOutcomePanel";
import { programmeApi } from "@/lib/programmeApi";
import { formatUsd } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type { FramingState, ProgrammeResponse } from "@/types/research";

export function LiveStudioPanel() {
  const {
    health,
    runs,
    activeRunId,
    setActiveRunId,
    activeSection,
    setActiveSection,
    setActiveView,
    workspace,
    refreshAll,
    inspect,
  } = useWorkspace();

  const isFastApi = health?.mode === "fastapi";
  const [subTab, setSubTab] = useState<
    "programme" | "live" | "dialogue" | "editor" | "launch"
  >("programme");
  const [continueTarget, setContinueTarget] = useState<string | null>(null);

  const [programme, setProgramme] = useState<ProgrammeResponse>({
    runs: [],
    satisfied: { experiments: null },
  });
  const [programmeError, setProgrammeError] = useState<string | null>(null);

  // Stream live studio-event/1 events when FastAPI is online and a run is selected
  const { events, state: streamState, error: streamError, connected, reconnect } =
    useStudioEvents(isFastApi ? activeRunId : null);

  const [busy, setBusy] = useState<string | null>(null);
  const [controlError, setControlError] = useState<string | null>(null);
  const [runUsage, setRunUsage] = useState<RunUsage | null>(null);
  const [snapshot, setSnapshot] = useState<RunSnapshot | null>(null);

  const loadProgramme = useCallback(async (signal?: AbortSignal) => {
    try {
      const res = await programmeApi.getProgramme(signal);
      if (!signal?.aborted) {
        setProgramme(res);
        setProgrammeError(null);
      }
    } catch (err: any) {
      if (!signal?.aborted) {
        setProgrammeError(err?.message ?? "Failed to load programme timeline.");
      }
    }
  }, []);

  useEffect(() => {
    const ctrl = new AbortController();
    void loadProgramme(ctrl.signal);
    return () => ctrl.abort();
  }, [loadProgramme, runs.length]);

  useEffect(() => {
    if (!isFastApi || !activeRunId) {
      setSnapshot(null);
      return;
    }
    let cancelled = false;
    studioClient
      .snapshot(activeRunId)
      .then((snap) => {
        if (!cancelled) setSnapshot(snap);
      })
      .catch(() => {
        if (!cancelled) setSnapshot(null);
      });
    return () => {
      cancelled = true;
    };
  }, [isFastApi, activeRunId, events.length]);

  const selectedRun = useMemo(
    () => runs.find((r) => r.runId === activeRunId) ?? null,
    [runs, activeRunId]
  );

  const selectedProgrammeRun = useMemo(
    () => programme.runs.find((r) => r.run_id === activeRunId) ?? null,
    [programme.runs, activeRunId]
  );

  const framing: FramingState | null = useMemo(() => {
    const snapFraming = (
      snapshot as (RunSnapshot & { framing?: FramingState | null }) | null
    )?.framing;
    return snapFraming ?? selectedRun?.framing ?? null;
  }, [snapshot, selectedRun]);

  const handleControl = async (action: "pause" | "resume" | "cancel") => {
    if (!activeRunId) return;
    setBusy(`Sending ${action}…`);
    setControlError(null);
    try {
      await studioClient.control(activeRunId, action);
      await Promise.all([refreshAll(), loadProgramme()]);
      reconnect();
    } catch (err: any) {
      setControlError(err?.message ?? `Control action ${action} failed.`);
    } finally {
      setBusy(null);
    }
  };

  const handleRefreshAll = useCallback(async () => {
    setBusy("Refreshing…");
    try {
      await Promise.all([refreshAll(), loadProgramme()]);
      if (isFastApi && activeRunId) {
        const [u, snap] = await Promise.all([
          studioClient.usage(activeRunId).catch(() => null),
          studioClient.snapshot(activeRunId).catch(() => null),
        ]);
        if (u) setRunUsage(u);
        if (snap) setSnapshot(snap);
        reconnect();
      }
    } finally {
      setBusy(null);
    }
  }, [refreshAll, loadProgramme, isFastApi, activeRunId, reconnect]);

  const activeStatus = String(
    selectedProgrammeRun?.status ?? selectedRun?.status ?? ""
  ).toLowerCase();

  const isProposing = activeStatus === "proposing";
  const isWaitingApproval =
    streamState === "waiting" ||
    activeStatus === "waiting_approval" ||
    activeStatus === "waiting" ||
    framing?.state === "proposed" ||
    events.some((e) => e.type === "run.waiting");

  const dossierUrl =
    isFastApi && activeRunId && framing?.dossier
      ? studioClient.artifactUrl(activeRunId, framing.dossier)
      : null;

  // Combined run list for the dropdown (NNN-slug programme runs + legacy/write runs)
  const dropdownRuns = useMemo(() => {
    const map = new Map<string, { id: string; status: string }>();
    for (const pr of programme.runs) {
      map.set(pr.run_id, { id: pr.run_id, status: pr.status });
    }
    for (const r of runs) {
      if (!map.has(r.runId)) {
        map.set(r.runId, { id: r.runId, status: r.status });
      }
    }
    return [...map.values()];
  }, [programme.runs, runs]);

  return (
    <div className="flex h-full flex-col overflow-hidden bg-surface">
      <PanelHeader
        title={
          <div className="flex items-center gap-2">
            <Radio className="h-3.5 w-3.5 text-accent" />
            <span>Research Programme &amp; Live Studio</span>
            <Badge tone={isFastApi ? "verified" : "neutral"}>
              <StatusDot
                tone={isFastApi ? "verified" : "neutral"}
                pulse={isFastApi && connected}
              />
              {isFastApi ? `SSE: ${streamState}` : "FastAPI Offline"}
            </Badge>
          </div>
        }
        subtitle="Incremental run chain, carry-forward approval, author pause dialogue, outcome lessons & live execution"
        actions={
          <div className="flex items-center gap-2">
            <SegmentedControl
              value={subTab}
              onChange={setSubTab}
              options={[
                { value: "programme", label: "Programme", count: programme.runs.length },
                { value: "live", label: "Live Panel", count: events.length },
                { value: "dialogue", label: "Dialogue" },
                { value: "editor", label: "Run Editor" },
                { value: "launch", label: "New Run" },
              ]}
            />
            <Button
              size="xs"
              variant="secondary"
              onClick={() => void handleRefreshAll()}
              disabled={Boolean(busy)}
              title="Refresh programme, run status, and live stream"
            >
              <RefreshCw className="h-3 w-3" />
              Refresh
            </Button>
          </div>
        }
      />

      {/* Run selector + lifecycle controls */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-line bg-panel/40 px-4 py-2 text-xs">
        <div className="flex items-center gap-2">
          <span className="text-[11px] text-ink-muted">Active Run:</span>
          <select
            aria-label="Select studio run"
            value={activeRunId ?? ""}
            onChange={(e) => setActiveRunId(e.target.value || null)}
            className="rounded-md border border-line-strong bg-surface px-2 py-1 font-mono text-[11px] text-ink focus:border-accent focus:outline-none"
          >
            <option value="">No run selected</option>
            {dropdownRuns.map((r) => (
              <option key={r.id} value={r.id}>
                {r.id} ({r.status})
              </option>
            ))}
          </select>
          {runUsage && (
            <Badge tone="neutral" className="font-mono text-[10px]">
              {runUsage.billed === false
                ? `Est. ${formatUsd(runUsage.totalUsd)} · $0.00 billed (offline)`
                : `Spend ${formatUsd(runUsage.totalUsd)}`}
            </Badge>
          )}
        </div>

        <div className="flex items-center gap-1.5">
          <Button
            size="xs"
            variant="secondary"
            disabled={!isFastApi || !activeRunId || Boolean(busy)}
            onClick={() => void handleControl("pause")}
          >
            <Pause className="h-3 w-3" /> Pause
          </Button>
          <Button
            size="xs"
            variant="secondary"
            disabled={!isFastApi || !activeRunId || Boolean(busy)}
            onClick={() => void handleControl("resume")}
          >
            <Play className="h-3 w-3" /> Resume
          </Button>
          <Button
            size="xs"
            variant="danger"
            disabled={!isFastApi || !activeRunId || Boolean(busy)}
            onClick={() => void handleControl("cancel")}
          >
            <Square className="h-3 w-3" /> Cancel
          </Button>
        </div>
      </div>

      {/* Scrollable Body */}
      <div className="flex-1 min-h-0 overflow-y-auto">
        {(streamError || controlError || programmeError) && (
          <div className="border-b border-danger/30 bg-danger/10 px-4 py-2 text-xs text-danger flex items-center gap-2">
            <AlertTriangle className="h-3.5 w-3.5 shrink-0" />
            <span>{controlError ?? programmeError ?? streamError}</span>
          </div>
        )}

        {/* Programme Timeline (Primary View) */}
        {subTab === "programme" && (
          <ProgrammeTimeline
            programme={programme}
            selectedRunId={activeRunId}
            fastApiOnline={isFastApi}
            liveEvents={events}
            dossierUrl={dossierUrl}
            onSelectRun={(id) => setActiveRunId(id)}
            onContinueFrom={(id) => {
              setContinueTarget(id);
              setSubTab("launch");
            }}
            onStartNewRun={() => {
              setContinueTarget(null);
              setSubTab("launch");
            }}
            onOpenLivePanel={(id) => {
              setActiveRunId(id);
              setSubTab("live");
            }}
            onRefresh={() => void handleRefreshAll()}
          />
        )}

        {/* Live Panel View (with inline gates & banners) */}
        {subTab === "live" && (
          <div>
            {isProposing && activeRunId && (
              <div className="border-b border-accent/35 bg-accent-soft/20 px-4 py-3">
                <CarryForwardPanel
                  runId={activeRunId}
                  isProposing={isProposing}
                  onApproved={() => void handleRefreshAll()}
                />
              </div>
            )}

            {isWaitingApproval && activeRunId && (
              <div className="border-b border-warning/35 bg-warning/5 px-4 py-3">
                <AuthorDialoguePanel
                  runId={activeRunId}
                  runWaiting={isWaitingApproval}
                  events={events}
                  dossierUrl={dossierUrl}
                  onDecisionComplete={() => void handleRefreshAll()}
                />
              </div>
            )}

            {framing?.state === "invalid" && activeRunId && (
              <div className="border-b border-danger/35 bg-danger/10 px-4 py-2.5 text-xs">
                <div className="flex items-start gap-2">
                  <AlertTriangle className="h-4 w-4 text-danger shrink-0 mt-0.5" />
                  <div className="space-y-1 min-w-0">
                    <div className="font-semibold text-danger">
                      Framing decision invalid — cannot proceed to Write handoff
                    </div>
                    <p className="text-ink-secondary">
                      {framing.reason ??
                        "Recorded decision hash does not match the current framing.json."}
                    </p>
                  </div>
                </div>
              </div>
            )}

            {framing?.state === "accepted" && activeRunId && (
              <div className="border-b border-verified/35 bg-verified/10 px-4 py-2.5 text-xs">
                <div className="flex items-start justify-between gap-3">
                  <div className="space-y-1.5 min-w-0">
                    <div className="flex flex-wrap items-center gap-2 font-semibold text-ink">
                      <CheckCircle2 className="h-4 w-4 text-verified shrink-0" />
                      <span>Frame Accepted · Manual Author Handoff Required</span>
                      {framing.by && (
                        <Badge tone="verified" className="font-mono text-[10px]">
                          by {framing.by}
                          {framing.at ? ` · ${framing.at}` : ""}
                        </Badge>
                      )}
                    </div>
                    <p className="text-ink-secondary leading-relaxed">
                      Frame acceptance does <strong>not</strong> edit author-owned folders or approve
                      claims; <strong>Write</strong> runs a separate preflight.
                    </p>
                    {framing.nextSteps && framing.nextSteps.length > 0 && (
                      <ol className="list-decimal pl-4 space-y-1 text-ink">
                        {framing.nextSteps.map((step, i) => (
                          <li key={i} className="font-mono text-[11px] leading-snug">
                            {step}
                          </li>
                        ))}
                      </ol>
                    )}
                  </div>
                  <div className="flex flex-col gap-1.5 shrink-0">
                    {isFastApi && framing.artifact && (
                      <a
                        href={studioClient.artifactUrl(activeRunId, framing.artifact)}
                        target="_blank"
                        rel="noopener noreferrer"
                        className="inline-flex items-center gap-1 rounded-md border border-verified/40 bg-surface px-2.5 py-1.5 font-mono text-[11px] text-verified hover:bg-verified/15"
                      >
                        Open Proposed Idea <ExternalLink className="h-3 w-3" />
                      </a>
                    )}
                  </div>
                </div>
              </div>
            )}

            {selectedProgrammeRun &&
              (selectedProgrammeRun.outcome ||
                (selectedProgrammeRun.lessons?.length ?? 0) > 0) && (
                <div className="border-b border-line px-4 py-3">
                  <RunOutcomePanel
                    runId={selectedProgrammeRun.run_id}
                    goal={selectedProgrammeRun.goal}
                    outcome={selectedProgrammeRun.outcome}
                    lessons={selectedProgrammeRun.lessons}
                  />
                </div>
              )}

            {!activeRunId ? (
              <EmptyState
                icon={<Radio className="h-5 w-5 text-accent" />}
                title={
                  dropdownRuns.length === 0 ? "No runs recorded yet" : "No run selected"
                }
                description={
                  dropdownRuns.length === 0
                    ? "Start a named Programme run with a one-sentence goal to watch live agent activity."
                    : "Select a run from the dropdown above or open the Programme timeline."
                }
                action={
                  <Button variant="primary" onClick={() => setSubTab("launch")}>
                    <Play className="h-3.5 w-3.5" />
                    New Run
                  </Button>
                }
              />
            ) : (
              <LivePanel
                events={events}
                connected={isFastApi && connected}
                onArtifact={(artifactPath) => {
                  if (isFastApi && activeRunId) {
                    window.open(
                      studioClient.artifactUrl(activeRunId, artifactPath),
                      "_blank",
                      "noopener,noreferrer"
                    );
                  } else {
                    inspect({
                      kind: "file",
                      id: artifactPath,
                      title: artifactPath,
                      data: { path: artifactPath, runId: activeRunId },
                    });
                  }
                }}
                onSection={(section) => {
                  setActiveSection(section);
                  if (isFastApi && activeRunId) {
                    setSubTab("editor");
                  } else {
                    setActiveView("manuscript");
                  }
                }}
              />
            )}
          </div>
        )}

        {/* Dialogue Tab */}
        {subTab === "dialogue" && (
          <div className="p-4 max-w-3xl space-y-4">
            {activeRunId ? (
              <>
                {isProposing && (
                  <CarryForwardPanel
                    runId={activeRunId}
                    isProposing={isProposing}
                    onApproved={() => void handleRefreshAll()}
                  />
                )}
                <AuthorDialoguePanel
                  runId={activeRunId}
                  runWaiting={isWaitingApproval}
                  events={events}
                  dossierUrl={dossierUrl}
                  onDecisionComplete={() => void handleRefreshAll()}
                />
              </>
            ) : (
              <EmptyState
                title="No run selected"
                description="Select a run above to inspect its author dialogue or respond to a paused run."
                action={
                  <Button variant="primary" onClick={() => setSubTab("launch")}>
                    <Play className="h-3.5 w-3.5" />
                    New Run
                  </Button>
                }
              />
            )}
          </div>
        )}

        {/* Run Editor Tab */}
        {subTab === "editor" && (
          <div className="p-4">
            <ManuscriptEditor
              runId={activeRunId ?? ""}
              section={activeSection ?? undefined}
            />
          </div>
        )}

        {/* New Run Launch Form */}
        {subTab === "launch" && (
          <ProgrammeLaunchForm
            repoRoot={workspace?.repoRoot}
            fastApiOnline={isFastApi}
            earlierRuns={programme.runs}
            allRuns={runs}
            experimentsSatisfied={programme.satisfied.experiments}
            initialContinues={continueTarget}
            onRunStarted={(newId) => {
              setActiveRunId(newId);
              setContinueTarget(null);
              void handleRefreshAll();
              setSubTab("programme");
            }}
          />
        )}
      </div>
    </div>
  );
}
