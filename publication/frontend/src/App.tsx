import React, { useState } from "react";
import { AppShell } from "@/components/shell/AppShell";
import { ErrorState, LoadingState, SegmentedControl } from "@/components/ui/primitives";
import ManuscriptEditor from "@/editor";
import { AgentMissionControlView } from "@/features/agents/AgentMissionControlView";
import { ExperimentExplorerView } from "@/features/experiments/ExperimentExplorerView";
import { ResearchIntelligenceView } from "@/features/intelligence/ResearchIntelligenceView";
import { LiteratureExplorerView } from "@/features/literature/LiteratureExplorerView";
import { ManuscriptStudioView } from "@/features/manuscript/ManuscriptStudioView";
import { ModelControlCenterView } from "@/features/model-control/ModelControlCenterView";
import { ScientificValidationView } from "@/features/validation/ScientificValidationView";
import { ProjectWorkspaceView } from "@/features/workspace/ProjectWorkspaceView";
import { useWorkspace, WorkspaceProvider } from "@/store/workspaceStore";

function ManuscriptHostView() {
  const { activeRunId, activeSection, runs, setActiveRunId } = useWorkspace();
  const [mode, setMode] = useState<"studio" | "run-editor">("studio");

  return (
    <div className="flex h-full flex-col overflow-hidden">
      <div className="flex shrink-0 items-center justify-between gap-2 border-b border-line bg-surface/70 px-4 py-1.5">
        <SegmentedControl
          value={mode}
          onChange={setMode}
          options={[
            { value: "studio", label: "Overleaf LaTeX Studio" },
            { value: "run-editor", label: "Run Manuscript Editor (FastAPI)" },
          ]}
        />
        {mode === "run-editor" && (
          <div className="flex items-center gap-2 text-xs">
            <span className="text-[11px] text-ink-muted">Run:</span>
            <select
              aria-label="Select run for manuscript editor"
              value={activeRunId ?? ""}
              onChange={(e) => setActiveRunId(e.target.value || null)}
              className="rounded-md border border-line-strong bg-surface px-2 py-0.5 font-mono text-[11px] text-ink"
            >
              <option value="">Select run…</option>
              {runs.map((r) => (
                <option key={r.runId} value={r.runId}>
                  {r.runId}
                </option>
              ))}
            </select>
          </div>
        )}
      </div>
      <div className="flex-1 min-h-0 overflow-hidden">
        {mode === "run-editor" ? (
          <div className="h-full overflow-y-auto p-4">
            <ManuscriptEditor runId={activeRunId ?? ""} section={activeSection ?? undefined} />
          </div>
        ) : (
          <ManuscriptStudioView />
        )}
      </div>
    </div>
  );
}

function ActiveViewRouter() {
  const { activeView, loading, error, refreshAll, workspace } = useWorkspace();

  if (loading && !workspace) {
    return <LoadingState label="Connecting to scientific repository & evidence layer…" />;
  }
  if (error && !workspace) {
    return <ErrorState message={error} onRetry={() => void refreshAll()} />;
  }

  switch (activeView) {
    case "workspace":
      return <ProjectWorkspaceView />;
    case "intelligence":
      return <ResearchIntelligenceView />;
    case "agents":
      return <AgentMissionControlView />;
    case "literature":
      return <LiteratureExplorerView />;
    case "manuscript":
      return <ManuscriptHostView />;
    case "experiments":
      return <ExperimentExplorerView />;
    case "validation":
      return <ScientificValidationView />;
    case "models":
      return <ModelControlCenterView />;
    default:
      return <ProjectWorkspaceView />;
  }
}

export default function App() {
  return (
    <WorkspaceProvider>
      <AppShell>
        <ActiveViewRouter />
      </AppShell>
    </WorkspaceProvider>
  );
}
