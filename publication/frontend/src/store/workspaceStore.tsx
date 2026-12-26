import React, { createContext, useCallback, useContext, useEffect, useState } from "react";
import { api } from "@/lib/api";
import type {
  ClaimRecord,
  ExperimentRecord,
  FigureRecord,
  HealthResponse,
  InspectorTarget,
  MindMapData,
  ModelsPayload,
  ReferenceRecord,
  RunSummary,
  ValidationPayload,
  ViewId,
  WorkspaceSummary,
} from "@/types/research";

export type ThemeMode = "dark" | "light";

interface WorkspaceContextValue {
  activeView: ViewId;
  setActiveView: (v: ViewId) => void;
  theme: ThemeMode;
  toggleTheme: () => void;
  commandOpen: boolean;
  setCommandOpen: (open: boolean) => void;
  inspectorOpen: boolean;
  setInspectorOpen: (open: boolean) => void;
  inspectorTarget: InspectorTarget | null;
  inspect: (target: InspectorTarget | null) => void;

  loading: boolean;
  error: string | null;
  refreshAll: () => Promise<void>;

  health: HealthResponse | null;
  workspace: WorkspaceSummary | null;
  mindMap: MindMapData | null;
  claims: ClaimRecord[];
  experiments: ExperimentRecord[];
  experimentDatasets: Array<{ id: string; label: string; claimIds: string[] }>;
  figures: FigureRecord[];
  references: ReferenceRecord[];
  validation: ValidationPayload | null;
  models: ModelsPayload | null;
  runs: RunSummary[];
  activeRunId: string | null;
  setActiveRunId: (id: string | null) => void;
  activeSection: string | null;
  setActiveSection: (section: string | null) => void;
}

const WorkspaceContext = createContext<WorkspaceContextValue | null>(null);

const VIEW_ORDER: ViewId[] = [
  "workspace",
  "intelligence",
  "agents",
  "literature",
  "manuscript",
  "experiments",
  "validation",
  "models",
];

export function WorkspaceProvider({ children }: { children: React.ReactNode }) {
  const [activeView, setActiveView] = useState<ViewId>("intelligence");
  const [theme, setTheme] = useState<ThemeMode>(() => {
    if (typeof window !== "undefined") {
      const saved = window.localStorage.getItem("bps_theme");
      if (saved === "light" || saved === "dark") return saved;
    }
    return "dark";
  });
  const [commandOpen, setCommandOpen] = useState(false);
  const [inspectorOpen, setInspectorOpen] = useState(true);
  const [inspectorTarget, setInspectorTarget] = useState<InspectorTarget | null>(null);

  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);

  const [health, setHealth] = useState<HealthResponse | null>(null);
  const [workspace, setWorkspace] = useState<WorkspaceSummary | null>(null);
  const [mindMap, setMindMap] = useState<MindMapData | null>(null);
  const [claims, setClaims] = useState<ClaimRecord[]>([]);
  const [experiments, setExperiments] = useState<ExperimentRecord[]>([]);
  const [experimentDatasets, setExperimentDatasets] = useState<
    Array<{ id: string; label: string; claimIds: string[] }>
  >([]);
  const [figures, setFigures] = useState<FigureRecord[]>([]);
  const [references, setReferences] = useState<ReferenceRecord[]>([]);
  const [validation, setValidation] = useState<ValidationPayload | null>(null);
  const [models, setModels] = useState<ModelsPayload | null>(null);
  const [runs, setRuns] = useState<RunSummary[]>([]);
  const [activeRunId, setActiveRunId] = useState<string | null>(null);
  const [activeSection, setActiveSection] = useState<string | null>(null);

  useEffect(() => {
    const root = document.documentElement;
    if (theme === "dark") root.classList.add("dark");
    else root.classList.remove("dark");
    window.localStorage.setItem("bps_theme", theme);
  }, [theme]);

  const toggleTheme = useCallback(() => {
    setTheme((prev) => (prev === "dark" ? "light" : "dark"));
  }, []);

  const inspect = useCallback((target: InspectorTarget | null) => {
    setInspectorTarget(target);
    if (target) setInspectorOpen(true);
  }, []);

  const refreshAll = useCallback(async () => {
    setLoading(true);
    setError(null);
    try {
      const [
        healthRes,
        wsRes,
        mmRes,
        claimsRes,
        expRes,
        figRes,
        litRes,
        valRes,
        modRes,
        runsRes,
      ] = await Promise.all([
        api.health(),
        api.workspace(),
        api.mindMap(),
        api.claims(),
        api.experiments(),
        api.figures(),
        api.literature(),
        api.validation(),
        api.models(),
        api.runs(),
      ]);
      setHealth(healthRes);
      setWorkspace(wsRes);
      setMindMap(mmRes);
      setClaims(claimsRes.claims);
      setExperiments(expRes.experiments);
      setExperimentDatasets(expRes.datasets);
      setFigures(figRes.figures);
      setReferences(litRes.references);
      setValidation(valRes);
      setModels(modRes);
      setRuns(runsRes.runs);
      if (runsRes.runs.length > 0) {
        setActiveRunId((prev) => prev ?? runsRes.runs[0].runId);
      }
    } catch (err: any) {
      setError(err?.message ?? "Failed to connect to repository bridge or FastAPI backend.");
    } finally {
      setLoading(false);
    }
  }, []);

  useEffect(() => {
    void refreshAll();
  }, [refreshAll]);

  // Global keyboard shortcuts (Linear / Obsidian style)
  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      const meta = e.metaKey || e.ctrlKey;
      const tag = (e.target as HTMLElement | null)?.tagName;
      const inEditable =
        tag === "INPUT" ||
        tag === "TEXTAREA" ||
        (e.target as HTMLElement | null)?.isContentEditable ||
        Boolean((e.target as HTMLElement | null)?.closest(".cm-editor"));

      if (meta && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setCommandOpen((o) => !o);
        return;
      }
      if (meta && e.key === ".") {
        e.preventDefault();
        setInspectorOpen((o) => !o);
        return;
      }
      if (meta && e.shiftKey && e.key.toLowerCase() === "l") {
        e.preventDefault();
        toggleTheme();
        return;
      }
      if (!inEditable && !meta && !e.altKey && e.key >= "1" && e.key <= "8") {
        const idx = Number(e.key) - 1;
        if (VIEW_ORDER[idx]) {
          e.preventDefault();
          setActiveView(VIEW_ORDER[idx]);
        }
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [toggleTheme]);

  return (
    <WorkspaceContext.Provider
      value={{
        activeView,
        setActiveView,
        theme,
        toggleTheme,
        commandOpen,
        setCommandOpen,
        inspectorOpen,
        setInspectorOpen,
        inspectorTarget,
        inspect,
        loading,
        error,
        refreshAll,
        health,
        workspace,
        mindMap,
        claims,
        experiments,
        experimentDatasets,
        figures,
        references,
        validation,
        models,
        runs,
        activeRunId,
        setActiveRunId,
        activeSection,
        setActiveSection,
      }}
    >
      {children}
    </WorkspaceContext.Provider>
  );
}

export function useWorkspace() {
  const ctx = useContext(WorkspaceContext);
  if (!ctx) throw new Error("useWorkspace must be used inside WorkspaceProvider");
  return ctx;
}
