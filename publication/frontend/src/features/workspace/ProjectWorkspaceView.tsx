import React, { useEffect, useState } from "react";
import {
  ChevronRight,
  FileCode,
  FileImage,
  FileJson,
  FileSpreadsheet,
  FileText,
  Folder,
  FolderOpen,
  FolderPlus,
  GitCommit,
  Hash,
  Layers,
  ShieldAlert,
} from "lucide-react";
import { Panel, PanelGroup, PanelResizeHandle } from "react-resizable-panels";
import {
  Badge,
  Button,
  EmptyState,
  ErrorState,
  LoadingState,
  PanelHeader,
} from "@/components/ui/primitives";
import { api } from "@/lib/api";
import { studioClient } from "@/studioClient";
import { cn, formatBytes, shortSha } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type { FileContentResponse, FileEntry } from "@/types/research";

function fileIcon(entry: FileEntry) {
  if (entry.kind === "directory") return <Folder className="h-3.5 w-3.5 text-accent" />;
  switch (entry.extension) {
    case ".json":
      return <FileJson className="h-3.5 w-3.5 text-warning" />;
    case ".csv":
      return <FileSpreadsheet className="h-3.5 w-3.5 text-verified" />;
    case ".png":
    case ".jpg":
    case ".svg":
      return <FileImage className="h-3.5 w-3.5 text-violet" />;
    case ".py":
    case ".tex":
    case ".yaml":
    case ".yml":
      return <FileCode className="h-3.5 w-3.5 text-accent" />;
    default:
      return <FileText className="h-3.5 w-3.5 text-ink-muted" />;
  }
}

export function ProjectWorkspaceView() {
  const { workspace, claims, inspect, setActiveView, health } = useWorkspace();
  const [currentDir, setCurrentDir] = useState<string>("publication");
  const [entries, setEntries] = useState<FileEntry[]>([]);
  const [loadingDir, setLoadingDir] = useState(true);
  const [dirError, setDirError] = useState<string | null>(null);

  const [selectedFile, setSelectedFile] = useState<FileContentResponse | null>(null);
  const [loadingFile, setLoadingFile] = useState(false);
  const [importModalOpen, setImportModalOpen] = useState(false);
  const [importPath, setImportPath] = useState("");
  const [importNotice, setImportNotice] = useState<string | null>(null);

  useEffect(() => {
    let active = true;
    setLoadingDir(true);
    setDirError(null);
    api
      .files(currentDir)
      .then((res) => {
        if (active) setEntries(res.entries);
      })
      .catch((err) => {
        if (active) setDirError(err.message);
      })
      .finally(() => {
        if (active) setLoadingDir(false);
      });
    return () => {
      active = false;
    };
  }, [currentDir]);

  const openEntry = async (entry: FileEntry) => {
    if (entry.kind === "directory") {
      setCurrentDir(entry.path);
      return;
    }
    setLoadingFile(true);
    try {
      const content = await api.fileContent(entry.path);
      setSelectedFile(content);
    } catch (err: any) {
      setSelectedFile({
        path: entry.path,
        name: entry.name,
        kind: "text",
        mimeType: "text/plain",
        size: entry.size,
        content: `Error reading file: ${err.message}`,
      });
    } finally {
      setLoadingFile(false);
    }
  };

  const breadcrumbs = currentDir ? currentDir.split("/") : [];

  const quickShortcuts = [
    { label: "Repo Root", dir: "" },
    { label: "publication/", dir: "publication" },
    { label: "evidence/", dir: "publication/evidence" },
    { label: "audit/", dir: "publication/audit" },
    { label: "reviews/", dir: "publication/reviews" },
    { label: "docs/", dir: "docs" },
    { label: "results/", dir: "results" },
  ];

  return (
    <div className="flex h-full flex-col overflow-hidden">
      {/* Top Project Overview Strip */}
      <div className="shrink-0 border-b border-line bg-surface px-4 py-3">
        <div className="flex flex-wrap items-start justify-between gap-3">
          <div className="min-w-0 max-w-3xl">
            <div className="flex items-center gap-2">
              <h2 className="font-editorial text-lg font-medium tracking-tight text-ink truncate">
                {workspace?.projectTitle ?? "Matched Non-Spatial Dyadic Auditing of Spatial CCC Inference"}
              </h2>
              <Badge tone="neutral" className="font-mono text-[10px] shrink-0">
                <GitCommit className="h-3 w-3" /> {workspace?.gitHead ?? "main"}
              </Badge>
            </div>
            <p className="mt-1 text-xs leading-relaxed text-ink-secondary line-clamp-2">
              {workspace?.coreGoal}
            </p>
          </div>
          <div className="flex items-center gap-2 shrink-0">
            <Button variant="secondary" size="sm" onClick={() => setImportModalOpen(true)}>
              <FolderPlus className="h-3.5 w-3.5" />
              Import / Switch Folder
            </Button>
            <Button variant="primary" size="sm" onClick={() => setActiveView("intelligence")}>
              Open Knowledge Graph
            </Button>
          </div>
        </div>

        {/* 5-Stage Narrative Arc Ribbon */}
        {workspace?.narrativeArc && workspace.narrativeArc.length > 0 && (
          <div className="mt-3 grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-5 gap-2">
            {workspace.narrativeArc.map((arc) => (
              <div
                key={arc.stage}
                className="rounded-lg border border-line bg-panel/60 px-2.5 py-2 hover:border-line-strong transition-colors"
              >
                <div className="flex items-center justify-between gap-1">
                  <span className="text-[11px] font-semibold text-ink truncate">{arc.stage}</span>
                  <span className="font-mono text-[10px] text-accent shrink-0">
                    {arc.claims.join(",")}
                  </span>
                </div>
                <p className="mt-1 text-[11px] leading-snug text-ink-muted line-clamp-2">
                  {arc.focus}
                </p>
              </div>
            ))}
          </div>
        )}
      </div>

      {/* Main Resizable Split: File Browser + Workstreams + Inline Artifact Viewer */}
      <div className="flex-1 min-h-0">
        <PanelGroup direction="horizontal" autoSaveId="bps-workspace-split">
          {/* Left: File Explorer */}
          <Panel defaultSize={36} minSize={24}>
            <div className="flex h-full flex-col bg-surface">
              <PanelHeader
                title="Repository Explorer"
                subtitle={workspace?.repoRoot}
                actions={
                  <span className="font-mono text-[10px] text-ink-muted">
                    {entries.length} items
                  </span>
                }
              />

              {/* Quick directory pills */}
              <div className="flex flex-wrap gap-1 border-b border-line bg-panel/40 px-3 py-2">
                {quickShortcuts.map((q) => (
                  <button
                    key={q.label}
                    type="button"
                    onClick={() => setCurrentDir(q.dir)}
                    className={cn(
                      "rounded-md px-2 py-0.5 font-mono text-[10px] transition-colors cursor-pointer",
                      currentDir === q.dir
                        ? "bg-accent-soft text-accent font-medium"
                        : "text-ink-muted hover:bg-elevated hover:text-ink"
                    )}
                  >
                    {q.label}
                  </button>
                ))}
              </div>

              {/* Breadcrumbs */}
              <div className="flex items-center gap-1 border-b border-line px-3 py-1.5 text-[11px] font-mono text-ink-muted overflow-x-auto">
                <button
                  type="button"
                  onClick={() => setCurrentDir("")}
                  className="hover:text-ink cursor-pointer"
                >
                  root
                </button>
                {breadcrumbs.map((seg, i) => {
                  const nextDir = breadcrumbs.slice(0, i + 1).join("/");
                  return (
                    <React.Fragment key={nextDir}>
                      <ChevronRight className="h-3 w-3 shrink-0 opacity-50" />
                      <button
                        type="button"
                        onClick={() => setCurrentDir(nextDir)}
                        className="hover:text-ink cursor-pointer"
                      >
                        {seg}
                      </button>
                    </React.Fragment>
                  );
                })}
              </div>

              <div className="flex-1 overflow-y-auto divide-y divide-line/60">
                {loadingDir ? (
                  <LoadingState label="Reading directory…" />
                ) : dirError ? (
                  <ErrorState message={dirError} />
                ) : entries.length === 0 ? (
                  <EmptyState title="Empty folder" description="No readable files in this directory." />
                ) : (
                  entries.map((entry) => {
                    const isSelected = selectedFile?.path === entry.path;
                    return (
                      <button
                        key={entry.path}
                        type="button"
                        onClick={() => void openEntry(entry)}
                        className={cn(
                          "flex w-full items-center justify-between gap-2 px-3 py-2 text-left text-xs transition-colors cursor-pointer",
                          isSelected
                            ? "bg-accent-soft text-accent"
                            : "hover:bg-panel/70 text-ink"
                        )}
                      >
                        <div className="flex items-center gap-2 min-w-0">
                          {fileIcon(entry)}
                          <span className="truncate font-mono text-[11.5px]">{entry.name}</span>
                        </div>
                        <div className="flex items-center gap-1.5 shrink-0">
                          {entry.linkedClaims && entry.linkedClaims.length > 0 && (
                            <Badge tone="verified" className="font-mono text-[9.5px]">
                              {entry.linkedClaims.join(",")}
                            </Badge>
                          )}
                          {entry.kind === "file" && (
                            <span className="font-mono text-[10px] text-ink-muted tabular-nums">
                              {formatBytes(entry.size)}
                            </span>
                          )}
                        </div>
                      </button>
                    );
                  })
                )}
              </div>
            </div>
          </Panel>

          <PanelResizeHandle className="w-[1px] bg-line hover:w-[3px]" />

          {/* Right: Inline Artifact Viewer + Workstream Index */}
          <Panel defaultSize={64} minSize={35}>
            <div className="flex h-full flex-col bg-canvas">
              {selectedFile ? (
                <>
                  <PanelHeader
                    title={
                      <span className="font-mono text-xs">{selectedFile.path}</span>
                    }
                    subtitle={
                      <span className="flex items-center gap-3">
                        <span>{formatBytes(selectedFile.size)}</span>
                        <span>{selectedFile.mimeType}</span>
                        {selectedFile.sha256 && (
                          <span className="inline-flex items-center gap-1 font-mono">
                            <Hash className="h-3 w-3" /> {shortSha(selectedFile.sha256)}
                          </span>
                        )}
                      </span>
                    }
                    actions={
                      <div className="flex items-center gap-1.5">
                        {selectedFile.linkedClaims?.map((cid) => {
                          const claim = claims.find((c) => c.claim_id === cid);
                          return (
                            <Button
                              key={cid}
                              size="xs"
                              variant="secondary"
                              onClick={() =>
                                claim &&
                                inspect({
                                  kind: "claim",
                                  id: claim.claim_id,
                                  title: `${claim.claim_id} · ${claim.claim_type}`,
                                  subtitle: claim.dataset_id,
                                  data: claim,
                                })
                              }
                            >
                              {cid}
                            </Button>
                          );
                        })}
                        <Button size="xs" variant="ghost" onClick={() => setSelectedFile(null)}>
                          Workstreams
                        </Button>
                      </div>
                    }
                  />
                  <div className="flex-1 overflow-auto p-4">
                    {loadingFile ? (
                      <LoadingState label="Reading artifact…" />
                    ) : selectedFile.kind === "image" && selectedFile.assetUrl ? (
                      <div className="flex flex-col items-center justify-center rounded-xl border border-line bg-white p-4">
                        <img
                          src={selectedFile.assetUrl}
                          alt={selectedFile.name}
                          className="max-h-[70vh] w-auto object-contain"
                        />
                      </div>
                    ) : selectedFile.kind === "pdf" && selectedFile.assetUrl ? (
                      <iframe
                        src={selectedFile.assetUrl}
                        title={selectedFile.name}
                        className="h-full min-h-[600px] w-full rounded-xl border border-line bg-white"
                      />
                    ) : (
                      <pre className="rounded-xl border border-line bg-surface p-4 font-mono text-[12px] leading-relaxed text-ink overflow-x-auto whitespace-pre-wrap break-words">
                        {selectedFile.content}
                      </pre>
                    )}
                  </div>
                </>
              ) : (
                <>
                  <PanelHeader
                    title="Research Workstreams & Evidence Structure"
                    subtitle="Select any file on the left to inspect its provenance, or click a workstream claim below."
                  />
                  <div className="flex-1 overflow-y-auto p-4 space-y-3">
                    {workspace?.workstreams.map((ws) => (
                      <div
                        key={ws.id}
                        className="rounded-xl border border-line bg-surface p-4 transition-colors hover:border-line-strong"
                      >
                        <div className="flex flex-wrap items-start justify-between gap-2">
                          <div>
                            <div className="flex items-center gap-2">
                              <Layers className="h-3.5 w-3.5 text-accent" />
                              <h3 className="text-sm font-semibold text-ink">{ws.title}</h3>
                            </div>
                            <div className="mt-1 text-xs text-ink-secondary">{ws.dataset}</div>
                          </div>
                          <button
                            type="button"
                            onClick={() =>
                              void openEntry({
                                name: ws.source_doc.split("/").pop() ?? ws.source_doc,
                                path: ws.source_doc,
                                kind: "file",
                                size: 0,
                                mtime: "",
                              })
                            }
                            className="font-mono text-[11px] text-accent hover:underline cursor-pointer"
                          >
                            {ws.source_doc}
                          </button>
                        </div>

                        <div className="mt-3 flex flex-wrap gap-1.5">
                          {ws.claim_ids.map((cid) => {
                            const c = claims.find((cl) => cl.claim_id === cid);
                            return (
                              <button
                                key={cid}
                                type="button"
                                onClick={() =>
                                  c &&
                                  inspect({
                                    kind: "claim",
                                    id: c.claim_id,
                                    title: `${c.claim_id} · ${c.claim_type}`,
                                    subtitle: c.dataset_id,
                                    data: c,
                                  })
                                }
                                className="inline-flex items-center gap-1 rounded-md border border-verified/30 bg-verified/10 px-2 py-0.5 font-mono text-[11px] text-verified hover:bg-verified/20 cursor-pointer"
                              >
                                {cid}
                              </button>
                            );
                          })}
                        </div>
                      </div>
                    ))}

                    <div className="rounded-xl border border-line bg-panel/50 p-3.5 flex items-start gap-2.5 text-xs text-ink-secondary">
                      <ShieldAlert className="h-4 w-4 text-warning shrink-0 mt-0.5" />
                      <div>
                        <span className="font-medium text-ink">Safety confinement active:</span>{" "}
                        Private submissions (<code className="font-mono">Papers/</code>) and credential files (<code className="font-mono">.env</code>) are strictly excluded from the workspace browser and API bridge.
                      </div>
                    </div>
                  </div>
                </>
              )}
            </div>
          </Panel>
        </PanelGroup>
      </div>

      {/* Folder Import / Switch Modal */}
      {importModalOpen && (
        <div
          className="fixed inset-0 z-50 flex items-center justify-center bg-black/55 p-4 backdrop-blur-[2px]"
          onClick={() => setImportModalOpen(false)}
        >
          <div
            className="w-full max-w-lg rounded-xl border border-line-strong bg-surface p-5 shadow-2xl space-y-4"
            onClick={(e) => e.stopPropagation()}
          >
            <div className="flex items-center gap-2.5">
              <FolderOpen className="h-4.5 w-4.5 text-accent" />
              <h3 className="text-sm font-semibold text-ink">Select or Import Research Workspace</h3>
            </div>
            <p className="text-xs leading-relaxed text-ink-secondary">
              BioPaperStudio is journal- and project-independent. Point to any local research repository containing a <code className="font-mono">publication/</code> manifest, or register a new project once the FastAPI backend is online.
            </p>
            <div className="space-y-2">
              <label className="text-[11px] font-medium text-ink-muted">Active workspace root</label>
              <div className="rounded-lg border border-line bg-panel px-3 py-2 font-mono text-xs text-ink">
                {workspace?.repoRoot}
              </div>
            </div>
            <div className="space-y-2">
              <label className="text-[11px] font-medium text-ink-muted">Import another folder path</label>
              <input
                type="text"
                value={importPath}
                onChange={(e) => setImportPath(e.target.value)}
                placeholder="/Users/you/Documents/another-research-project"
                className="w-full rounded-lg border border-line-strong bg-canvas px-3 py-2 font-mono text-xs text-ink placeholder:text-ink-muted focus:border-accent focus:outline-none"
              />
            </div>
            {importNotice && (
              <div className="rounded-lg border border-warning/30 bg-warning/10 p-2.5 text-xs text-ink">
                {importNotice}
              </div>
            )}
            <div className="flex items-center justify-end gap-2 pt-2">
              <Button variant="ghost" onClick={() => setImportModalOpen(false)}>
                Close
              </Button>
              <Button
                variant="primary"
                onClick={async () => {
                  if (!importPath.trim()) {
                    setImportNotice("Enter an absolute local repository path first.");
                    return;
                  }
                  if (health?.mode !== "fastapi") {
                    setImportNotice(
                      "Multi-project hot-switching requires the FastAPI backend (POST /api/workspace/select). Currently connected to Local Repo Bridge pinned to Thesis-ccc."
                    );
                    return;
                  }
                  try {
                    const res = await studioClient.selectWorkspace(importPath.trim());
                    setImportNotice(`Workspace switched to ${res.path}.`);
                  } catch (err: any) {
                    setImportNotice(err?.message ?? "Workspace switch failed.");
                  }
                }}
              >
                Switch Workspace
              </Button>
            </div>
          </div>
        </div>
      )}
    </div>
  );
}
