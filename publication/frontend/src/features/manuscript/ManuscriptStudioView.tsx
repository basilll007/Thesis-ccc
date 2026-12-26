import { useEffect, useMemo, useRef, useState } from "react";
import CodeMirror, { EditorView } from "@uiw/react-codemirror";
import { StreamLanguage } from "@codemirror/language";
import { oneDark } from "@codemirror/theme-one-dark";
import { Panel, PanelGroup, PanelResizeHandle } from "react-resizable-panels";
import {
  Download,
  FileText,
  LockKeyhole,
  Play,
  Plus,
  Save,
  ShieldAlert,
} from "lucide-react";
import {
  Badge,
  Button,
  EmptyState,
  ErrorState,
  LoadingState,
  SegmentedControl,
} from "@/components/ui/primitives";
import { api } from "@/lib/api";
import { useWorkspace } from "@/store/workspaceStore";
import type { CompileResult, ManuscriptPayload } from "@/types/research";
import { analyze, integrity, latexSentence } from "./manuscriptAnalysis";
import { EditorialReader } from "./EditorialReader";

const extensions = [
  EditorView.lineWrapping,
  StreamLanguage.define({
    token(stream) {
      if (stream.match(/^%.*/)) return "comment";
      if (stream.match(/^\\(?:[a-zA-Z]+\*?|.)/)) return "keyword";
      if (stream.match(/^\[PENDING[^\]]*\]/)) return "string";
      if (stream.match(/^[{}[\]$]/)) return "bracket";
      stream.match(/^[^%\\{}[\]$]+/) || stream.next();
      return null;
    },
  }),
];

// The shell unmounts views on navigation. Keep edits in this tab only.
const buffers = new Map<string, string>();

function Evidence({
  insert,
  locked,
}: {
  insert: (text: string) => void;
  locked: boolean;
}) {
  const { references, claims } = useWorkspace();
  const [query, setQuery] = useState("");
  const [mode, setMode] = useState("cite");
  const matches = (s: string) =>
    s.toLowerCase().includes(query.trim().toLowerCase());
  const papers = references.filter(
    (r) =>
      r.status === "VERIFIED" &&
      matches(r.key + " " + r.title + " " + r.authors),
  );
  const records = claims.filter((c) =>
    matches(c.claim_id + " " + c.claim_text),
  );
  return (
    <>
      <div className="flex flex-wrap gap-1 p-2">
        {["cite", "claim"].map((key) => (
          <Button
            key={key}
            size="xs"
            variant={mode === key ? "secondary" : "ghost"}
            onClick={() => {
              setQuery("");
              setMode(key);
            }}
          >
            {key === "cite" ? "Verified Citations" : "Verified Claims"}
          </Button>
        ))}
        <input
          className="mt-1 w-full min-w-0 rounded-md border bg-canvas p-2 outline-accent"
          placeholder="Filter evidence…"
          aria-label="Filter evidence"
          value={query}
          onChange={(e) => setQuery(e.target.value)}
        />
        <p className="mt-1 px-1 text-[11px] text-ink-muted">
          {locked ? "Read-only template" : "Insert at the editor cursor"}
        </p>
      </div>
      {mode === "cite"
        ? papers.map((r) => (
            <button
              key={r.key}
              disabled={locked}
              onClick={() => insert("\\cite{" + r.key + "}")}
              className="block w-full cursor-pointer border-t p-3 text-left hover:bg-accent-soft disabled:cursor-default"
            >
              <span className="flex items-center justify-between font-mono text-[11px] text-accent">
                {r.key}
                <Plus size={12} />
              </span>
              <span className="mt-1 block leading-relaxed">{r.title}</span>
            </button>
          ))
        : records.map((c) => {
            const barred =
              !/^C(0[1-9]|1[0-4])$/.test(c.claim_id) ||
              c.verification_status !== "VERIFIED" ||
              !["main", "supplement"].includes(c.manuscript_use);
            return (
              <button
                key={c.claim_id}
                disabled={locked || barred}
                onClick={() => insert(latexSentence(c.claim_text))}
                title={
                  barred ? "Excluded from manuscript" : c.evidence_artifact
                }
                className="block w-full cursor-pointer border-t p-3 text-left enabled:hover:bg-accent-soft disabled:cursor-default"
              >
                <span className="flex flex-wrap items-center justify-between gap-1 font-mono">
                  {c.claim_id}
                  {barred ? (
                    <Badge tone="danger">QUARANTINED</Badge>
                  ) : (
                    <Badge tone="verified">
                      {c.manuscript_use} <Plus size={11} />
                    </Badge>
                  )}
                </span>
                {!barred && (
                  <>
                    <span className="my-1 block leading-relaxed">
                      {c.claim_text}
                    </span>
                    <span className="text-[10px] text-ink-muted">
                      {c.dataset_id} · {c.author_approval}
                    </span>
                  </>
                )}
              </button>
            );
          })}
      {!(mode === "cite" ? papers : records).length && (
        <p className="p-3 text-ink-muted">No matching evidence.</p>
      )}
    </>
  );
}

function Preview({
  url,
  result,
  busy,
  compile,
  stale,
}: {
  url: string | null;
  result?: CompileResult;
  busy: boolean;
  compile: () => void;
  stale: boolean;
}) {
  return (
    <>
      {url ? (
        <>
          <div className="flex flex-wrap items-center justify-between gap-1 border-b px-3 py-2">
            <Badge tone={stale ? "warning" : "neutral"}>
              {stale ? "Source changed" : "Latest build"}
              {result
                ? " · " + (result.durationMs / 1000).toFixed(2) + " s"
                : ""}
            </Badge>
            <a
              className="inline-flex items-center gap-1 text-accent hover:underline"
              download="manuscript.pdf"
              href={url}
            >
              <Download size={13} />
              Download
            </a>
          </div>
          <iframe
            className="min-h-0 w-full flex-1"
            src={url + "#toolbar=0&view=FitH"}
            title="Compiled manuscript"
          />
        </>
      ) : (
        <div className="min-h-0 flex-1 overflow-auto">
          <EmptyState
            icon={<FileText size={20} />}
            title={result && !result.ok ? "Compilation failed" : "PDF Preview"}
            description={
              result && !result.ok
                ? "Review the compiler log below, then try again."
                : "Build the current LaTeX source to preview the journal layout."
            }
            action={
              <Button variant="primary" disabled={busy} onClick={compile}>
                <Play size={12} /> Compile with TinyTeX
              </Button>
            }
          />
        </div>
      )}
      {result && (
        <details
          key={result.compiledAt}
          open={!result.ok}
          className="max-h-[45%] shrink-0 overflow-auto border-t bg-surface"
        >
          <summary className="sticky top-0 cursor-pointer bg-surface p-3">
            TinyTeX log · {result.durationMs} ms ·{" "}
            <span className="text-danger">{result.errors.length} errors</span> ·{" "}
            <span className="text-warning">
              {result.warnings.length} warnings
            </span>
          </summary>
          <pre className="px-3 pb-3 text-[11px] whitespace-pre-wrap break-all">
            <span className="text-danger">{result.errors.join("\n")}</span>
            {"\n"}
            <span className="text-warning">{result.warnings.join("\n")}</span>
            {"\n"}
            {result.log}
          </pre>
        </details>
      )}
    </>
  );
}

type Sources = { draft: ManuscriptPayload; template: ManuscriptPayload };

export function ManuscriptStudioView() {
  const [sources, setSources] = useState<Sources>();
  const [error, setError] = useState("");
  const [attempt, setAttempt] = useState(0);
  useEffect(() => {
    let active = true;
    Promise.all([api.manuscript(), api.manuscript("template")])
      .then(([draft, template]) => {
        if (active) setSources({ draft, template });
      })
      .catch((e) => {
        if (active) setError(String(e));
      });
    return () => {
      active = false;
    };
  }, [attempt]);
  if (error)
    return (
      <ErrorState
        message={error}
        onRetry={() => {
          setError("");
          setAttempt(attempt + 1);
        }}
      />
    );
  if (!sources) return <LoadingState label="Opening LaTeX source…" />;
  return <Studio {...sources} />;
}

function Studio({ draft, template }: Sources) {
  const { theme, workspace } = useWorkspace();
  const key = workspace?.repoRoot ?? draft.sourcePath;
  const editor = useRef<EditorView | null>(null);
  const [saved, setSaved] = useState(draft);
  const [text, setText] = useState(() => buffers.get(key) ?? draft.content);
  const [locked, setLocked] = useState(false);
  const [rail, setRail] = useState("outline");
  const [tab, setTab] = useState("pdf");
  const [line, setLine] = useState(1);
  const [busy, setBusy] = useState("");
  const [error, setError] = useState("");
  const [build, setBuild] = useState<{
    source: string;
    result: CompileResult;
  }>();
  const original = locked ? template : saved;
  const source = locked ? template.content : text;
  const dirty = text !== saved.content;
  const { sections, issues } = useMemo(
    () => analyze(source, original),
    [source, original],
  );
  const removed = useMemo(
    () => integrity(source, template.content),
    [source, template],
  );
  const initial = source.indexOf("\\begin{document}");
  function update(value: string) {
    if (locked) return;
    setText(value);
    if (value === saved.content) buffers.delete(key);
    else buffers.set(key, value);
  }
  function jump(n: number) {
    const view = editor.current;
    if (!view) return;
    const pos = view.state.doc.line(Math.min(n, view.state.doc.lines)).from;
    view.dispatch({
      selection: { anchor: pos },
      effects: EditorView.scrollIntoView(pos, { y: "center" }),
    });
    view.focus();
  }
  function insert(value: string) {
    const view = editor.current;
    if (!view || locked) return;
    view.dispatch(view.state.replaceSelection(value), { scrollIntoView: true });
    view.focus();
  }
  async function save() {
    if (busy || locked || !dirty) return;
    setBusy("save");
    setError("");
    try {
      const response = await api.saveDraft(text);
      if (!response.ok) throw new Error("Draft could not be saved.");
      if (buffers.get(key) === text) buffers.delete(key);
      setSaved({
        ...saved,
        ...response,
        content: text,
        sourcePath:
          response.sourcePath ??
          "publication/frontend/.cache/manuscript_draft.tex",
      });
    } catch (e) {
      setError(String(e));
    } finally {
      setBusy("");
    }
  }
  async function compile() {
    if (busy) return;
    setBusy("compile");
    setError("");
    setTab("pdf");
    try {
      setBuild({ source, result: await api.compileManuscript(source) });
    } catch (e) {
      setError(String(e));
    } finally {
      setBusy("");
    }
  }
  return (
    <div
      className="h-full overflow-x-auto text-xs"
      onKeyDown={(e) => {
        if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "s") {
          e.preventDefault();
          void save();
        }
      }}
    >
      <PanelGroup
        direction="horizontal"
        style={{ minWidth: 760 }}
        autoSaveId="manuscript-studio"
      >
        <Panel minSize={19} defaultSize={22} className="bg-surface">
          <div className="flex h-full flex-col">
            <div className="space-y-3 border-b p-2.5">
              <label className="block text-[10px] font-semibold tracking-widest text-ink-muted uppercase">
                Revision
                <select
                  className="mt-1.5 w-full cursor-pointer rounded-md border bg-panel p-2 text-xs font-medium tracking-normal text-ink"
                  value={locked ? "template" : "draft"}
                  onChange={(e) => setLocked(e.target.value === "template")}
                >
                  <option value="draft">
                    Working Studio Draft{dirty ? " •" : ""}
                  </option>
                  <option value="template">PLOS v3.8 Template Baseline</option>
                </select>
              </label>
              <SegmentedControl
                className="w-full [&>button]:flex-1 [&>button]:justify-center [&>button]:px-1"
                value={rail}
                onChange={setRail}
                options={[
                  { value: "outline", label: "Outline" },
                  { value: "evidence", label: "Evidence" },
                ]}
              />
            </div>
            <div className="min-h-0 flex-1 overflow-auto">
              {rail === "outline" ? (
                sections.map((s) => {
                  const outside =
                    s.maxWords &&
                    (s.wordCount > s.maxWords ||
                      s.wordCount < (s.minWords ?? 0));
                  const target =
                    s.startLine === 1 && initial >= 0
                      ? source.slice(0, initial).split("\n").length
                      : s.startLine;
                  return (
                    <button
                      key={s.startLine}
                      onClick={() =>
                        jump(target < s.endLine ? target + 1 : target)
                      }
                      aria-current={line >= s.startLine && line <= s.endLine}
                      className="block w-full cursor-pointer border-b border-l-2 border-l-transparent px-3 py-3 text-left hover:bg-panel aria-[current=true]:border-l-accent aria-[current=true]:bg-accent-soft"
                    >
                      <span className="flex items-center justify-between gap-1 font-medium">
                        {s.name}
                        {s.hasFixedBlock && (
                          <LockKeyhole
                            aria-label="Author-owned block"
                            size={13}
                            className="shrink-0 text-ink-muted"
                          />
                        )}
                      </span>
                      <span className="mt-1.5 flex flex-wrap items-center justify-between gap-1 text-[11px] tabular-nums text-ink-muted">
                        <span className={outside ? "text-warning" : ""}>
                          {s.wordCount} words{" "}
                          {s.maxWords &&
                            "· " +
                              (s.minWords ? s.minWords + "–" : "≤ ") +
                              s.maxWords}
                        </span>
                        {!!s.pendingCount && (
                          <Badge tone="warning" className="text-[9px]">
                            {s.pendingCount} PENDING
                          </Badge>
                        )}
                      </span>
                      {s.maxWords && (
                        <span className="mt-2 block h-1 overflow-hidden rounded-full bg-elevated">
                          <span
                            className={
                              "block h-full " +
                              (outside ? "bg-warning" : "bg-verified")
                            }
                            style={{
                              width:
                                Math.min(
                                  100,
                                  (s.wordCount / s.maxWords) * 100,
                                ) + "%",
                            }}
                          />
                        </span>
                      )}
                    </button>
                  );
                })
              ) : (
                <Evidence locked={locked} insert={insert} />
              )}
            </div>
          </div>
        </Panel>
        <PanelResizeHandle className="w-1 bg-line" />
        <Panel defaultSize={42} minSize={32}>
          <div className="flex h-full flex-col bg-surface">
            <div className="space-y-2 border-b p-2.5">
              <div className="flex items-center gap-2 text-[11px]">
                <FileText size={13} className="shrink-0 text-accent" />
                <span
                  className="truncate font-mono text-ink-secondary"
                  dir="rtl"
                  title={original.sourcePath}
                >
                  {original.sourcePath}
                </span>
                <span
                  className={
                    "ml-auto shrink-0 " +
                    (!locked && dirty ? "text-warning" : "text-ink-muted")
                  }
                >
                  {locked ? "Read only" : dirty ? "● Unsaved" : "Saved"}
                </span>
              </div>
              <div className="flex flex-wrap items-center gap-1.5">
                <Button
                  size="xs"
                  disabled={locked || !!busy || !dirty}
                  onClick={save}
                >
                  <Save size={12} />
                  {busy === "save" ? "Saving…" : "Save Draft"}
                </Button>
                <Button
                  size="xs"
                  variant="primary"
                  disabled={!!busy}
                  onClick={compile}
                >
                  <Play size={12} />
                  {busy === "compile" ? "Building…" : "Compile PDF"}
                </Button>
                <button
                  className="ml-auto cursor-pointer"
                  onClick={() => setTab("reader")}
                >
                  <Badge tone={issues.length ? "warning" : "verified"}>
                    Anti-Slop ·{" "}
                    {issues.length ? issues.length + " warnings" : "100/100"}
                  </Badge>
                </button>
              </div>
            </div>
            {!!removed.length && (
              <div
                role="alert"
                className="max-h-28 overflow-auto border-b bg-warning/10 p-3 leading-relaxed text-warning"
              >
                <ShieldAlert className="mr-1 inline" size={14} />
                Author-owned content changed or removed — {removed.join(", ")}.
                Check the baseline before saving.
              </div>
            )}
            {error && (
              <div role="alert" className="bg-danger/10 p-3 text-danger">
                {error}
              </div>
            )}
            <CodeMirror
              key={String(locked)}
              className="min-h-0 flex-1 overflow-hidden"
              height="100%"
              value={source}
              theme={theme === "dark" ? oneDark : "light"}
              extensions={extensions}
              readOnly={locked}
              onChange={update}
              onCreateEditor={(view) => {
                editor.current = view;
                if (initial >= 0)
                  view.dispatch({
                    selection: {
                      anchor: view.state.doc.line(
                        Math.min(
                          view.state.doc.lines,
                          (sections[1]?.startLine ??
                            view.state.doc.lineAt(initial).number) + 1,
                        ),
                      ).from,
                    },
                    effects: EditorView.scrollIntoView(initial, { y: "start" }),
                  });
              }}
              onUpdate={(u) => {
                if (u.selectionSet || u.docChanged)
                  setLine(
                    u.state.doc.lineAt(u.state.selection.main.head).number,
                  );
              }}
            />
            <div className="flex justify-between border-t px-3 py-2 font-mono text-[10px] text-ink-muted">
              <span>LaTeX · UTF-8</span>
              <span>Ln {line}</span>
            </div>
          </div>
        </Panel>
        <PanelResizeHandle className="w-1 bg-line" />
        <Panel defaultSize={36} minSize={27}>
          <div className="flex h-full flex-col">
            <div className="shrink-0 border-b bg-surface p-2">
              <SegmentedControl
                className="w-full [&>button]:flex-1 [&>button]:justify-center"
                value={tab}
                onChange={setTab}
                options={[
                  { value: "pdf", label: "PDF Preview" },
                  { value: "reader", label: "Editorial Reader & Anti-Slop" },
                ]}
              />
            </div>
            {tab === "pdf" ? (
              <Preview
                url={build ? build.result.pdfUrl : original.pdfUrl}
                result={build?.result}
                stale={source !== (build?.source ?? draft.content)}
                busy={!!busy}
                compile={compile}
              />
            ) : (
              <EditorialReader source={source} issues={issues} jump={jump} />
            )}
          </div>
        </Panel>
      </PanelGroup>
    </div>
  );
}
