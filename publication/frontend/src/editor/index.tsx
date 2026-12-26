import { useEffect, useRef, useState } from "react";
import type { CompileResult } from "../types/research";

type Props = { runId: string; section?: string };
type Preview = CompileResult & { revision: number | null };
type Source = { tex: string; revision: number; template: boolean; preview?: Preview };

async function request<T>(url: string, options?: RequestInit): Promise<T> {
  const response = await fetch(url, options);
  const data = await response.json().catch(() => null);
  if (!response.ok || !data) {
    throw new Error(typeof data?.detail === "string" ? data.detail : "Editor unavailable. Check the local FastAPI server.");
  }
  return data;
}

export default function ManuscriptEditor(props: Props) {
  return props.runId ? <Editor key={props.runId} {...props} /> : <p>Select a run to edit its manuscript.</p>;
}

function Editor({ runId, section }: Props) {
  const root = "/api/runs/" + encodeURIComponent(runId) + "/editor";
  const [source, setSource] = useState<Source>();
  const [tex, setTex] = useState("");
  const [preview, setPreview] = useState<Preview>();
  const [busy, setBusy] = useState("");
  const [error, setError] = useState("");
  const [reload, setReload] = useState(0);
  const area = useRef<HTMLTextAreaElement>(null);
  const dirty = !!source && source.tex !== tex;

  useEffect(() => {
    const controller = new AbortController();
    setError("");
    request<Source>(root + "/source", { signal: controller.signal }).then(data => {
      if (controller.signal.aborted) return;
      setSource(data);
      setTex(data.tex);
      setPreview(data.preview);
    }).catch(e => { if (!controller.signal.aborted) setError(e.message); });
    return () => controller.abort();
  }, [root, reload]);

  useEffect(() => {
    if (!dirty) return;
    const warn = (event: BeforeUnloadEvent) => event.preventDefault();
    window.addEventListener("beforeunload", warn);
    return () => window.removeEventListener("beforeunload", warn);
  }, [dirty]);

  useEffect(() => {
    const el = area.current;
    if (!el || !section) return;
    const normalize = (s: string) => s.toLowerCase().replace(/[^a-z]/g, "");
    for (const heading of el.value.matchAll(/\\section\*?\{([^}]+)\}/g)) {
      if (normalize(heading[1]) !== normalize(section)) continue;
      el.focus();
      el.setSelectionRange(heading.index!, heading.index! + heading[0].length);
      const rows = el.value.slice(0, heading.index).split("\n").length;
      el.scrollTop = (rows - 2) * parseFloat(getComputedStyle(el).lineHeight);
      break;
    }
  }, [section, !!source]);

  async function save(compile: boolean) {
    if (!source || busy) return;
    setError("");
    setBusy("Saving…");
    try {
      let revision = source.revision;
      if (dirty) {
        const saved = await request<Source>(root + "/source", {
          method: "PUT", headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ revision, tex }),
        });
        revision = saved.revision;
        setSource({ ...source, revision, tex: saved.tex });
        setTex(saved.tex);
      }
      if (compile) {
        setBusy("Compiling locally…");
        setPreview(await request<Preview>(root + "/compile?revision=" + revision, { method: "POST" }));
      }
    } catch (e) {
      setError(String(e instanceof Error ? e.message : e));
    } finally {
      setBusy("");
    }
  }

  const secondary = "rounded-md border border-line-strong px-3 py-1.5 hover:bg-panel disabled:opacity-50";
  if (!source) return error ? <div role="alert">{error} <button className={secondary} onClick={() => setReload(n => n + 1)}>Retry</button></div> : <p>Loading manuscript…</p>;
  const current = !dirty && preview?.revision === source.revision;
  return (
    <section aria-label="Manuscript editor" className="space-y-3 text-sm text-ink">
      <header className="flex flex-wrap items-center gap-2">
        <h2 className="mr-auto font-serif text-xl">Manuscript</h2>
        <span role="status" className="text-ink-secondary">
          {busy || (dirty ? "Unsaved edits" : source.revision ? "Draft " + source.revision : source.template ? "PLOS template" : "Original")}
        </span>
        <button type="button" className={secondary} disabled={!!busy || !dirty} onClick={() => save(false)}>Save draft</button>
        <button type="button" disabled={!!busy} className="rounded-md bg-accent px-3 py-1.5 text-white disabled:opacity-50" onClick={() => save(true)}>
          {dirty ? "Save and compile" : "Compile PDF"}
        </button>
      </header>
      {source.template && <p className="text-warning">This run has no generated manuscript. Edits start from the PLOS template.</p>}
      <p className="text-xs text-ink-secondary">Drafts stay in this run. Keep the title, preamble, FIXED blocks and pending author markers intact.</p>
      {error && <p role="alert" className="text-danger">{error}</p>}
      <div className="flex flex-wrap gap-3">
        <textarea ref={area} aria-label="LaTeX source" value={tex} readOnly={!!busy} spellCheck={false}
          className="h-[60vh] min-w-0 flex-1 basis-96 resize-y rounded-lg border border-line-strong bg-surface p-4 font-mono text-xs leading-6 focus:outline-accent"
          onChange={event => setTex(event.target.value)} />
        {preview?.ok && preview.pdfUrl && <div className="min-w-0 flex-1 basis-96">
          <a className="text-accent underline" href={preview.pdfUrl} target="_blank" rel="noreferrer">
            {current ? "Open compiled PDF" : "Open previous PDF · source may differ"}
          </a>
          <iframe title="Compiled manuscript" src={preview.pdfUrl} className="h-[56vh] w-full rounded-lg border border-line" />
        </div>}
      </div>
      {preview && <details open={!preview.ok} className="rounded-lg border border-line bg-panel p-3">
        <summary className="cursor-pointer">{current ? "Compilation log" : "Previous compilation log"} · {preview.ok ? "PDF built" : "Build failed"} · {preview.warnings.length} warnings</summary>
        {!preview.ok && <p role="alert" className="text-danger">{preview.errors.join("\n")}</p>}
        <pre className="max-h-64 overflow-auto whitespace-pre-wrap break-all text-xs">{preview.log}</pre>
      </details>}
    </section>
  );
}
