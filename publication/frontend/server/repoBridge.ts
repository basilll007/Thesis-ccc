import type { IncomingMessage, ServerResponse } from "node:http";
import { execFile, execSync } from "node:child_process";
import crypto from "node:crypto";
import fs from "node:fs";
import path from "node:path";
import { Readable } from "node:stream";
import { promisify } from "node:util";
import YAML from "yaml";

const execFileAsync = promisify(execFile);

const FRONTEND_DIR = path.resolve(import.meta.dirname, "..");
const PUB_DIR = path.resolve(FRONTEND_DIR, "..");
const REPO_ROOT = path.resolve(PUB_DIR, "..");
const CACHE_DIR = path.join(FRONTEND_DIR, ".cache");
const DRAFT_PATH = path.join(CACHE_DIR, "manuscript_draft.tex");
const LATEX_BUILD_DIR = path.join(CACHE_DIR, "latex-preview");

// Strict path confinement
function resolveSafe(relPath: string, baseDir: string = REPO_ROOT): string | null {
  const cleaned = relPath.replace(/^\/+/, "");
  const full = path.resolve(baseDir, cleaned);
  if (!full.startsWith(baseDir + path.sep) && full !== baseDir) return null;
  // Never expose .env or private Papers/ submissions
  const lower = full.toLowerCase();
  if (
    lower.endsWith("/.env") ||
    lower.includes("/.env.") && !lower.endsWith(".env.example") ||
    lower.includes(`${path.sep}papers${path.sep}`)
  ) {
    return null;
  }
  return full;
}

// RFC-4180 CSV parser
function parseCsv(raw: string): Record<string, string>[] {
  const rows: string[][] = [];
  let row: string[] = [];
  let field = "";
  let inQuotes = false;

  for (let i = 0; i < raw.length; i++) {
    const ch = raw[i];
    if (inQuotes) {
      if (ch === '"') {
        if (raw[i + 1] === '"') {
          field += '"';
          i++;
        } else {
          inQuotes = false;
        }
      } else {
        field += ch;
      }
    } else if (ch === '"') {
      inQuotes = true;
    } else if (ch === ",") {
      row.push(field);
      field = "";
    } else if (ch === "\n") {
      row.push(field);
      rows.push(row);
      row = [];
      field = "";
    } else if (ch !== "\r") {
      field += ch;
    }
  }
  if (field.length > 0 || row.length > 0) {
    row.push(field);
    rows.push(row);
  }
  if (rows.length < 2) return [];
  const header = rows[0].map((h) => h.trim());
  return rows
    .slice(1)
    .filter((r) => r.some((cell) => cell.trim() !== ""))
    .map((r) => {
      const obj: Record<string, string> = {};
      header.forEach((h, idx) => {
        obj[h] = (r[idx] ?? "").trim();
      });
      return obj;
    });
}

function coerceValue(v: string): string | number | boolean | null {
  if (v === "" || v === "NA" || v === "NaN") return null;
  if (v === "True" || v === "true") return true;
  if (v === "False" || v === "false") return false;
  const num = Number(v);
  if (!Number.isNaN(num) && v.trim() !== "") return num;
  return v;
}

function readCsvTyped(filePath: string): Record<string, string | number | boolean | null>[] {
  if (!fs.existsSync(filePath)) return [];
  return parseCsv(fs.readFileSync(filePath, "utf-8")).map((row) => {
    const out: Record<string, string | number | boolean | null> = {};
    for (const [k, v] of Object.entries(row)) {
      out[k] = coerceValue(v);
    }
    return out;
  });
}

function getGitHead(): string {
  try {
    return execSync("git rev-parse --short HEAD", { cwd: REPO_ROOT, encoding: "utf-8" }).trim();
  } catch {
    return "unknown";
  }
}

function findPdflatex(): string | null {
  const tinyBin = path.join(PUB_DIR, "tools", "TinyTeX", "bin");
  if (fs.existsSync(tinyBin)) {
    for (const entry of fs.readdirSync(tinyBin)) {
      const candidate = path.join(tinyBin, entry, "pdflatex");
      if (fs.existsSync(candidate)) return candidate;
    }
  }
  return null;
}

function parseBibtexByKey(bibText: string): Record<string, string> {
  const map: Record<string, string> = {};
  const entries = bibText.split(/(?=@[a-zA-Z]+\s*\{)/g);
  for (const entry of entries) {
    const m = entry.match(/^@[a-zA-Z]+\s*\{\s*([^,\s]+)\s*,/);
    if (m) {
      map[m[1]] = entry.trim();
    }
  }
  return map;
}

function parseReadinessMarkdown(md: string) {
  const overallMatch = md.match(/\*\*Overall:\s*(GREEN|AMBER|RED)\.\*\*\s*([^\n]+)/i);
  const overallReadiness = (overallMatch?.[1]?.toUpperCase() ?? "AMBER") as "GREEN" | "AMBER" | "RED";
  const overallSummary = overallMatch?.[2]?.trim() ?? "";

  const articleMatch = md.match(/## Article type\s*\n\*\*([^*]+)\*\*\s*([^\n]+)/);
  const articleType = articleMatch ? `${articleMatch[1]} ${articleMatch[2]}`.trim() : "Research Article";

  const checklist: Array<{ requirement: string; state: "GREEN" | "AMBER" | "RED"; action: string }> = [];
  for (const line of md.split("\n")) {
    const m = line.match(/^\|\s*([^|]+)\|\s*(GREEN|AMBER|RED)\s*\|\s*([^|]+)\|/);
    if (m) {
      checklist.push({
        requirement: m[1].trim(),
        state: m[2].trim() as "GREEN" | "AMBER" | "RED",
        action: m[3].trim(),
      });
    }
  }

  const reviewerRisks: Array<{ title: string; mitigation: string }> = [];
  const riskSection = md.split("## Risks a reviewer will raise")[1] ?? "";
  for (const line of riskSection.split("\n")) {
    const m = line.match(/^\d+\.\s*\*([^*]+)\*\s*(.+)$/);
    if (m) {
      reviewerRisks.push({ title: m[1].trim(), mitigation: m[2].trim() });
    }
  }

  return { overallReadiness, overallSummary, articleType, checklist, reviewerRisks };
}

function parseEvidenceGaps(md: string) {
  const gaps: Array<{
    id: number;
    category: "blocking_scope" | "blocking_wider" | "withdrawn_defect";
    title: string;
    detail: string;
  }> = [];
  let category: "blocking_scope" | "blocking_wider" | "withdrawn_defect" = "blocking_scope";
  for (const line of md.split("\n")) {
    if (line.includes("## Blocking for the chosen scope")) category = "blocking_scope";
    else if (line.includes("## Blocking only for a wider scope")) category = "blocking_wider";
    else if (line.includes("## Known defects")) category = "withdrawn_defect";

    const m = line.match(/^(\d+)\.\s*(.+)$/);
    if (m) {
      const id = Number(m[1]);
      const rest = m[2].trim();
      const boldMatch = rest.match(/^\*\*([^*]+)\*\*\s*(.*)$/);
      if (boldMatch) {
        gaps.push({
          id,
          category,
          title: boldMatch[1].replace(/\.$/, "").trim(),
          detail: boldMatch[2].trim(),
        });
      } else {
        const colonIdx = rest.indexOf(":");
        gaps.push({
          id,
          category,
          title: colonIdx > 0 && colonIdx < 60 ? rest.slice(0, colonIdx).trim() : `Gap #${id}`,
          detail: colonIdx > 0 && colonIdx < 60 ? rest.slice(colonIdx + 1).trim() : rest,
        });
      }
    }
  }
  return gaps;
}

const ANTI_SLOP_CLICHES = [
  "delve",
  "delves",
  "delving",
  "pivotal",
  "tapestry",
  "testament",
  "groundbreaking",
  "paradigm shift",
  "in recent years",
  "notably,",
  "furthermore,",
  "moreover,",
  "it is worth noting",
  "comprehensive study",
  "shed light on",
  "unprecedented",
  "seamless",
  "leverage",
  "holistic",
  "landscape of",
];

const GENE_SYMBOLS = ["CXCL12", "CXCR4", "C1QA", "C1QB", "C1QC", "FN1", "CD44", "SPP1", "COL1A1", "FAP", "ACTA2", "CD3D", "CD3E"];

function analyzeManuscript(tex: string, journalLimits?: Record<string, unknown>) {
  const lines = tex.split("\n");
  const fixedBlocks: Array<{ name: string; startLine: number; endLine: number }> = [];
  const pendingMarkers: Array<{ line: number; text: string }> = [];
  const antiSlopIssues: Array<{
    category: "cliche" | "hype" | "template" | "unitalicized_gene" | "em_dash_chain";
    severity: "warning" | "error";
    token: string;
    line: number;
    message: string;
  }> = [];

  let openFixed: { name: string; startLine: number } | null = null;
  lines.forEach((line, idx) => {
    const lineNo = idx + 1;
    const startM = line.match(/%%FIXED-START\s+([a-zA-Z0-9_-]+)/);
    if (startM) openFixed = { name: startM[1], startLine: lineNo };
    const endM = line.match(/%%FIXED-END\s+([a-zA-Z0-9_-]+)/);
    if (endM && openFixed) {
      fixedBlocks.push({ name: openFixed.name, startLine: openFixed.startLine, endLine: lineNo });
      openFixed = null;
    }

    const pendingMatches = line.matchAll(/\[PENDING[^\]]*\]/g);
    for (const pm of pendingMatches) {
      pendingMarkers.push({ line: lineNo, text: pm[0] });
    }

    if (!line.trim().startsWith("%")) {
      const lower = line.toLowerCase();
      for (const phrase of ANTI_SLOP_CLICHES) {
        if (lower.includes(phrase)) {
          antiSlopIssues.push({
            category: "cliche",
            severity: "warning",
            token: phrase,
            line: lineNo,
            message: `AI cliché / filler phrase detected: "${phrase}"`,
          });
        }
      }
      for (const gene of GENE_SYMBOLS) {
        const re = new RegExp(`(?<!\\\\textit\\{)\\b${gene}\\b`, "g");
        if (re.test(line) && !line.includes(`\\textit{${gene}}`)) {
          antiSlopIssues.push({
            category: "unitalicized_gene",
            severity: "warning",
            token: gene,
            line: lineNo,
            message: `Human gene symbol "${gene}" should be italicized as \\textit{${gene}}`,
          });
        }
      }
      if ((line.match(/—|--/g) ?? []).length >= 3) {
        antiSlopIssues.push({
          category: "em_dash_chain",
          severity: "warning",
          token: "—",
          line: lineNo,
          message: "Multiple em-dash chains on one line; split into concise sentences.",
        });
      }
    }
  });

  // Extract sections
  const sectionHeaders: Array<{ name: string; startLine: number }> = [];
  lines.forEach((line, idx) => {
    const m = line.match(/\\section\*?\{([^}]+)\}/);
    if (m) sectionHeaders.push({ name: m[1].trim(), startLine: idx + 1 });
  });

  const sections = sectionHeaders.map((sec, idx) => {
    const endLine = idx + 1 < sectionHeaders.length ? sectionHeaders[idx + 1].startLine - 1 : lines.length;
    const bodyLines = lines.slice(sec.startLine, endLine);
    const body = bodyLines.join("\n");
    const plain = body
      .replace(/%.*$/gm, "")
      .replace(/\\[a-zA-Z]+\*?(\[[^\]]*\])?(\{[^}]*\})?/g, " ")
      .replace(/[{}[\]$]/g, " ");
    const words = plain.trim().split(/\s+/).filter(Boolean);
    const citeMatches = [...body.matchAll(/\\cite\{([^}]+)\}/g)].flatMap((m) =>
      m[1].split(",").map((k) => k.trim())
    );
    const figMatches = [...body.matchAll(/Fig[~ ]([0-9A-Za-z-]+)/g)].map((m) => `Fig${m[1]}`);
    const hasFixedBlock = fixedBlocks.some(
      (fb) => fb.startLine >= sec.startLine && fb.startLine <= endLine
    );
    const secPending = pendingMarkers.filter(
      (pm) => pm.line >= sec.startLine && pm.line <= endLine
    ).length;

    const lowerName = sec.name.toLowerCase();
    let maxWords: number | undefined;
    let minWords: number | undefined;
    if (lowerName === "abstract") {
      maxWords = Number(journalLimits?.abstract_max_words ?? 300);
    } else if (lowerName === "author summary") {
      minWords = Number(journalLimits?.author_summary_min_words ?? 150);
      maxWords = Number(journalLimits?.author_summary_max_words ?? 200);
    }

    return {
      id: sec.name.toLowerCase().replace(/[^a-z0-9]+/g, "-"),
      name: sec.name,
      startLine: sec.startLine,
      endLine,
      wordCount: words.length,
      minWords,
      maxWords,
      hasFixedBlock,
      pendingCount: secPending,
      citationKeys: [...new Set(citeMatches)],
      figureRefs: [...new Set(figMatches)],
    };
  });

  const penalty = Math.min(100, antiSlopIssues.length * 8);
  return {
    sections,
    fixedBlocks,
    pendingMarkers,
    antiSlop: {
      passed: antiSlopIssues.length === 0,
      score: Math.max(0, 100 - penalty),
      issues: antiSlopIssues,
    },
  };
}

function scanRuns() {
  const runsDir = path.join(PUB_DIR, "runs");
  if (!fs.existsSync(runsDir)) return [];
  const candidateDirs: Array<{ runId: string; dirPath: string; stageKind: "frame" | "write" }> = [];
  for (const entry of fs.readdirSync(runsDir, { withFileTypes: true })) {
    if (!entry.isDirectory()) continue;
    const full = path.join(runsDir, entry.name);
    if (entry.name === "intelligence" || entry.name === "smoke_test" || !fs.existsSync(path.join(full, "run_manifest.json"))) {
      const subDirs = fs.readdirSync(full, { withFileTypes: true }).filter((s) => s.isDirectory());
      const hasSubManifests = subDirs.some((s) => fs.existsSync(path.join(full, s.name, "run_manifest.json")));
      if (entry.name === "intelligence" || hasSubManifests) {
        for (const sub of subDirs) {
          candidateDirs.push({
            runId: sub.name,
            dirPath: path.join(full, sub.name),
            stageKind: entry.name === "intelligence" ? "frame" : "write",
          });
        }
        continue;
      }
    }
    candidateDirs.push({ runId: entry.name, dirPath: full, stageKind: "write" });
  }

  const results = [];
  for (const { runId, dirPath, stageKind } of candidateDirs) {
    const files: string[] = [];
    const walk = (d: string) => {
      for (const f of fs.readdirSync(d, { withFileTypes: true })) {
        const p = path.join(d, f.name);
        if (f.isDirectory()) walk(p);
        else files.push(p);
      }
    };
    walk(dirPath);

    const manifestPath = path.join(dirPath, "run_manifest.json");
    const manifest = fs.existsSync(manifestPath)
      ? (() => {
          try {
            return JSON.parse(fs.readFileSync(manifestPath, "utf-8"));
          } catch {
            return null;
          }
        })()
      : null;

    const usagePath = files.find((f) => f.endsWith("usage.jsonl"));
    const usageEntries = usagePath
      ? fs
          .readFileSync(usagePath, "utf-8")
          .split("\n")
          .filter((l) => l.trim())
          .map((l) => {
            try {
              return JSON.parse(l);
            } catch {
              return null;
            }
          })
          .filter(Boolean)
      : [];

    const eventsPath = files.find((f) => f.endsWith("events.jsonl"));
    const rawEvents = eventsPath
      ? fs
          .readFileSync(eventsPath, "utf-8")
          .split("\n")
          .filter((l) => l.trim())
          .map((l) => {
            try {
              return JSON.parse(l);
            } catch {
              return null;
            }
          })
          .filter(Boolean)
      : [];

    const totalUsd = usageEntries.reduce((acc, r) => acc + (Number(r.usd) || 0), 0);
    const hasPdf = files.some((f) => f.endsWith(".pdf"));
    const hasTex = files.some((f) => f.endsWith("manuscript.tex") || f.endsWith("manuscript_plos.tex"));
    const hasOverleafZip = files.some((f) => f.endsWith(".zip"));
    const stat = fs.statSync(dirPath);

    const events =
      rawEvents.length > 0
        ? rawEvents.map((ev, idx) => ({
            id: String(ev.id ?? ev.seq ?? `evt_${runId}_${idx}`),
            seq: ev.seq ?? idx + 1,
            timestamp: ev.timestamp ?? ev.started_at ?? stat.mtime.toISOString(),
            started_at: ev.started_at ?? ev.timestamp ?? null,
            runId,
            run_id: runId,
            wave: Number(ev.wave ?? 1),
            stage: String(ev.stage ?? "stage"),
            agent: String(ev.agent ?? ev.stage ?? "Agent"),
            section: ev.section ?? null,
            status: ev.status ?? "completed",
            elapsedMs: ev.elapsedMs ?? ev.elapsed_ms ?? null,
            summary: String(ev.summary ?? ""),
            tool: ev.tool ?? null,
            artifactPath: ev.artifactPath ?? ev.artifact_path ?? null,
            blocker: ev.blocker ?? null,
            usage: ev.usage,
          }))
        : usageEntries.map((u, idx) => ({
            id: `usage_${runId}_${idx}`,
            seq: idx + 1,
            timestamp: u.at ?? stat.mtime.toISOString(),
            started_at: u.at ?? null,
            runId,
            run_id: runId,
            wave: idx + 1,
            stage: String(u.stage ?? "stage"),
            agent: String(u.stage ?? "Agent"),
            section: null,
            status: u.ok ? "completed" : "failed",
            elapsedMs: Math.round((Number(u.seconds) || 0) * 1000),
            summary: u.ok
              ? `Completed ${u.stage} with ${u.model} (${u.input ?? 0} in / ${u.output ?? 0} out tokens)`
              : `Failed in ${u.stage}: ${u.error ?? "unknown error"}`,
            tool: u.model,
            artifactPath: null,
            blocker: u.ok ? null : String(u.error ?? "call failed"),
            usage: {
              inputTokens: Number(u.input) || 0,
              outputTokens: Number(u.output) || 0,
              usd: Number(u.usd) || 0,
            },
          }));

    const inferredStatus =
      manifest?.status ??
      (files.length === 0 ? "empty" : hasPdf || hasTex || rawEvents.length > 0 ? "completed" : "idle");

    results.push({
      runId,
      run_id: runId,
      stageKind,
      path: path.relative(REPO_ROOT, dirPath),
      status: inferredStatus,
      configMode: manifest?.config?.mode ?? manifest?.profile ?? manifest?.mode ?? stageKind,
      backend: manifest?.options?.backend ?? manifest?.backend ?? undefined,
      createdAt: stat.birthtime.toISOString(),
      updatedAt: stat.mtime.toISOString(),
      totalUsd,
      hasPdf,
      hasTex,
      hasOverleafZip,
      artifactCount: files.length,
      events,
      rawEvents,
      usage: usageEntries,
    });
  }
  return results.sort((a, b) => (b.updatedAt ?? "").localeCompare(a.updatedAt ?? ""));
}

function isOfflineUsage(run: { backend?: string; configMode?: string }, entry: any): boolean {
  if (entry?.billed === false) return true;
  const backend = String(run.backend ?? "").toLowerCase();
  const model = String(entry?.model ?? "").toLowerCase();
  return (
    backend === "stub" ||
    backend === "offline" ||
    model.includes("stub") ||
    model.includes("offline")
  );
}

function getAllUsageEntries() {
  const runs = scanRuns();
  const entries = runs.flatMap((r) =>
    r.usage.map((u: any) => ({
      ...u,
      billed: isOfflineUsage(r, u) ? false : u.billed ?? true,
    }))
  );
  const billedEntries = entries.filter((e) => e.billed !== false);
  const simulatedEntries = entries.filter((e) => e.billed === false);
  return {
    totalUsd: billedEntries.reduce((sum, e) => sum + (Number(e.usd) || 0), 0),
    simulatedUsd: simulatedEntries.reduce((sum, e) => sum + (Number(e.usd) || 0), 0),
    totalInputTokens: entries.reduce((sum, e) => sum + (Number(e.input) || 0), 0),
    totalOutputTokens: entries.reduce((sum, e) => sum + (Number(e.output) || 0), 0),
    entries,
  };
}

function readJsonBody(req: IncomingMessage): Promise<Record<string, unknown>> {
  return new Promise((resolve) => {
    let data = "";
    req.on("data", (chunk) => (data += chunk));
    req.on("end", () => {
      try {
        resolve(data ? JSON.parse(data) : {});
      } catch {
        resolve({});
      }
    });
  });
}

function sendJson(res: ServerResponse, status: number, payload: unknown) {
  res.statusCode = status;
  res.setHeader("Content-Type", "application/json; charset=utf-8");
  res.setHeader("Cache-Control", "no-store");
  res.end(JSON.stringify(payload));
}

function getMimeType(filePath: string): string {
  const ext = path.extname(filePath).toLowerCase();
  const map: Record<string, string> = {
    ".png": "image/png",
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".svg": "image/svg+xml",
    ".pdf": "application/pdf",
    ".json": "application/json",
    ".csv": "text/csv",
    ".md": "text/markdown",
    ".tex": "application/x-tex",
    ".bib": "text/plain",
    ".yaml": "text/yaml",
    ".yml": "text/yaml",
    ".py": "text/x-python",
    ".txt": "text/plain",
  };
  return map[ext] ?? "application/octet-stream";
}

function readClaimArtifactMap(): Record<string, string[]> {
  const manifestPath = path.join(PUB_DIR, "evidence", "experiment_manifest.json");
  if (!fs.existsSync(manifestPath)) return {};
  try {
    const manifest = JSON.parse(fs.readFileSync(manifestPath, "utf-8"));
    const out: Record<string, string[]> = {};
    for (const [artifactPath, info] of Object.entries<any>(manifest.artifacts ?? {})) {
      out[artifactPath] = info.claims ?? [];
    }
    return out;
  } catch {
    return {};
  }
}

let fastApiHealthCache: { baseUrl: string; alive: boolean; expiresAt: number } | null = null;

async function checkFastApiAlive(baseUrl: string): Promise<boolean> {
  const now = Date.now();
  if (fastApiHealthCache && fastApiHealthCache.baseUrl === baseUrl && fastApiHealthCache.expiresAt > now) {
    return fastApiHealthCache.alive;
  }
  try {
    const ctrl = new AbortController();
    const t = setTimeout(() => ctrl.abort(), 1200);
    const resp = await fetch(`${baseUrl}/api/health`, { signal: ctrl.signal });
    clearTimeout(t);
    const alive = resp.ok;
    fastApiHealthCache = { baseUrl, alive, expiresAt: Date.now() + (alive ? 2000 : 500) };
    return alive;
  } catch {
    fastApiHealthCache = { baseUrl, alive: false, expiresAt: Date.now() + 500 };
    return false;
  }
}

function shouldProxyToFastApi(pathname: string): boolean {
  return (
    pathname === "/api/health" ||
    pathname === "/api/workspace/select" ||
    pathname === "/api/preflight" ||
    pathname === "/api/programme" ||
    pathname.startsWith("/api/programme/") ||
    pathname === "/api/runs" ||
    pathname.startsWith("/api/runs/") ||
    pathname === "/api/manuscript" ||
    pathname.startsWith("/api/manuscript/")
  );
}

export function createRepoBridgeMiddleware() {
  const fastApiUrl = process.env.VITE_API_BASE_URL || "http://127.0.0.1:8000";

  return async (req: IncomingMessage, res: ServerResponse, next: () => void) => {
    const urlStr = req.url ?? "/";
    if (!urlStr.startsWith("/api/")) {
      next();
      return;
    }

    const parsedUrl = new URL(urlStr, "http://localhost");
    const pathname = parsedUrl.pathname;

    // Proxy only agreed FastAPI routes when FastAPI is live; keep repository reads on local bridge.
    if (shouldProxyToFastApi(pathname) && (await checkFastApiAlive(fastApiUrl))) {
      const ctrl = new AbortController();
      const onResClose = () => {
        if (!res.writableEnded) {
          ctrl.abort();
        }
      };
      res.on("close", onResClose);

      try {
        const target = `${fastApiUrl}${urlStr}`;
        const hasBody = Boolean(req.method && !["GET", "HEAD"].includes(req.method));
        const rawBody = hasBody ? await readJsonBody(req) : undefined;

        const headers: Record<string, string> = {
          Accept: String(req.headers.accept ?? "*/*"),
        };
        if (hasBody) {
          headers["Content-Type"] = String(req.headers["content-type"] ?? "application/json");
        }
        const lastEventId = req.headers["last-event-id"];
        if (typeof lastEventId === "string" && lastEventId.length > 0) {
          headers["Last-Event-ID"] = lastEventId;
        }

        const upstream = await fetch(target, {
          method: req.method,
          headers,
          body: rawBody ? JSON.stringify(rawBody) : undefined,
          signal: ctrl.signal,
        });

        if (pathname === "/api/programme" && req.method === "GET" && upstream.status === 404) {
          res.off("close", onResClose);
          // FastAPI has not exposed /api/programme yet; fall through to read-only local handler.
        } else {
          res.statusCode = upstream.status;
          const contentType = upstream.headers.get("content-type") ?? "";
          const isSse = contentType.includes("text/event-stream");

          upstream.headers.forEach((v, k) => {
            const lower = k.toLowerCase();
            if (lower === "transfer-encoding" || lower === "content-length") return;
            res.setHeader(k, v);
          });

          if (isSse) {
            res.setHeader("Cache-Control", "no-cache, no-transform");
            res.setHeader("Connection", "keep-alive");
            res.setHeader("X-Accel-Buffering", "no");
            res.flushHeaders?.();
          }

          if (upstream.body) {
            const nodeStream = Readable.fromWeb(upstream.body as any);
            const cleanup = () => {
              res.off("close", onResClose);
            };
            res.once("close", () => {
              if (!res.writableEnded) {
                ctrl.abort();
                nodeStream.destroy();
              }
            });
            res.once("finish", cleanup);
            nodeStream.on("end", cleanup);
            nodeStream.on("error", () => {
              cleanup();
              if (!res.writableEnded) res.end();
            });
            nodeStream.pipe(res);
            return;
          }

          res.off("close", onResClose);
          res.end();
          return;
        }
      } catch {
        res.off("close", onResClose);
        if (ctrl.signal.aborted) {
          if (!res.writableEnded) res.end();
          return;
        }
        // Fall through to local repo bridge if FastAPI dropped mid-flight
      }
    }

    try {
      // GET /api/health
      if (pathname === "/api/health" && req.method === "GET") {
        return sendJson(res, 200, {
          status: "ok",
          mode: "repo-bridge",
          repoRoot: REPO_ROOT,
          gitHead: getGitHead(),
          activeProject: path.basename(REPO_ROOT),
          fastApiUrl,
          capabilities: {
            sse: false,
            compileTex: Boolean(findPdflatex()),
            runControl: false,
            multiProject: false,
          },
        });
      }

      // GET /api/workspace
      if (pathname === "/api/workspace" && req.method === "GET") {
        const mmPath = path.join(PUB_DIR, "evidence", "project_mind_map.json");
        const journalPath = path.join(PUB_DIR, "config", "journals", "plos_comp_biol.yaml");
        const readinessPath = path.join(PUB_DIR, "reviews", "plos_editorial_readiness.md");
        const gapsPath = path.join(PUB_DIR, "audit", "evidence_gaps.md");
        const expPath = path.join(PUB_DIR, "audit", "experiment_status.csv");
        const claimsPath = path.join(PUB_DIR, "evidence", "claims_evidence_matrix.csv");

        const mm = fs.existsSync(mmPath) ? JSON.parse(fs.readFileSync(mmPath, "utf-8")) : {};
        const journal = fs.existsSync(journalPath) ? YAML.parse(fs.readFileSync(journalPath, "utf-8")) : {};
        const readiness = fs.existsSync(readinessPath)
          ? parseReadinessMarkdown(fs.readFileSync(readinessPath, "utf-8"))
          : { overallReadiness: "AMBER" as const, checklist: [] };
        const gaps = fs.existsSync(gapsPath) ? parseEvidenceGaps(fs.readFileSync(gapsPath, "utf-8")) : [];
        const exps = fs.existsSync(expPath) ? parseCsv(fs.readFileSync(expPath, "utf-8")) : [];
        const claims = fs.existsSync(claimsPath) ? parseCsv(fs.readFileSync(claimsPath, "utf-8")) : [];
        const runs = scanRuns();

        return sendJson(res, 200, {
          projectName: path.basename(REPO_ROOT),
          projectTitle: mm.project_title ?? "Scientific Manuscript Studio",
          repoRoot: REPO_ROOT,
          gitHead: getGitHead(),
          coreGoal: mm.core_research_goal ?? "",
          journal,
          stats: {
            ...(mm.stats ?? {}),
            n_experiments: exps.length,
            n_runs: runs.length,
          },
          readinessSummary: {
            overall: readiness.overallReadiness,
            green: readiness.checklist.filter((c) => c.state === "GREEN").length,
            amber: readiness.checklist.filter((c) => c.state === "AMBER").length,
            red: readiness.checklist.filter((c) => c.state === "RED").length,
            blockingGaps: gaps.filter((g) => g.category === "blocking_scope").length,
            pendingApprovals: claims.filter((c) => c.manuscript_use !== "exclude" && c.author_approval === "PENDING").length,
          },
          workstreams: mm.workstreams ?? [],
          narrativeArc: mm.narrative_arc ?? [],
        });
      }

      // GET /api/files?dir=...
      if (pathname === "/api/files" && req.method === "GET") {
        const relDir = parsedUrl.searchParams.get("dir") ?? "";
        const target = relDir ? resolveSafe(relDir) : REPO_ROOT;
        if (!target || !fs.existsSync(target) || !fs.statSync(target).isDirectory()) {
          return sendJson(res, 404, { error: "Directory not found" });
        }
        const claimMap = readClaimArtifactMap();
        const ignored = new Set([".git", "node_modules", ".venv", "__pycache__", ".pytest_cache", "TinyTeX", "Papers"]);
        const entries = fs
          .readdirSync(target, { withFileTypes: true })
          .filter((e) => !ignored.has(e.name) && !(e.name === ".env"))
          .map((e) => {
            const full = path.join(target, e.name);
            const rel = path.relative(REPO_ROOT, full);
            const st = fs.statSync(full);
            return {
              name: e.name,
              path: rel,
              kind: e.isDirectory() ? "directory" : "file",
              size: st.size,
              mtime: st.mtime.toISOString(),
              extension: e.isFile() ? path.extname(e.name).toLowerCase() : undefined,
              linkedClaims: claimMap[rel] ?? [],
            };
          })
          .sort((a, b) => {
            if (a.kind !== b.kind) return a.kind === "directory" ? -1 : 1;
            return a.name.localeCompare(b.name);
          });
        return sendJson(res, 200, { dir: relDir, entries });
      }

      // GET /api/files/content?path=...
      if (pathname === "/api/files/content" && req.method === "GET") {
        const relPath = parsedUrl.searchParams.get("path") ?? "";
        const target = resolveSafe(relPath);
        if (!target || !fs.existsSync(target) || !fs.statSync(target).isFile()) {
          return sendJson(res, 404, { error: "File not found or restricted" });
        }
        const st = fs.statSync(target);
        const mimeType = getMimeType(target);
        const ext = path.extname(target).toLowerCase();
        const claimMap = readClaimArtifactMap();
        const rel = path.relative(REPO_ROOT, target);

        if ([".png", ".jpg", ".jpeg", ".svg"].includes(ext)) {
          return sendJson(res, 200, {
            path: rel,
            name: path.basename(target),
            kind: "image",
            mimeType,
            size: st.size,
            assetUrl: `/api/assets?path=${encodeURIComponent(rel)}`,
            linkedClaims: claimMap[rel] ?? [],
          });
        }
        if (ext === ".pdf") {
          return sendJson(res, 200, {
            path: rel,
            name: path.basename(target),
            kind: "pdf",
            mimeType,
            size: st.size,
            assetUrl: `/api/assets?path=${encodeURIComponent(rel)}`,
            linkedClaims: claimMap[rel] ?? [],
          });
        }

        const rawBuf = fs.readFileSync(target);
        const hash = crypto.createHash("sha256").update(rawBuf).digest("hex");
        const maxChars = 120_000;
        const text = rawBuf.toString("utf-8");
        return sendJson(res, 200, {
          path: rel,
          name: path.basename(target),
          kind: "text",
          mimeType,
          size: st.size,
          sha256: hash,
          content: text.length > maxChars ? `${text.slice(0, maxChars)}\n\n... [truncated at 120 KB]` : text,
          linkedClaims: claimMap[rel] ?? [],
        });
      }

      // GET /api/assets?path=...
      if (pathname === "/api/assets" && req.method === "GET") {
        const relPath = parsedUrl.searchParams.get("path") ?? "";
        const target = resolveSafe(relPath);
        if (!target || !fs.existsSync(target) || !fs.statSync(target).isFile()) {
          res.statusCode = 404;
          res.end("Not found");
          return;
        }
        res.statusCode = 200;
        res.setHeader("Content-Type", getMimeType(target));
        fs.createReadStream(target).pipe(res);
        return;
      }

      // GET /api/mind-map
      if (pathname === "/api/mind-map" && req.method === "GET") {
        const mmPath = path.join(PUB_DIR, "evidence", "project_mind_map.json");
        if (!fs.existsSync(mmPath)) return sendJson(res, 404, { error: "project_mind_map.json not found" });
        return sendJson(res, 200, JSON.parse(fs.readFileSync(mmPath, "utf-8")));
      }

      // GET /api/claims
      if (pathname === "/api/claims" && req.method === "GET") {
        const claimsPath = path.join(PUB_DIR, "evidence", "claims_evidence_matrix.csv");
        const claims = fs.existsSync(claimsPath) ? parseCsv(fs.readFileSync(claimsPath, "utf-8")) : [];
        return sendJson(res, 200, { claims });
      }

      // GET /api/experiments
      if (pathname === "/api/experiments" && req.method === "GET") {
        const expPath = path.join(PUB_DIR, "audit", "experiment_status.csv");
        const experiments = fs.existsSync(expPath) ? parseCsv(fs.readFileSync(expPath, "utf-8")) : [];
        return sendJson(res, 200, {
          experiments,
          datasets: [
            { id: "breast-decomposition", label: "Breast Xenium Decomposition (C, M, E, Q across Nulls)", claimIds: ["C03", "C04"] },
            { id: "pdac-headline", label: "PDAC CosMx Tumour-Level Headline (13 Tumours × 5 Annotations)", claimIds: ["C08", "C09"] },
            { id: "pdac-calibration", label: "PDAC v3 Semi-Synthetic Power vs Gradient FPR Calibration", claimIds: ["C11"] },
            { id: "decoy-audit", label: "Breast 6-Class Decoy Audit Before & After Conditioning", claimIds: ["C06"] },
            { id: "spillover-rate", label: "Macrophage–Fibroblast Segmentation Spillover by Distance", claimIds: ["C12"] },
            { id: "neighbour-ablation", label: "Same-Type vs Cross-Type Held-Out R² Ablation", claimIds: ["C13"] },
          ],
        });
      }

      // GET /api/experiments/data/:datasetId
      if (pathname.startsWith("/api/experiments/data/") && req.method === "GET") {
        const datasetId = pathname.replace("/api/experiments/data/", "");
        const datasetMap: Record<string, { file: string; title: string; description: string }> = {
          "breast-decomposition": {
            file: "experiments/matched_ccc_baseline/outputs/main_6nn_all_nulls.csv",
            title: "Breast Xenium Matched Dyadic Decomposition",
            description: "64 sender-receiver-ligand-receptor axes evaluated under global, within-type, and 100 µm tile-block nulls.",
          },
          "pdac-headline": {
            file: "results/pdac/phaseD/tumour_level_headline_summary.csv",
            title: "PDAC Tumour-Level Headline Summary (13 Tumours)",
            description: "Tumour-level BH significance counts and Wilcoxon p-values for E, M, and Q across 5 T-cell annotations.",
          },
          "pdac-calibration": {
            file: "results/pdac/v3_phase2/calibration_table.csv",
            title: "PDAC Semi-Synthetic Power & Gradient FPR Calibration",
            description: "100 simulations × 500 permutations across planted proximity effects and 200 µm expression gradients.",
          },
          "decoy-audit": {
            file: "experiments/matched_ccc_baseline/outputs/aaai_decoy_audit_summary.csv",
            title: "Six-Class Decoy Audit Pass Rates (30 Replicates/Class)",
            description: "Unadjusted vs conditioned association acceptance rates across planted ligand effects and confounding decoys.",
          },
          "spillover-rate": {
            file: "model_dev/results/v2_phase1/b_spillover_rate.csv",
            title: "Macrophage Fibroblast-Marker Segmentation Spillover",
            description: "Tumour-bootstrap spillover rate estimates and 95% CIs across touching vs near bins.",
          },
          "neighbour-ablation": {
            file: "model_dev/results/v2_phase2/phase2_quantities.csv",
            title: "Neighbour Feature Ablation (Tumour-Grouped CV R²)",
            description: "Held-out R² for macrophage C1Q and tumour programmes comparing all, same-type, and cross-type neighbour features.",
          },
        };
        const spec = datasetMap[datasetId];
        if (!spec) return sendJson(res, 404, { error: `Unknown dataset: ${datasetId}` });
        const full = path.join(REPO_ROOT, spec.file);
        return sendJson(res, 200, {
          datasetId,
          title: spec.title,
          sourceFile: spec.file,
          description: spec.description,
          rows: readCsvTyped(full),
        });
      }

      // GET /api/figures
      if (pathname === "/api/figures" && req.method === "GET") {
        const figPath = path.join(PUB_DIR, "evidence", "figure_manifest.csv");
        const figs = fs.existsSync(figPath) ? parseCsv(fs.readFileSync(figPath, "utf-8")) : [];
        return sendJson(res, 200, {
          figures: figs.map((f) => ({
            ...f,
            assetUrl: `/api/assets?path=${encodeURIComponent(f.original_path)}`,
          })),
        });
      }

      // GET /api/literature
      if (pathname === "/api/literature" && req.method === "GET") {
        const regPath = path.join(PUB_DIR, "evidence", "reference_registry.csv");
        const detailsPath = path.join(PUB_DIR, "literature", "reference_details.json");
        const bibPath = path.join(PUB_DIR, "literature", "verified_references.bib");
        const registry = fs.existsSync(regPath) ? parseCsv(fs.readFileSync(regPath, "utf-8")) : [];
        const details = fs.existsSync(detailsPath) ? JSON.parse(fs.readFileSync(detailsPath, "utf-8")) : {};
        const bibMap = fs.existsSync(bibPath) ? parseBibtexByKey(fs.readFileSync(bibPath, "utf-8")) : {};

        const references = registry.map((r) => ({
          ...r,
          abstract: details[r.key]?.abstract ?? "",
          bibtex: bibMap[r.key] ?? "",
        }));
        return sendJson(res, 200, { references });
      }

      // GET /api/validation
      if (pathname === "/api/validation" && req.method === "GET") {
        const readinessPath = path.join(PUB_DIR, "reviews", "plos_editorial_readiness.md");
        const gapsPath = path.join(PUB_DIR, "audit", "evidence_gaps.md");
        const claimsPath = path.join(PUB_DIR, "evidence", "claims_evidence_matrix.csv");
        const reviewsDir = path.join(PUB_DIR, "reviews");

        const readiness = fs.existsSync(readinessPath)
          ? parseReadinessMarkdown(fs.readFileSync(readinessPath, "utf-8"))
          : { overallReadiness: "AMBER" as const, overallSummary: "", articleType: "Research Article", checklist: [], reviewerRisks: [] };
        const evidenceGaps = fs.existsSync(gapsPath) ? parseEvidenceGaps(fs.readFileSync(gapsPath, "utf-8")) : [];
        const claims = fs.existsSync(claimsPath) ? parseCsv(fs.readFileSync(claimsPath, "utf-8")) : [];

        const critiques = fs.existsSync(reviewsDir)
          ? fs
              .readdirSync(reviewsDir)
              .filter((f) => f.endsWith(".md"))
              .map((f) => {
                const full = path.join(reviewsDir, f);
                const content = fs.readFileSync(full, "utf-8");
                const firstHeading = content.match(/^#\s+(.+)$/m)?.[1] ?? f.replace(".md", "");
                const plain = content.replace(/^#.*$/gm, "").trim();
                return {
                  id: f.replace(".md", ""),
                  title: firstHeading,
                  path: path.relative(REPO_ROOT, full),
                  content,
                  excerpt: plain.slice(0, 260),
                };
              })
          : [];

        return sendJson(res, 200, {
          ...readiness,
          evidenceGaps,
          critiques,
          claimsSummary: {
            total: claims.length,
            verified: claims.filter((c) => c.verification_status === "VERIFIED").length,
            preliminary: claims.filter((c) => c.verification_status === "PRELIMINARY").length,
            notReproducible: claims.filter((c) => c.verification_status === "NOT_REPRODUCIBLE").length,
            approved: claims.filter((c) => c.author_approval === "APPROVED").length,
            pending: claims.filter((c) => c.manuscript_use !== "exclude" && c.author_approval === "PENDING").length,
            main: claims.filter((c) => c.manuscript_use === "main").length,
            supplement: claims.filter((c) => c.manuscript_use === "supplement").length,
            excluded: claims.filter((c) => c.manuscript_use === "exclude").length,
          },
          approvalCommand:
            'cd publication/scripts && ../.venv/bin/python validate_evidence.py --approve C01 C02 C03 C04 C05 C06 C07 C08 C09 C10 C11 C12 C13 C14 --by "A. Author"',
        });
      }

      // GET /api/models
      if (pathname === "/api/models" && req.method === "GET") {
        const pricesPath = path.join(PUB_DIR, "config", "prices.yaml");
        const manuscriptPath = path.join(PUB_DIR, "config", "manuscript.yaml");
        const devPath = path.join(PUB_DIR, "config", "development.yaml");
        const envPath = path.join(PUB_DIR, ".env");

        const rawPrices = fs.existsSync(pricesPath) ? YAML.parse(fs.readFileSync(pricesPath, "utf-8")) : {};
        const prices = Object.entries<any>(rawPrices ?? {}).map(([model, info]) => ({
          model,
          provider: model.startsWith("gemini") ? "gemini" : model.startsWith("gpt") || model.startsWith("o") ? "openai" : "local",
          family: model.includes("flash-lite")
            ? "Flash-Lite"
            : model.includes("flash")
            ? "Flash"
            : model.includes("preview")
            ? "Preview (Avoid for Reproducible)"
            : "Gemini 4 Flagship",
          inputPer1M: Number(info?.input ?? 0),
          outputPer1M: Number(info?.output ?? 0),
        }));

        // Strictly boolean credential check — NEVER read or transmit key values
        const envFilePresent = fs.existsSync(envPath);
        let geminiConfigured = Boolean(process.env.GEMINI_API_KEY || process.env.GOOGLE_API_KEY);
        let openaiConfigured = Boolean(process.env.OPENAI_API_KEY);
        if (envFilePresent) {
          const envLines = fs.readFileSync(envPath, "utf-8").split("\n");
          for (const line of envLines) {
            const trimmed = line.trim();
            if (trimmed.startsWith("#") || !trimmed.includes("=")) continue;
            const [k, ...rest] = trimmed.split("=");
            const val = rest.join("=").trim();
            if ((k === "GEMINI_API_KEY" || k === "GOOGLE_API_KEY") && val.length > 4 && !val.includes("your_")) {
              geminiConfigured = true;
            }
            if (k === "OPENAI_API_KEY" && val.length > 4 && !val.includes("your_")) {
              openaiConfigured = true;
            }
          }
        }

        return sendJson(res, 200, {
          prices,
          profiles: {
            manuscript: fs.existsSync(manuscriptPath) ? YAML.parse(fs.readFileSync(manuscriptPath, "utf-8")) : {},
            development: fs.existsSync(devPath) ? YAML.parse(fs.readFileSync(devPath, "utf-8")) : {},
          },
          credentials: {
            envFilePresent,
            geminiConfigured,
            openaiConfigured,
            vertexBlocked: Boolean(process.env.VERTEX_AI_PROJECT),
            note: "API keys are never entered, logged, or stored in the browser. Manage credentials strictly inside publication/.env using a local editor.",
          },
          usage: getAllUsageEntries(),
        });
      }

      // GET /api/manuscript
      if (pathname === "/api/manuscript" && req.method === "GET") {
        const journalPath = path.join(PUB_DIR, "config", "journals", "plos_comp_biol.yaml");
        const journal = fs.existsSync(journalPath) ? YAML.parse(fs.readFileSync(journalPath, "utf-8")) : {};
        const templatePath = path.join(PUB_DIR, "templates", "plos", "template.tex");
        const useTemplate = parsedUrl.searchParams.get("source") === "template";
        const isDraftModified = !useTemplate && fs.existsSync(DRAFT_PATH);
        const sourceFile = isDraftModified ? DRAFT_PATH : templatePath;
        const content = fs.existsSync(sourceFile) ? fs.readFileSync(sourceFile, "utf-8") : "";
        const analysis = analyzeManuscript(content, journal?.limits);
        const compiledPdf = path.join(LATEX_BUILD_DIR, "manuscript.pdf");
        const pdfAvailable = fs.existsSync(compiledPdf);

        const revisions = [
          {
            id: "template",
            label: "PLOS v3.8 Template Baseline",
            timestamp: fs.existsSync(templatePath) ? fs.statSync(templatePath).mtime.toISOString() : "",
            source: "publication/templates/plos/template.tex",
          },
        ];
        if (fs.existsSync(DRAFT_PATH)) {
          revisions.unshift({
            id: "draft",
            label: "Working Studio Draft",
            timestamp: fs.statSync(DRAFT_PATH).mtime.toISOString(),
            source: "publication/frontend/.cache/manuscript_draft.tex",
          });
        }

        return sendJson(res, 200, {
          sourcePath: path.relative(REPO_ROOT, sourceFile),
          runId: null,
          isDraftModified,
          content,
          ...analysis,
          pdfAvailable,
          pdfUrl: pdfAvailable ? `/api/manuscript/pdf?t=${fs.statSync(compiledPdf).mtimeMs}` : null,
          revisions,
        });
      }

      // PUT /api/manuscript/draft
      if (pathname === "/api/manuscript/draft" && req.method === "PUT") {
        const body = await readJsonBody(req);
        const content = String(body.content ?? "");
        const journalPath = path.join(PUB_DIR, "config", "journals", "plos_comp_biol.yaml");
        const journal = fs.existsSync(journalPath) ? YAML.parse(fs.readFileSync(journalPath, "utf-8")) : {};
        fs.mkdirSync(CACHE_DIR, { recursive: true });
        fs.writeFileSync(DRAFT_PATH, content, "utf-8");
        const analysis = analyzeManuscript(content, journal?.limits);
        return sendJson(res, 200, { ok: true, ...analysis });
      }

      // POST /api/manuscript/compile
      if (pathname === "/api/manuscript/compile" && req.method === "POST") {
        const body = await readJsonBody(req);
        const content = String(body.content ?? "");
        const pdflatex = findPdflatex();
        if (!pdflatex) {
          return sendJson(res, 503, {
            ok: false,
            error: "Local TinyTeX pdflatex binary not found in publication/tools/TinyTeX/bin/.",
          });
        }
        fs.mkdirSync(LATEX_BUILD_DIR, { recursive: true });
        const texFile = path.join(LATEX_BUILD_DIR, "manuscript.tex");
        fs.writeFileSync(texFile, content, "utf-8");

        // Copy plos2025.bst and verified_references.bib so citations compile cleanly
        const bstSrc = path.join(PUB_DIR, "templates", "plos", "plos2025.bst");
        const bibSrc = path.join(PUB_DIR, "literature", "verified_references.bib");
        if (fs.existsSync(bstSrc)) fs.copyFileSync(bstSrc, path.join(LATEX_BUILD_DIR, "plos2025.bst"));
        if (fs.existsSync(bibSrc)) fs.copyFileSync(bibSrc, path.join(LATEX_BUILD_DIR, "references.bib"));

        const t0 = Date.now();
        let stdout = "";
        let ok = false;
        try {
          const r = await execFileAsync(
            pdflatex,
            ["-no-shell-escape", "-interaction=nonstopmode", "-halt-on-error", "manuscript.tex"],
            { cwd: LATEX_BUILD_DIR, timeout: 60_000 }
          );
          stdout = `${r.stdout}\n${r.stderr}`;
          ok = fs.existsSync(path.join(LATEX_BUILD_DIR, "manuscript.pdf"));
        } catch (err: any) {
          stdout = `${err.stdout ?? ""}\n${err.stderr ?? err.message ?? ""}`;
          ok = fs.existsSync(path.join(LATEX_BUILD_DIR, "manuscript.pdf"));
        }

        const errors = stdout
          .split("\n")
          .filter((l) => l.startsWith("!") || l.includes("Fatal error"))
          .slice(0, 20);
        const warnings = stdout
          .split("\n")
          .filter((l) => l.includes("LaTeX Warning") || l.includes("Overfull"))
          .slice(0, 20);

        return sendJson(res, 200, {
          ok,
          pdfUrl: ok ? `/api/manuscript/pdf?t=${Date.now()}` : null,
          compiledAt: new Date().toISOString(),
          durationMs: Date.now() - t0,
          errors,
          warnings,
          log: stdout.slice(-12000),
        });
      }

      // GET /api/manuscript/pdf
      if (pathname === "/api/manuscript/pdf" && req.method === "GET") {
        const pdfPath = path.join(LATEX_BUILD_DIR, "manuscript.pdf");
        if (!fs.existsSync(pdfPath)) {
          res.statusCode = 404;
          res.end("No compiled PDF yet. Click Compile PDF in Manuscript Studio.");
          return;
        }
        res.statusCode = 200;
        res.setHeader("Content-Type", "application/pdf");
        res.setHeader("Cache-Control", "no-store");
        fs.createReadStream(pdfPath).pipe(res);
        return;
      }

      // GET /api/programme (read-only fallback when FastAPI is offline)
      if (pathname === "/api/programme" && req.method === "GET") {
        const intelDir = path.join(PUB_DIR, "runs", "intelligence");
        const programmeRuns = [];
        if (fs.existsSync(intelDir)) {
          for (const sub of fs.readdirSync(intelDir, { withFileTypes: true })) {
            if (!sub.isDirectory()) continue;
            const dirPath = path.join(intelDir, sub.name);
            const readJsonSafe = (name: string) => {
              const p = path.join(dirPath, name);
              if (!fs.existsSync(p)) return null;
              try {
                return JSON.parse(fs.readFileSync(p, "utf-8"));
              } catch {
                return null;
              }
            };
            const manifest = readJsonSafe("run_manifest.json");
            const outcome = readJsonSafe("outcome.json");
            const st = fs.statSync(dirPath);
            programmeRuns.push({
              run_id: manifest?.run_id ?? sub.name,
              name: manifest?.name ?? null,
              goal: manifest?.goal ?? null,
              phase: manifest?.phase ?? null,
              continues: manifest?.continues ?? null,
              status: manifest?.status ?? "unknown",
              outcome: outcome ?? null,
              lessons: Array.isArray(outcome?.lessons) ? outcome.lessons : [],
              _sort: manifest?.started ?? st.birthtime.toISOString(),
            });
          }
        }
        programmeRuns.sort((a, b) => String(a._sort).localeCompare(String(b._sort)));
        return sendJson(res, 200, {
          runs: programmeRuns.map(({ _sort, ...rest }) => rest),
          satisfied: { experiments: null },
        });
      }

      // GET /api/runs
      if (pathname === "/api/runs" && req.method === "GET") {
        return sendJson(res, 200, { runs: scanRuns() });
      }

      // GET /api/runs/:runId/dialogue (read-only fallback when FastAPI is offline)
      if (pathname.startsWith("/api/runs/") && pathname.endsWith("/dialogue") && req.method === "GET") {
        const runId = decodeURIComponent(pathname.slice("/api/runs/".length, -"/dialogue".length));
        const match = scanRuns().find((r) => r.runId === runId);
        if (!match) return sendJson(res, 404, { error: `Run not found: ${runId}` });
        const fullDir = path.join(REPO_ROOT, match.path);
        const dialogueFile = path.join(fullDir, "dialogue.jsonl");
        const messages = fs.existsSync(dialogueFile)
          ? fs
              .readFileSync(dialogueFile, "utf-8")
              .split("\n")
              .filter((l) => l.trim())
              .map((l) => {
                try {
                  return JSON.parse(l);
                } catch {
                  return null;
                }
              })
              .filter(Boolean)
          : [];
        const waiting = match.status === "waiting" || match.status === "waiting_approval";
        return sendJson(res, 200, { messages, waiting, ask: "" });
      }

      // GET /api/runs/:runId/artifact?path=... (read-only fallback when FastAPI is offline)
      if (pathname.startsWith("/api/runs/") && pathname.endsWith("/artifact") && req.method === "GET") {
        const runId = decodeURIComponent(pathname.slice("/api/runs/".length, -"/artifact".length));
        const relArtifact = parsedUrl.searchParams.get("path") ?? "";
        const match = scanRuns().find((r) => r.runId === runId);
        if (!match) return sendJson(res, 404, { error: `Run not found: ${runId}` });
        const fullDir = path.join(REPO_ROOT, match.path);
        const target = resolveSafe(relArtifact, fullDir);
        if (!target || !fs.existsSync(target) || !fs.statSync(target).isFile()) {
          return sendJson(res, 404, { error: `Artifact not found: ${relArtifact}` });
        }
        res.statusCode = 200;
        res.setHeader("Content-Type", getMimeType(target));
        fs.createReadStream(target).pipe(res);
        return;
      }

      // GET /api/runs/:runId
      if (pathname.startsWith("/api/runs/") && !pathname.endsWith("/events") && !pathname.endsWith("/pdf") && req.method === "GET") {
        const runId = decodeURIComponent(pathname.replace("/api/runs/", ""));
        const match = scanRuns().find((r) => r.runId === runId);
        if (!match) return sendJson(res, 404, { error: `Run not found: ${runId}` });
        return sendJson(res, 200, {
          ...match,
          runId: match.runId,
          run_id: match.runId,
          events: match.rawEvents.length > 0 ? match.rawEvents : match.events,
        });
      }

      return sendJson(res, 404, { error: `Endpoint not found: ${pathname}` });
    } catch (err: any) {
      return sendJson(res, 500, { error: err?.message ?? "Internal repo bridge error" });
    }
  };
}
