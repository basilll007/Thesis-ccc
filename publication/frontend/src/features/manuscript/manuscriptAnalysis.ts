import type { AntiSlopIssue, ManuscriptPayload } from "@/types/research";

const phrases = [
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
const genes =
  /\b(CXCL12|CXCR4|C1QA|C1QB|C1QC|FN1|CD44|SPP1|COL1A1|FAP|ACTA2|CD3D|CD3E)\b/g;
const markers = /\[PENDING[^\]]*\]/g;
const fixed = /^%%FIXED-START[ \t]+([\w-]+)[\s\S]*?^%%FIXED-END[ \t]+\1\b/gm;

export function integrity(source: string, baseline: string) {
  const missing: string[] = [];
  for (const block of baseline.matchAll(fixed)) {
    if (!source.includes(block[0])) missing.push(block[1]);
  }
  const remaining: string[] = source.match(markers) ?? [];
  let lost = 0;
  for (const marker of baseline.match(markers) ?? []) {
    const pos = remaining.indexOf(marker);
    if (pos === -1) lost++;
    else remaining.splice(pos, 1);
  }
  if (lost) missing.push(lost + " pending marker" + (lost === 1 ? "" : "s"));
  return missing;
}

// Mirror the bridge locally so typing never saves or compiles a draft.
export function analyze(source: string, original: ManuscriptPayload) {
  const lines = source.split("\n");
  const issues: AntiSlopIssue[] = [];
  const headers = [{ name: "Title & authors", startLine: 1 }];
  lines.forEach((line, i) => {
    if (line.trim().startsWith("%")) return;
    const heading = line.match(/\\section\*?\{([^}]+)\}/);
    if (heading) headers.push({ name: heading[1].trim(), startLine: i + 1 });
    const lower = line.toLowerCase();
    for (const token of phrases)
      if (lower.includes(token)) {
        issues.push({
          line: i + 1,
          category: "cliche",
          severity: "warning",
          token,
          message: "Review filler phrase “" + token + "”.",
        });
      }
    const plain = line.replace(/\\(?:textit|emph)\{[^}]+\}/g, "");
    for (const token of new Set(plain.match(genes) ?? [])) {
      issues.push({
        line: i + 1,
        category: "unitalicized_gene",
        severity: "warning",
        token,
        message: "Italicize gene symbol " + token + ".",
      });
    }
    if ((line.match(/—|--/g) ?? []).length >= 3)
      issues.push({
        line: i + 1,
        category: "em_dash_chain",
        severity: "warning",
        token: "—",
        message: "Split the chain of em dashes.",
      });
  });
  const sections = headers.map(({ name, startLine }, i) => {
    const saved = original.sections.find((s) => s.name === name);
    const endLine = (headers[i + 1]?.startLine ?? lines.length + 1) - 1;
    const raw = lines.slice(startLine - 1, endLine).join("\n");
    const body =
      i === 0
        ? raw.split("\\begin{document}").pop()!
        : lines.slice(startLine, endLine).join("\n");
    const words = body
      .replace(/%.*$/gm, "")
      .replace(/\\[a-zA-Z]+\*?(\[[^\]]*\])?(\{[^}]*\})?/g, " ")
      .replace(/[{}[\]$]/g, " ")
      .trim()
      .split(/\s+/)
      .filter(Boolean);
    const summary = name.toLowerCase() === "author summary";
    return {
      name,
      startLine,
      endLine,
      wordCount:
        source === original.content && saved ? saved.wordCount : words.length,
      maxWords:
        saved?.maxWords ??
        (summary ? 200 : name.toLowerCase() === "abstract" ? 300 : undefined),
      minWords: saved?.minWords ?? (summary ? 150 : undefined),
      hasFixedBlock: /%%FIXED-(START|END)/.test(raw),
      pendingCount: raw.match(markers)?.length ?? 0,
    };
  });
  return {
    sections,
    issues: source === original.content ? original.antiSlop.issues : issues,
  };
}

export function latexSentence(text: string) {
  return text.replace(/([%&#_$])/g, "\\$1");
}
