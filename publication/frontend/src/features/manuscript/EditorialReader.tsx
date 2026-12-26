import { Badge } from "@/components/ui/primitives";
import { useWorkspace } from "@/store/workspaceStore";
import type { AntiSlopIssue } from "@/types/research";

function Prose({ text }: { text: string }) {
  const { references, inspect } = useWorkspace();
  return text
    .split(
      /(\\cite\{[^}]+\}|\[PENDING[^\]]*\]|\\(?:textit|textbf|emph)\{[^}]*\})/g,
    )
    .map((part, i) => {
      if (part.startsWith("\\cite{"))
        return part
          .slice(6, -1)
          .split(",")
          .map((key, j) => {
            const paper = references.find((r) => r.key === key.trim());
            if (!paper)
              return (
                <span key={i + "-" + j} className="text-danger">
                  [{key}]
                </span>
              );
            return (
              <button
                key={i + "-" + j}
                title={paper.title}
                onClick={() =>
                  inspect({
                    kind: "reference",
                    id: paper.key,
                    title: paper.title,
                    subtitle: paper.key,
                    data: paper,
                  })
                }
                className="mx-0.5 cursor-pointer rounded bg-accent-soft px-1.5 font-sans text-[11px] font-medium text-accent hover:underline"
              >
                {paper.key}
              </button>
            );
          });
      if (part.startsWith("[PENDING"))
        return (
          <span
            key={i}
            className="box-decoration-clone rounded-md bg-warning/15 px-1.5 py-0.5 font-sans text-xs text-warning"
          >
            {part}
          </span>
        );
      if (/^\\(textit|textbf|emph)\{/.test(part)) {
        const value = part.slice(part.indexOf("{") + 1, -1);
        return part.startsWith("\\textbf") ? (
          <strong key={i}>{value}</strong>
        ) : (
          <em key={i}>{value}</em>
        );
      }
      return part.replace(/~/g, " ").replace(/\\([_%&#$])/g, "$1");
    });
}

export function EditorialReader({
  source,
  issues,
  jump,
}: {
  source: string;
  issues: AntiSlopIssue[];
  jump: (n: number) => void;
}) {
  const { figures, inspect } = useWorkspace();
  const shown = new Set<string>();
  const body = source
    .split("\\begin{document}")
    .pop()!
    .split("\\end{document}")[0]
    .replace(/(?<!\\)%.*$/gm, "")
    .replace(
      /\\(?:begin|end|newgeometry|vspace|bibliography|label|mbox|includegraphics)\*?(?:\[[^\]]*\])?\{[^}]*\}/g,
      "",
    )
    .replace(
      /\{?\\(?:bigskip|newline|clearpage|(?:no)?linenumbers|Large)\b|\\\\|^\s*[{}]\s*$/gm,
      "\n",
    )
    .replace(/(\\(?:sub)*section\*?\{[^}]+\})/g, "\n\n$1\n\n");
  return (
    <div className="flex min-h-0 flex-1 flex-col">
      <details
        open={issues.length > 0}
        className="max-h-[32%] shrink-0 overflow-auto border-b bg-panel/50 p-3 text-xs"
      >
        <summary className="cursor-pointer font-medium">
          Anti-Slop{" "}
          <Badge tone={issues.length ? "warning" : "verified"}>
            {issues.length ? issues.length + " issues" : "100/100"}
          </Badge>
        </summary>
        {issues.map((issue, i) => (
          <button
            key={i}
            onClick={() => jump(issue.line)}
            className="mt-1 flex w-full cursor-pointer gap-2 rounded p-1.5 text-left text-ink-secondary hover:bg-elevated"
          >
            <span className="font-mono text-accent">L{issue.line}</span>
            {issue.message}
          </button>
        ))}
      </details>
      <article className="font-editorial flex-1 overflow-auto bg-surface px-5 py-6 text-[16px] leading-7 [overflow-wrap:anywhere]">
        {body
          .trim()
          .split(/\n\s*\n/)
          .map((chunk, i) => {
            const text = chunk.trim();
            const heading = text.match(/^\\((?:sub)*section)\*?\{([^}]+)\}$/);
            if (heading)
              return heading[1] === "section" ? (
                <h2
                  key={i}
                  className="mt-6 mb-3 border-t pt-4 text-xl font-semibold"
                >
                  {heading[2]}
                </h2>
              ) : (
                <h3 key={i} className="my-3 font-semibold">
                  {heading[2]}
                </h3>
              );
            const ids = new Set(
              Array.from(
                text.matchAll(/\bFig\.?[~ ]([1-5])\b/g),
                (m) => "Fig" + m[1],
              ),
            );
            const previews = figures.filter(
              (f) => ids.has(f.figure_id) && !shown.has(f.figure_id),
            );
            previews.forEach((f) => shown.add(f.figure_id));
            return (
              <div key={i} className="mb-3">
                <p
                  className={
                    i === 0 && text.startsWith("\\textbf")
                      ? "text-2xl leading-tight"
                      : ""
                  }
                >
                  <Prose text={text} />
                </p>
                {previews.map((f) => (
                  <figure key={f.figure_id} className="my-4">
                    <button
                      className="cursor-zoom-in"
                      onClick={() =>
                        inspect({
                          kind: "figure",
                          id: f.figure_id,
                          title: f.figure_id,
                          data: f,
                        })
                      }
                    >
                      <img
                        loading="lazy"
                        className="w-full rounded border bg-white"
                        src={f.assetUrl}
                        alt={f.caption}
                      />
                    </button>
                    <figcaption className="font-sans text-[11px] leading-relaxed text-ink-secondary">
                      {f.figure_id} · {f.caption}
                    </figcaption>
                  </figure>
                ))}
              </div>
            );
          })}
      </article>
    </div>
  );
}
