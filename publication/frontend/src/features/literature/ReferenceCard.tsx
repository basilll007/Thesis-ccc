import React, { useEffect, useRef, useState } from "react";
import { Check, ChevronDown, Copy, ExternalLink, ShieldCheck, TriangleAlert } from "lucide-react";
import { Badge, Button } from "@/components/ui/primitives";
import { cn } from "@/lib/utils";
import type { ReferenceRecord } from "@/types/research";
import { topicLabel } from "../intelligence/evidenceLinks";

export function CopyButton({ text, label, disabled }: { text: string; label: string; disabled?: boolean }) {
  const [state, setState] = useState<"idle" | "copied" | "failed">("idle");
  const timer = useRef<number | undefined>(undefined);
  useEffect(() => () => window.clearTimeout(timer.current), []);

  const copy = async () => {
    try {
      await navigator.clipboard.writeText(text);
      setState("copied");
    } catch {
      setState("failed");
    }
    window.clearTimeout(timer.current);
    timer.current = window.setTimeout(() => setState("idle"), 1800);
  };

  return (
    <Button size="xs" variant="ghost" onClick={() => void copy()} disabled={disabled || !text} aria-live="polite">
      {state === "copied" ? <Check className="h-3 w-3 text-verified" /> : <Copy className="h-3 w-3" />}
      {state === "copied" ? "Copied" : state === "failed" ? "Copy blocked" : label}
    </Button>
  );
}

export function ReferenceCard({
  reference: r,
  selected,
  expanded,
  onToggleAbstract,
  onInspect,
  onTopic,
}: {
  reference: ReferenceRecord;
  selected: boolean;
  expanded: boolean;
  onToggleAbstract: () => void;
  onInspect: () => void;
  onTopic: () => void;
}) {
  const verified = r.status === "VERIFIED";
  const noNotice = r.retraction_status === "no notice recorded";
  const abstractId = `abstract-${r.key}`;
  return (
    <article
      className={cn(
        "border-b border-line px-4 py-3 transition-colors",
        selected ? "bg-accent-soft" : "hover:bg-surface"
      )}
    >
      <div className="flex flex-wrap items-center gap-1.5">
        <span className="font-mono text-[11px] font-semibold text-ink-secondary">{r.key}</span>
        <Badge tone={verified ? "verified" : "warning"}>
          {verified ? <ShieldCheck className="h-3 w-3" /> : <TriangleAlert className="h-3 w-3" />}
          Crossref / Europe PMC {r.status}
        </Badge>
        <Badge tone={noNotice ? "neutral" : "danger"}>Retraction: {r.retraction_status || "not checked"}</Badge>
        <button
          type="button"
          onClick={onTopic}
          title={`Filter by ${topicLabel(r.topic)}`}
          className="inline-flex cursor-pointer rounded-md focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent/50"
        >
          <Badge tone="violet">{topicLabel(r.topic)}</Badge>
        </button>
      </div>

      <button
        type="button"
        onClick={onInspect}
        className="mt-1.5 block w-full cursor-pointer rounded text-left focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-accent/50"
      >
        <h3 className="font-editorial text-[16px] leading-snug text-ink">{r.title}</h3>
        <p className="mt-0.5 line-clamp-1 text-[11.5px] text-ink-muted">{r.authors}</p>
      </button>
      <p className="mt-0.5 text-[11.5px] text-ink-secondary">
        <span className="italic">{r.venue}</span>, <span className="tabular-nums">{r.year}</span>
      </p>
      {r.supports && (
        <p className="mt-1.5 text-xs text-ink">
          <span className="text-ink-muted">Supports: </span>
          {r.supports}
        </p>
      )}
      {r.problems && <p className="mt-1 text-xs text-warning">{r.problems}</p>}

      <div className="-ml-2 mt-1.5 flex flex-wrap items-center gap-1">
        <Button size="xs" variant="ghost" onClick={onToggleAbstract} disabled={!r.abstract} aria-expanded={expanded} aria-controls={abstractId}>
          <ChevronDown className={cn("h-3 w-3 transition-transform", expanded && "rotate-180")} />
          {r.abstract ? "Abstract" : "No abstract on record"}
        </Button>
        <CopyButton text={r.bibtex ?? ""} label="Copy BibTeX" />
        <a
          href={`https://doi.org/${r.doi}`}
          target="_blank"
          rel="noreferrer"
          className="inline-flex h-6 items-center gap-1 rounded-md px-2 font-mono text-[11px] text-accent hover:underline"
        >
          {r.doi}
          <ExternalLink className="h-3 w-3" />
        </a>
      </div>
      {expanded && r.abstract && (
        <p id={abstractId} className="mt-2 max-w-[70ch] font-editorial text-[14px] leading-relaxed text-ink-secondary">
          {r.abstract}
        </p>
      )}
    </article>
  );
}
