import React, { useState } from "react";
import * as Dialog from "@radix-ui/react-dialog";
import { AlertTriangle, ChevronLeft, ChevronRight, ImageOff, X, ZoomIn, ZoomOut } from "lucide-react";
import { Badge, Button, EmptyState } from "@/components/ui/primitives";
import { cn, shortSha } from "@/lib/utils";
import { useWorkspace } from "@/store/workspaceStore";
import type { FigureRecord } from "@/types/research";

function FigureImage({ figure, className }: { figure: FigureRecord; className?: string }) {
  const [failed, setFailed] = useState(false);
  if (failed) {
    return (
      <span className="flex h-full w-full flex-col items-center justify-center gap-1.5 bg-panel p-6 text-[11px] text-ink-muted">
        <ImageOff className="h-5 w-5" /> Image not found at {figure.original_path}
      </span>
    );
  }
  return (
    <img src={figure.assetUrl} alt={`${figure.figure_id}: ${figure.caption}`} loading="lazy" onError={() => setFailed(true)} className={className} />
  );
}

export function FigureGallery() {
  const { figures, inspect } = useWorkspace();
  const [index, setIndex] = useState<number | null>(null);
  const [zoomed, setZoomed] = useState(false);
  const current = index === null ? null : figures[index];

  const go = (i: number) => {
    setIndex((i + figures.length) % figures.length);
    setZoomed(false);
  };

  if (figures.length === 0) {
    return <EmptyState title="No figures registered" description="publication/evidence/figure_manifest.csv has no rows." />;
  }

  return (
    <div className="@container h-full overflow-y-auto px-5 py-5">
      <ul className="mx-auto grid max-w-6xl grid-cols-1 gap-5 @2xl:grid-cols-2">
        {figures.map((f, i) => (
          <li key={f.figure_id} className="flex flex-col overflow-hidden rounded-xl border border-line bg-surface">
            <button
              type="button"
              onClick={() => go(i)}
              aria-label={`Enlarge ${f.figure_id}`}
              className="group relative h-52 cursor-zoom-in overflow-hidden border-b border-line bg-white p-2 focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-inset focus-visible:ring-accent"
            >
              <FigureImage figure={f} className="h-full w-full object-contain" />
              <span className="absolute right-2 top-2 rounded-md bg-slate-900/75 p-1.5 text-white opacity-0 transition-opacity group-hover:opacity-100 group-focus-visible:opacity-100">
                <ZoomIn className="h-3.5 w-3.5" />
              </span>
            </button>
            <div className="flex flex-1 flex-col gap-2.5 p-4 text-xs">
              <div className="flex flex-wrap items-center gap-1.5">
                <button
                  type="button"
                  onClick={() => inspect({ kind: "figure", id: f.figure_id, title: f.figure_id, subtitle: f.config, data: f })}
                  className="mr-1 cursor-pointer text-[13px] font-semibold text-ink hover:text-accent hover:underline"
                >
                  {f.figure_id}
                </button>
                <Badge tone={f.verification_status === "VERIFIED" ? "verified" : "warning"}>{f.verification_status.toLowerCase()}</Badge>
                <Badge tone={f.use === "main" ? "accent" : "neutral"}>{f.use}</Badge>
              </div>
              <p className="font-editorial text-[13px] leading-relaxed text-ink">{f.caption}</p>
              {f.submission_issues && (
                <div className="flex gap-2 rounded-lg border border-warning/35 bg-warning/10 px-2.5 py-2 text-[11px] leading-relaxed text-ink">
                  <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-warning" />
                  <span><span className="font-semibold">Before PLOS submission: </span>{f.submission_issues}</span>
                </div>
              )}
              <dl className="mt-auto grid grid-cols-[auto_1fr] gap-x-3 gap-y-1 pt-1 text-[11px]">
                <dt className="text-ink-muted">Script</dt>
                <dd className="break-all font-mono text-ink-secondary">{f.producing_script}</dd>
                <dt className="text-ink-muted">SHA-256</dt>
                <dd className="font-mono text-ink-secondary" title={f.sha256}>{shortSha(f.sha256)}…</dd>
              </dl>
            </div>
          </li>
        ))}
      </ul>

      <Dialog.Root open={current !== null} onOpenChange={(o) => !o && setIndex(null)}>
        <Dialog.Portal>
          <Dialog.Overlay className="fixed inset-0 z-50 bg-black/75" />
          {current && (
            <Dialog.Content
              onKeyDown={(e) => {
                if (e.key === "ArrowRight") go(index! + 1);
                if (e.key === "ArrowLeft") go(index! - 1);
              }}
              className="fixed inset-4 z-50 flex flex-col overflow-hidden rounded-xl border border-line-strong bg-surface shadow-2xl focus:outline-none md:inset-8"
            >
              <div className="flex shrink-0 items-center gap-2 border-b border-line px-4 py-2.5">
                <Dialog.Title className="text-sm font-semibold text-ink">{current.figure_id}</Dialog.Title>
                <span className="text-[11px] tabular-nums text-ink-muted">{index! + 1} of {figures.length}</span>
                <div className="ml-auto flex items-center gap-1">
                  <Button variant="ghost" onClick={() => go(index! - 1)} aria-label="Previous figure"><ChevronLeft className="h-4 w-4" /></Button>
                  <Button variant="ghost" onClick={() => go(index! + 1)} aria-label="Next figure"><ChevronRight className="h-4 w-4" /></Button>
                  <Button variant="ghost" onClick={() => setZoomed((z) => !z)}>
                    {zoomed ? <ZoomOut className="h-4 w-4" /> : <ZoomIn className="h-4 w-4" />}
                    {zoomed ? "Fit to window" : "Actual size"}
                  </Button>
                  <Dialog.Close asChild>
                    <Button variant="ghost" aria-label="Close"><X className="h-4 w-4" /></Button>
                  </Dialog.Close>
                </div>
              </div>
              <div
                onClick={() => setZoomed((z) => !z)}
                className={cn("min-h-0 flex-1 overflow-auto bg-white p-3", zoomed ? "cursor-zoom-out" : "cursor-zoom-in")}
              >
                <FigureImage
                  key={current.figure_id}
                  figure={current}
                  className={zoomed ? "h-auto max-w-none" : "h-full w-full object-contain"}
                />
              </div>
              <div className="max-h-[32%] shrink-0 space-y-2 overflow-y-auto border-t border-line px-4 py-3">
                <Dialog.Description className="font-editorial max-w-prose text-[13.5px] leading-relaxed text-ink">
                  {current.caption}
                </Dialog.Description>
                {current.submission_issues && (
                  <p className="flex max-w-prose gap-2 text-[11px] leading-relaxed text-ink-secondary">
                    <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-warning" /> {current.submission_issues}
                  </p>
                )}
                <p className="break-all font-mono text-[10.5px] text-ink-muted">
                  {current.producing_script}
                  <br />
                  SHA-256 {current.sha256}
                </p>
              </div>
            </Dialog.Content>
          )}
        </Dialog.Portal>
      </Dialog.Root>
    </div>
  );
}
