import React, { createContext, useContext } from "react";
import { Handle, Position, type Node, type NodeProps } from "@xyflow/react";
import {
  AlertTriangle,
  Ban,
  BookOpen,
  CheckCircle2,
  CircleDashed,
  FileText,
  Image as ImageIcon,
  Layers,
  Target,
  XCircle,
} from "lucide-react";
import { cn } from "@/lib/utils";
import type { InspectorTarget } from "@/types/research";

export type GraphKind =
  | "goal"
  | "workstream"
  | "claim"
  | "quarantined"
  | "figure"
  | "hub"
  | "topic"
  | "reference"
  | "gap"
  | "zone";

export type GraphTone = "neutral" | "verified" | "warning" | "danger" | "accent" | "violet";

export type ScienceNodeData = {
  kind: GraphKind;
  code: string;
  title: string;
  meta?: string;
  /** Small trailing label in the header row. */
  tag?: string;
  tone: GraphTone;
  status?: string;
  thumbnail?: string;
  /** Title lines to show; defaults to 2. */
  lines?: 1 | 2 | 4;
  searchText: string;
  target: InspectorTarget;
};

export type ScienceNode = Node<ScienceNodeData, "science">;

export const NODE_SIZE: Record<Exclude<GraphKind, "zone">, { width: number; height: number }> = {
  goal: { width: 270, height: 178 },
  workstream: { width: 232, height: 88 },
  claim: { width: 276, height: 76 },
  quarantined: { width: 276, height: 92 },
  figure: { width: 212, height: 68 },
  hub: { width: 200, height: 56 },
  topic: { width: 176, height: 48 },
  reference: { width: 252, height: 66 },
  gap: { width: 264, height: 70 },
};

export interface GraphUi {
  /** null when no search is active. */
  matches: Set<string> | null;
  selectedId: string | null;
}

export const GraphUiContext = createContext<GraphUi>({ matches: null, selectedId: null });

const TONE_TEXT: Record<GraphTone, string> = {
  neutral: "text-ink-muted",
  verified: "text-verified",
  warning: "text-warning",
  danger: "text-danger",
  accent: "text-accent",
  violet: "text-violet",
};

const TONE_BAR: Record<GraphTone, string> = {
  neutral: "bg-ink-muted",
  verified: "bg-verified",
  warning: "bg-warning",
  danger: "bg-danger",
  accent: "bg-accent",
  violet: "bg-violet",
};

const KIND_ICON: Partial<Record<GraphKind, React.ComponentType<{ className?: string }>>> = {
  goal: Target,
  workstream: Layers,
  figure: ImageIcon,
  hub: BookOpen,
  topic: BookOpen,
  reference: FileText,
  gap: AlertTriangle,
};

export function VerificationIcon({ status, className }: { status?: string; className?: string }) {
  if (status === "VERIFIED")
    return <CheckCircle2 className={cn("h-3.5 w-3.5 text-verified", className)} aria-label="Verified" />;
  if (status === "NOT_REPRODUCIBLE")
    return <XCircle className={cn("h-3.5 w-3.5 text-danger", className)} aria-label="Not reproducible" />;
  return (
    <CircleDashed className={cn("h-3.5 w-3.5 text-warning", className)} aria-label={status ?? "Unverified"} />
  );
}

function ZoneBody({ data }: { data: ScienceNodeData }) {
  return (
    <div className="h-full w-full rounded-2xl border-2 border-dashed border-danger/50! bg-danger/5">
      <div className="flex items-center gap-2 px-4 pt-3 text-danger">
        <Ban className="h-4 w-4 shrink-0" />
        <span className="font-mono text-[11px] font-bold tracking-wide">{data.code}</span>
        <span className="truncate text-[11px] text-ink-secondary">{data.title}</span>
      </div>
    </div>
  );
}

function GoalBody({ data }: { data: ScienceNodeData }) {
  return (
    <div className="flex h-full flex-col p-3.5">
      <div className="flex items-center gap-1.5 text-accent">
        <Target className="h-3.5 w-3.5" />
        <span className="text-[11px] font-semibold">{data.code}</span>
      </div>
      <p className="mt-1.5 line-clamp-6 font-editorial text-[13.5px] leading-snug text-ink">{data.title}</p>
      {data.meta && <span className="mt-auto truncate text-[10.5px] text-ink-muted">{data.meta}</span>}
    </div>
  );
}

function StandardBody({ data }: { data: ScienceNodeData }) {
  const { kind, tone } = data;
  const isClaim = kind === "claim" || kind === "quarantined";
  const Icon = KIND_ICON[kind];
  const compact = kind === "hub" || kind === "topic";
  return (
    <div className="flex h-full min-w-0">
      <span className={cn("w-1 shrink-0", TONE_BAR[tone])} />
      {data.thumbnail && (
        <img src={data.thumbnail} alt="" className="h-full w-14 shrink-0 bg-white object-cover object-left-top" />
      )}
      <div className="flex min-w-0 flex-1 flex-col justify-center gap-0.5 px-2.5 py-1.5">
        <div className="flex items-center gap-1.5">
          {Icon && <Icon className={cn("h-3 w-3 shrink-0", TONE_TEXT[tone])} />}
          {isClaim && <VerificationIcon status={data.status} className="shrink-0" />}
          <span
            className={cn(
              "truncate text-[11px] font-semibold",
              kind !== "workstream" && !compact && "font-mono",
              compact ? "text-ink" : TONE_TEXT[tone]
            )}
          >
            {data.code}
          </span>
          {data.tag && <span className="ml-auto shrink-0 text-[10px] text-ink-muted">{data.tag}</span>}
        </div>
        {kind === "quarantined" && (
          <span className="font-mono text-[10px] font-bold text-danger">DO NOT CITE / QUARANTINED</span>
        )}
        {!compact && (
          <p
            className={cn(
              data.lines === 1 ? "line-clamp-1" : data.lines === 4 ? "line-clamp-4" : "line-clamp-2",
            "text-ink",
              kind === "workstream" ? "text-[12.5px] font-semibold leading-snug" : "text-[11.5px] leading-snug",
              (isClaim || kind === "reference") && "font-editorial text-[12.5px]",
              kind === "quarantined" && "text-ink-secondary line-through decoration-danger/50"
            )}
          >
            {data.title}
          </p>
        )}
        {data.meta && <span className="truncate text-[10.5px] text-ink-muted">{data.meta}</span>}
      </div>
    </div>
  );
}

function ScienceNodeView({ id, data, sourcePosition, targetPosition }: NodeProps<ScienceNode>) {
  const { matches, selectedId } = useContext(GraphUiContext);
  const dimmed = matches !== null && !matches.has(id) && data.kind !== "zone";
  const matched = matches !== null && matches.has(id);
  const selected = selectedId === id;

  if (data.kind === "zone") return <ZoneBody data={data} />;

  return (
    <div
      className={cn(
        "h-full w-full cursor-pointer overflow-hidden rounded-xl border bg-surface text-left shadow-[var(--shadow-subtle)] transition-[opacity,border-color,box-shadow] duration-200",
        "hover:border-line-strong! hover:shadow-[var(--shadow-elevated)]",
        data.kind === "goal" && "border-accent/45!",
        data.kind === "workstream" && "bg-panel",
        data.kind === "quarantined" && "border-danger/60! bg-danger/10",
        data.kind === "gap" && "border-dashed border-line-strong!",
        (data.kind === "hub" || data.kind === "topic") && "bg-elevated",
        dimmed && "opacity-20",
        matched && "border-accent! ring-2 ring-accent/40",
        selected && "border-accent! ring-2 ring-accent"
      )}
    >
      <Handle
        type="target"
        position={targetPosition ?? Position.Left}
        isConnectable={false}
        className="!h-1 !w-1 !min-h-0 !min-w-0 !border-0 !bg-transparent"
      />
      {data.kind === "goal" ? <GoalBody data={data} /> : <StandardBody data={data} />}
      <Handle
        type="source"
        position={sourcePosition ?? Position.Right}
        isConnectable={false}
        className="!h-1 !w-1 !min-h-0 !min-w-0 !border-0 !bg-transparent"
      />
      {/* Lets cross-links leave towards the goal, for blocks on the other side of it. */}
      <Handle
        id="back"
        type="source"
        position={targetPosition ?? Position.Left}
        isConnectable={false}
        className="!h-1 !w-1 !min-h-0 !min-w-0 !border-0 !bg-transparent"
      />
    </div>
  );
}

/** Module-level so React Flow sees a stable reference. */
export const scienceNodeTypes = { science: React.memo(ScienceNodeView) };
