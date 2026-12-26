import React, { useCallback, useEffect, useMemo, useRef } from "react";
import {
  Background,
  BackgroundVariant,
  Controls,
  MiniMap,
  ReactFlow,
  ReactFlowProvider,
  useNodesState,
  useReactFlow,
} from "@xyflow/react";
import { useWorkspace } from "@/store/workspaceStore";
import { bounds, type ScienceEdge } from "./graphLayout";
import { GraphUiContext, scienceNodeTypes, type GraphTone, type ScienceNode } from "./graphNodes";

const TONE_VAR: Record<GraphTone, string> = {
  neutral: "var(--text-muted)",
  verified: "var(--status-verified)",
  warning: "var(--status-warning)",
  danger: "var(--status-danger)",
  accent: "var(--accent-primary)",
  violet: "var(--status-violet)",
};

export function matchNodes(nodes: ScienceNode[], query: string): Set<string> | null {
  const terms = query.trim().toLowerCase().split(/\s+/).filter(Boolean);
  if (terms.length === 0) return null;
  return new Set(
    nodes
      .filter((n) => n.data.kind !== "zone")
      .filter((n) => {
        const text = n.data.searchText.toLowerCase();
        return terms.every((t) => text.includes(t));
      })
      .map((n) => n.id)
  );
}

interface ScienceGraphProps {
  /** Laid-out nodes. A new array resets dragged positions and refits the view. */
  nodes: ScienceNode[];
  edges: ScienceEdge[];
  matches: Set<string> | null;
  /** Increment to zoom to the current matches. */
  focusRequest?: number;
  legend?: LegendItem[];
}

function GraphInner({ nodes: laidOut, edges, matches, focusRequest = 0, legend }: ScienceGraphProps) {
  const { theme, inspect, inspectorTarget } = useWorkspace();
  const [nodes, setNodes, onNodesChange] = useNodesState<ScienceNode>(laidOut);
  const containerRef = useRef<HTMLDivElement>(null);
  const { fitView, fitBounds, setViewport } = useReactFlow();

  useEffect(() => {
    setNodes(laidOut);
  }, [laidOut, setNodes]);
  // `nodes` is the laid-out array only until the first drag or selection change, so this refits
  // once per layout and never while the user is moving things.
  useEffect(() => {
    if (nodes !== laidOut || laidOut.length === 0) return;
    // fitView skips nodes it has not measured yet; the layout already knows every size.
    const topLevel = laidOut.filter((n) => !n.parentId);
    const { x0, y0, width, height } = bounds(topLevel);
    const rect = containerRef.current?.getBoundingClientRect();
    const minReadableZoom = 0.65;
    if (rect && rect.width > 0 && rect.height > 0 && width > 0 && height > 0) {
      const fitZoom = Math.min((rect.width * 0.9) / width, (rect.height * 0.9) / height);
      if (fitZoom < minReadableZoom) {
        // Focus the root/primary branch at a legible zoom instead of shrinking all cards to tiny specs.
        const anchor = topLevel[0];
        const ax = anchor ? anchor.position.x : x0;
        const ay = anchor ? anchor.position.y : y0;
        void setViewport(
          {
            x: Math.round(48 - ax * minReadableZoom),
            y: Math.round(Math.max(40, rect.height * 0.36 - ay * minReadableZoom)),
            zoom: minReadableZoom,
          },
          { duration: 250 }
        );
        return;
      }
    }
    void fitBounds({ x: x0, y: y0, width, height }, { padding: 0.08, duration: 250 });
  }, [nodes, laidOut, fitBounds, setViewport]);

  const matchesRef = useRef(matches);
  matchesRef.current = matches;
  useEffect(() => {
    const ids = matchesRef.current;
    if (focusRequest === 0 || !ids || ids.size === 0) return;
    void fitView({ nodes: [...ids].map((id) => ({ id })), padding: 0.25, maxZoom: 1.1, duration: 350 });
  }, [focusRequest, fitView]);

  // Follow the shared inspector so ⌘K selections highlight here as well.
  const selectedId = useMemo(() => {
    if (!inspectorTarget) return null;
    return (
      laidOut.find(
        (n) =>
          n.data.target.kind === inspectorTarget.kind &&
          n.data.target.id === inspectorTarget.id &&
          n.data.target.title === inspectorTarget.title
      )?.id ??
      laidOut.find(
        (n) =>
          n.data.target.kind === inspectorTarget.kind &&
          n.data.target.kind !== "file" &&
          n.data.target.id === inspectorTarget.id
      )?.id ??
      null
    );
  }, [inspectorTarget, laidOut]);

  const styledEdges = useMemo(
    () =>
      edges.map((e) => {
        const active = selectedId !== null && (e.source === selectedId || e.target === selectedId);
        const dimmed = matches !== null && !(matches.has(e.source) && matches.has(e.target));
        const derived = e.data?.relation === "term";
        return {
          ...e,
          focusable: false,
          label: active ? e.data?.label : undefined,
          labelStyle: { fill: "var(--text-secondary)", fontSize: 10 },
          labelBgStyle: { fill: "var(--bg-surface)" },
          labelBgPadding: [5, 3] as [number, number],
          labelBgBorderRadius: 4,
          style: {
            stroke: active ? "var(--accent-primary)" : "var(--text-muted)",
            strokeWidth: active ? 2 : 1.2,
            strokeDasharray: derived ? "4 4" : undefined,
            opacity: active ? 1 : dimmed ? 0.1 : derived ? 0.5 : 0.75,
          },
        };
      }),
    [edges, matches, selectedId]
  );

  const ui = useMemo(() => ({ matches, selectedId }), [matches, selectedId]);

  const onKeyDown = useCallback(
    (e: React.KeyboardEvent) => {
      if (e.key !== "Enter" && e.key !== " ") return;
      const id = (e.target as HTMLElement).closest<HTMLElement>(".react-flow__node")?.dataset.id;
      const node = id ? laidOut.find((n) => n.id === id) : undefined;
      if (node) inspect(node.data.target);
    },
    [inspect, laidOut]
  );

  return (
    <GraphUiContext.Provider value={ui}>
      <div className="flex h-full w-full flex-col">
      <div ref={containerRef} className="min-h-0 flex-1" onKeyDown={onKeyDown}>
        <ReactFlow
          nodes={nodes}
          edges={styledEdges}
          nodeTypes={scienceNodeTypes}
          onNodesChange={onNodesChange}
          onNodeClick={(_, node) => inspect(node.data.target)}
          colorMode={theme}
          nodesConnectable={false}
          deleteKeyCode={null}
          minZoom={0.22}
          maxZoom={2}
          fitView
          fitViewOptions={{ padding: 0.08, minZoom: 0.65 }}
        >
          <Background variant={BackgroundVariant.Dots} gap={22} size={1.2} color="var(--border-strong)" bgColor="var(--bg-canvas)" />
          <Controls showInteractive={false} position="bottom-left" />
          <MiniMap
            pannable
            zoomable
            position="bottom-right"
            style={{ width: 150, height: 100 }}
            nodeColor={(n) => TONE_VAR[(n as ScienceNode).data.tone]}
            nodeBorderRadius={12}
            maskColor="color-mix(in srgb, var(--bg-canvas) 70%, transparent)"
          />
        </ReactFlow>
      </div>
      {legend && <GraphLegend items={legend} />}
      </div>
    </GraphUiContext.Provider>
  );
}

export function ScienceGraph(props: ScienceGraphProps) {
  return (
    <ReactFlowProvider>
      <GraphInner {...props} />
    </ReactFlowProvider>
  );
}

export interface LegendItem {
  swatch: React.ReactNode;
  label: string;
}

function GraphLegend({ items }: { items: LegendItem[] }) {
  return (
    <ul className="flex shrink-0 flex-wrap items-center gap-x-4 gap-y-1 border-t border-line bg-surface px-3 py-1.5 text-[10.5px] text-ink-secondary">
      {items.map((i) => (
        <li key={i.label} className="flex items-center gap-1.5">
          <span className="flex shrink-0 justify-center">{i.swatch}</span>
          {i.label}
        </li>
      ))}
    </ul>
  );
}

export function LineSwatch({ dashed }: { dashed?: boolean }) {
  return <span className={`block w-5 border-t-[1.5px] border-ink-muted! ${dashed ? "border-dashed" : ""}`} />;
}

export function BarSwatch({ className }: { className: string }) {
  return <span className={`block h-3 w-1 rounded-sm ${className}`} />;
}
