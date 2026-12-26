import dagre from "@dagrejs/dagre";
import { Position, type Edge } from "@xyflow/react";
import { NODE_SIZE, type GraphKind, type ScienceNode, type ScienceNodeData } from "./graphNodes";

/** What the user picks. RL and BT are the mirrored halves of the mind map. */
export type LayoutDirection = "LR" | "TB";
export type FlowDirection = LayoutDirection | "RL" | "BT";

export type ScienceEdgeData = {
  /** record: stored in the evidence layer. term: derived from a shared term. */
  relation: "record" | "term";
  label?: string;
  /** false for cross-links that should not influence node placement. */
  layout?: boolean;
  minlen?: number;
};
export type ScienceEdge = Edge<ScienceEdgeData>;

export function makeNode(id: string, data: ScienceNodeData): ScienceNode {
  const size = NODE_SIZE[data.kind as Exclude<GraphKind, "zone">];
  return {
    id,
    type: "science",
    position: { x: 0, y: 0 },
    ...size,
    data,
    ariaLabel: `${data.kind}: ${data.code}. ${data.title}`,
  };
}

export function makeEdge(source: string, target: string, data: ScienceEdgeData): ScienceEdge {
  return { id: `${source}->${target}`, source, target, data };
}

const SIDES: Record<FlowDirection, { source: Position; target: Position }> = {
  LR: { source: Position.Right, target: Position.Left },
  RL: { source: Position.Left, target: Position.Right },
  TB: { source: Position.Bottom, target: Position.Top },
  BT: { source: Position.Top, target: Position.Bottom },
};

export function bounds(nodes: ScienceNode[]) {
  const x0 = Math.min(...nodes.map((n) => n.position.x));
  const y0 = Math.min(...nodes.map((n) => n.position.y));
  const x1 = Math.max(...nodes.map((n) => n.position.x + (n.width ?? 0)));
  const y1 = Math.max(...nodes.map((n) => n.position.y + (n.height ?? 0)));
  return { x0, y0, x1, y1, width: x1 - x0, height: y1 - y0 };
}

export function translate(nodes: ScienceNode[], dx: number, dy: number): ScienceNode[] {
  return nodes.map((n) => ({ ...n, position: { x: n.position.x + dx, y: n.position.y + dy } }));
}

export function layoutGraph(
  nodes: ScienceNode[],
  edges: ScienceEdge[],
  direction: FlowDirection,
  ranksep = 72
): ScienceNode[] {
  const horizontal = direction === "LR" || direction === "RL";
  const g = new dagre.graphlib.Graph();
  g.setDefaultEdgeLabel(() => ({}));
  g.setGraph({ rankdir: direction, nodesep: horizontal ? 12 : 20, ranksep });
  for (const n of nodes) g.setNode(n.id, { width: n.width ?? 200, height: n.height ?? 60 });
  for (const e of edges) {
    if (e.data?.layout === false || !g.hasNode(e.source) || !g.hasNode(e.target)) continue;
    g.setEdge(e.source, e.target, { minlen: e.data?.minlen ?? 1 });
  }
  dagre.layout(g);
  const { source, target } = SIDES[direction];
  return nodes.map((n) => {
    const p = g.node(n.id);
    return {
      ...n,
      position: { x: p.x - (n.width ?? 0) / 2, y: p.y - (n.height ?? 0) / 2 },
      sourcePosition: source,
      targetPosition: target,
    };
  });
}
