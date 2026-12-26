import type {
  ClaimRecord,
  EvidenceGapItem,
  FigureRecord,
  MindMapData,
  ReferenceRecord,
} from "@/types/research";
import {
  GAP_CATEGORY,
  claimsForFigure,
  gapClaimTerms,
  gapText,
  gapTitle,
  gapWorkstreamTerms,
  groupByTopic,
  isExcluded,
  referenceClaimTerms,
  referenceGapTerms,
  topicLabel,
} from "./evidenceLinks";
import {
  bounds,
  layoutGraph,
  translate,
  makeEdge,
  makeNode,
  type LayoutDirection,
  type ScienceEdge,
} from "./graphLayout";
import { NODE_SIZE, type GraphTone, type ScienceNode } from "./graphNodes";
import {
  claimTarget,
  figureTarget,
  gapTarget,
  referenceTarget,
  topicTarget,
  workstreamTarget,
} from "./inspectTargets";

export interface Layers {
  claims: boolean;
  figures: boolean;
  citations: boolean;
  gaps: boolean;
  quarantined: boolean;
}

export const CLAIM_TYPE_TONE: Record<string, GraphTone> = {
  empirical: "accent",
  mathematical: "violet",
  simulation: "warning",
  descriptive: "neutral",
};

export function claimNode(c: ClaimRecord): ScienceNode {
  const excluded = isExcluded(c);
  return makeNode(`claim:${c.claim_id}`, {
    kind: excluded ? "quarantined" : "claim",
    code: c.claim_id,
    title: c.claim_text,
    tag: excluded
      ? c.verification_status.toLowerCase().replace(/_/g, " ")
      : c.manuscript_use === "supplement"
        ? `${c.claim_type} · supplement`
        : c.claim_type,
    tone: excluded ? "danger" : (CLAIM_TYPE_TONE[c.claim_type] ?? "neutral"),
    status: c.verification_status,
    searchText: `${c.claim_id} ${c.claim_text} ${c.claim_type} ${c.dataset_id} ${c.statistical_test} ${c.verification_status}`,
    target: claimTarget(c),
  });
}

export function referenceNode(r: ReferenceRecord): ScienceNode {
  return makeNode(`ref:${r.key}`, {
    kind: "reference",
    code: r.key,
    title: r.title,
    tag: String(r.year),
    tone: "verified",
    status: r.status,
    searchText: `${r.key} ${r.title} ${r.authors} ${r.venue} ${r.topic} ${topicLabel(r.topic)} ${r.supports} ${r.doi}`,
    target: referenceTarget(r),
  });
}

export function topicNode(topic: string, refs: ReferenceRecord[]): ScienceNode {
  return makeNode(`topic:${topic}`, {
    kind: "topic",
    code: topicLabel(topic),
    title: topicLabel(topic),
    meta: `${refs.length} verified ${refs.length === 1 ? "paper" : "papers"}`,
    tone: "verified",
    searchText: `${topic} ${topicLabel(topic)} ${refs.map((r) => `${r.key} ${r.title}`).join(" ")}`,
    target: topicTarget(topic, refs),
  });
}

export function gapNode(g: EvidenceGapItem): ScienceNode {
  const category = GAP_CATEGORY[g.category];
  return makeNode(`gap:${g.id}`, {
    kind: "gap",
    code: `Gap ${g.id}`,
    title: gapTitle(g),
    tag: category.label,
    tone: category.tone,
    searchText: `gap ${gapText(g)} ${category.label}`,
    target: gapTarget(g),
  });
}

export function workstreamNode(w: MindMapData["workstreams"][number]): ScienceNode {
  return makeNode(`ws:${w.id}`, {
    kind: "workstream",
    code: `${w.claim_ids.length} ${w.claim_ids.length === 1 ? "claim" : "claims"}`,
    title: w.title,
    meta: w.dataset,
    tone: "accent",
    searchText: `${w.id} ${w.title} ${w.dataset} ${w.source_doc}`,
    target: workstreamTarget(w),
  });
}

export function buildKnowledgeGraph(input: {
  mindMap: MindMapData;
  claims: ClaimRecord[];
  figures: FigureRecord[];
  references: ReferenceRecord[];
  gaps: EvidenceGapItem[];
  layers: Layers;
  workstreamId: string | null;
  direction: LayoutDirection;
}): { nodes: ScienceNode[]; edges: ScienceEdge[] } {
  const { mindMap, claims, figures, references, gaps, layers, workstreamId, direction } = input;
  const nodes: ScienceNode[] = [];
  const edges: ScienceEdge[] = [];

  const workstreams = mindMap.workstreams.filter((w) => !workstreamId || w.id === workstreamId);
  const claimWorkstream = new Map(workstreams.flatMap((w) => w.claim_ids.map((id) => [id, w.id] as const)));
  const usable = claims.filter((c) => !isExcluded(c) && claimWorkstream.has(c.claim_id));
  const quarantined = layers.quarantined ? claims.filter(isExcluded) : [];

  /** With the claims layer hidden, links fall back to the claim's workstream. */
  const anchor = (c: ClaimRecord) =>
    layers.claims ? `claim:${c.claim_id}` : `ws:${claimWorkstream.get(c.claim_id)}`;
  const addEdge = (e: ScienceEdge) => {
    if (edges.some((x) => x.id === e.id)) return;
    edges.push(e.data?.layout === false ? { ...e, sourceHandle: "back" } : e);
  };

  nodes.push(
    makeNode("goal", {
      kind: "goal",
      code: "Core research goal",
      title: mindMap.core_research_goal,
      meta: mindMap.target_journal.name,
      tone: "accent",
      searchText: `${mindMap.core_research_goal} ${mindMap.project_title}`,
      target: {
        kind: "file",
        id: "project_mind_map.json",
        title: mindMap.core_research_goal,
        subtitle: mindMap.project_title,
        data: {
          repo_commit: mindMap.repo_commit,
          generated_at: mindMap.generated_at,
          target_journal: mindMap.target_journal,
          narrative_arc: mindMap.narrative_arc,
        },
      },
    })
  );

  for (const w of workstreams) {
    nodes.push(workstreamNode(w));
    addEdge(makeEdge("goal", `ws:${w.id}`, { relation: "record" }));
  }

  if (layers.claims) {
    for (const c of usable) {
      nodes.push(claimNode(c));
      addEdge(makeEdge(`ws:${claimWorkstream.get(c.claim_id)}`, `claim:${c.claim_id}`, { relation: "record" }));
    }
  }

  if (layers.figures) {
    for (const f of figures.filter((x) => x.use === "main")) {
      const links = claimsForFigure(f, usable);
      if (links.length === 0) continue;
      nodes.push(
        makeNode(`fig:${f.figure_id}`, {
          kind: "figure",
          code: f.figure_id,
          title: f.caption,
          tone: "violet",
          status: f.verification_status,
          thumbnail: f.assetUrl,
          searchText: `${f.figure_id} ${f.caption} ${f.data_source} ${f.producing_script}`,
          target: figureTarget(f),
        })
      );
      for (const { claim, link } of links) {
        addEdge(
          makeEdge(anchor(claim), `fig:${f.figure_id}`, {
            relation: link === "same artifact" ? "record" : "term",
            label: link ?? undefined,
            minlen: layers.claims ? 1 : 2,
          })
        );
      }
    }
  }

  const visibleGaps = !layers.gaps
    ? []
    : gaps.filter(
        (g) =>
          !workstreamId ||
          workstreams.some((w) => gapWorkstreamTerms(g, w).length > 0) ||
          usable.some((c) => gapClaimTerms(g, c).length > 0)
      );
  if (visibleGaps.length > 0) {
    nodes.push(
      makeNode("hub:gaps", {
        kind: "hub",
        code: "Evidence gaps",
        title: "Evidence gaps",
        meta: `${visibleGaps.length} recorded limitations`,
        tone: "warning",
        searchText: "evidence gaps limitations",
        target: {
          kind: "gap",
          id: "Evidence gaps",
          title: "Recorded evidence gaps and limitations",
          data: visibleGaps,
        },
      })
    );
    addEdge(makeEdge("goal", "hub:gaps", { relation: "record", layout: false }));
    for (const g of visibleGaps) {
      nodes.push(gapNode(g));
      addEdge(makeEdge("hub:gaps", `gap:${g.id}`, { relation: "record" }));
      for (const w of workstreams) {
        const terms = gapWorkstreamTerms(g, w);
        if (terms.length)
          addEdge(makeEdge(`ws:${w.id}`, `gap:${g.id}`, { relation: "term", label: `shared term: ${terms.join(", ")}`, layout: false }));
      }
      for (const c of [...usable, ...quarantined]) {
        const terms = gapClaimTerms(g, c);
        if (terms.length)
          addEdge(
            makeEdge(isExcluded(c) ? `claim:${c.claim_id}` : anchor(c), `gap:${g.id}`, {
              relation: "term",
              label: `shared term: ${terms.join(", ")}`,
              layout: false,
            })
          );
      }
    }
  }

  if (layers.citations && references.length > 0) {
    // Key citations share a term with a claim or gap on screen. The rest stay behind their topic.
    const keyRefs = new Set(
      references
        .filter(
          (r) =>
            usable.some((c) => referenceClaimTerms(r, c).length > 0) ||
            gaps.some((g) => referenceGapTerms(r, g).length > 0 && (!workstreamId || visibleGaps.includes(g)))
        )
        .map((r) => r.key)
    );
    const topics = groupByTopic(references).filter(
      ([, refs]) => !workstreamId || refs.some((r) => keyRefs.has(r.key))
    );
    if (topics.length > 0) {
      nodes.push(
        makeNode("hub:literature", {
          kind: "hub",
          code: "Verified literature",
          title: "Verified literature",
          meta: `${references.length} papers, ${keyRefs.size} shown`,
          tone: "verified",
          searchText: "verified literature references citations",
          target: {
            kind: "file",
            id: "reference_registry.csv",
            title: "Verified literature registry",
            subtitle: `${references.length} references`,
            data: references.map((r) => ({ key: r.key, topic: r.topic, doi: r.doi, status: r.status })),
          },
        })
      );
      addEdge(makeEdge("goal", "hub:literature", { relation: "record", layout: false }));
    }
    for (const [topic, refs] of topics) {
      nodes.push(topicNode(topic, refs));
      addEdge(makeEdge("hub:literature", `topic:${topic}`, { relation: "record" }));
      for (const r of refs.filter((x) => keyRefs.has(x.key))) {
        nodes.push(referenceNode(r));
        addEdge(makeEdge(`topic:${topic}`, `ref:${r.key}`, { relation: "record" }));
        for (const c of usable) {
          const terms = referenceClaimTerms(r, c);
          if (terms.length)
            addEdge(makeEdge(anchor(c), `ref:${r.key}`, { relation: "term", label: `shared term: ${terms.join(", ")}`, layout: false }));
        }
        for (const g of visibleGaps) {
          const terms = referenceGapTerms(r, g);
          if (terms.length)
            addEdge(makeEdge(`gap:${g.id}`, `ref:${r.key}`, { relation: "term", label: `shared term: ${terms.join(", ")}`, layout: false }));
        }
      }
    }
  }

  return { nodes: arrange(nodes, edges, quarantined, direction), edges };
}

const isLiterature = (n: ScienceNode) =>
  n.id === "hub:literature" || n.data.kind === "topic" || n.data.kind === "reference";
const isGap = (n: ScienceNode) => n.id === "hub:gaps" || n.data.kind === "gap";

/**
 * Mind-map arrangement: evidence grows forward from the goal, literature and gaps grow backward.
 * Laying out each block on its own keeps the map near the canvas aspect ratio with every layer on.
 */
function arrange(
  nodes: ScienceNode[],
  edges: ScienceEdge[],
  quarantined: ClaimRecord[],
  direction: LayoutDirection
): ScienceNode[] {
  const horizontal = direction === "LR";
  const back = horizontal ? "RL" : "BT";
  const gapBetween = 56;

  // Claims stand side by side in the vertical layout, so they trade width for height.
  const sized = horizontal
    ? nodes
    : nodes.map((n) =>
        n.data.kind === "claim"
          ? { ...n, width: 196, height: 116, data: { ...n.data, lines: 4 as const } }
          : n
      );

  const main = layoutGraph(sized.filter((n) => !isLiterature(n) && !isGap(n)), edges, direction);
  const goal = main.find((n) => n.id === "goal")!;
  const spine = bounds(main);
  if (horizontal) goal.position.y = spine.y0 + (spine.height - (goal.height ?? 0)) / 2;
  else goal.position.x = spine.x0 + (spine.width - (goal.width ?? 0)) / 2;

  const blocks: ScienceNode[][] = [];
  const literature = sized.filter(isLiterature);
  if (literature.length > 0) blocks.push(layoutGraph(literature, edges, back));
  const gapNodes = sized.filter(isGap);
  if (gapNodes.length > 0) blocks.push(gapGrid(gapNodes, edges, direction));

  // Stack the backward blocks across the flow axis, centred on the goal.
  const sizes = blocks.map(bounds);
  const total = sizes.reduce((sum, b) => sum + (horizontal ? b.height : b.width) + gapBetween, -gapBetween);
  let cursor = horizontal
    ? goal.position.y + (goal.height ?? 0) / 2 - total / 2
    : goal.position.x + (goal.width ?? 0) / 2 - total / 2;
  const behind = blocks.flatMap((block, i) => {
    const b = sizes[i];
    const moved = horizontal
      ? translate(block, goal.position.x - 90 - b.x1, cursor - b.y0)
      : translate(block, cursor - b.x0, goal.position.y - 90 - b.y1);
    cursor += (horizontal ? b.height : b.width) + gapBetween;
    return moved;
  });

  const placed = [...main, ...behind];
  if (quarantined.length > 0) placed.push(...quarantineZone(quarantined, main, direction));
  return placed;
}

/** Gaps have no hierarchy of their own, so a two-deep grid beats one long rank. */
function gapGrid(nodes: ScienceNode[], edges: ScienceEdge[], direction: LayoutDirection): ScienceNode[] {
  const horizontal = direction === "LR";
  const template = layoutGraph(nodes, edges, horizontal ? "RL" : "BT");
  const { width, height } = NODE_SIZE.gap;
  const hubSize = NODE_SIZE.hub;
  const items = template.filter((n) => n.data.kind === "gap");
  const perLine = Math.ceil(items.length / 2);
  const span = perLine * ((horizontal ? height : width) + 12) - 12;
  return template.map((n) => {
    const i = items.indexOf(n);
    if (i < 0) {
      return {
        ...n,
        position: horizontal
          ? { x: 0, y: (span - hubSize.height) / 2 }
          : { x: (span - hubSize.width) / 2, y: 0 },
      };
    }
    const depth = Math.floor(i / perLine);
    const along = i % perLine;
    return {
      ...n,
      position: horizontal
        ? { x: -72 - width - depth * (width + 28), y: along * (height + 12) }
        : { x: along * (width + 12), y: -72 - height - depth * (height + 28) },
    };
  });
}

/** Kept outside the dagre tree: these claims belong to no workstream and must read as separate. */
function quarantineZone(claims: ClaimRecord[], placed: ScienceNode[], direction: LayoutDirection): ScienceNode[] {
  const pad = 16;
  const header = 44;
  const { width, height } = NODE_SIZE.quarantined;
  const cols = 2;
  const rows = Math.ceil(claims.length / cols);
  const area = bounds(placed);
  const template = placed[0];
  const zone: ScienceNode = {
    ...template,
    id: "zone:quarantine",
    width: cols * width + (cols + 1) * pad,
    height: header + rows * (height + pad),
    position: 
      direction === "LR"
        ? { x: area.x0, y: area.y1 + 48 } // clear of the minimap, bottom right
        : { x: area.x1 + 64, y: area.y0 },
    zIndex: -1,
    ariaLabel: "Quarantined claims. Do not cite.",
    data: {
      kind: "zone",
      code: "DO NOT CITE / QUARANTINED",
      title: "Withdrawn or out of scope. Excluded from the manuscript.",
      tone: "danger",
      searchText: "",
      target: {
        kind: "file",
        id: "claims_evidence_matrix.csv",
        title: "Quarantined claims: do not cite",
        subtitle: "manuscript_use = exclude",
        data: claims.map((c) => ({
          claim_id: c.claim_id,
          verification_status: c.verification_status,
          claim_text: c.claim_text,
          uncertainty: c.uncertainty,
        })),
      },
    },
  };
  return [
    zone,
    ...claims.map((c, i) => ({
      ...claimNode(c),
      sourcePosition: template.sourcePosition,
      targetPosition: template.targetPosition,
      parentId: zone.id,
      extent: "parent" as const,
      position: {
        x: pad + (i % cols) * (width + pad),
        y: header + Math.floor(i / cols) * (height + pad),
      },
    })),
  ];
}
