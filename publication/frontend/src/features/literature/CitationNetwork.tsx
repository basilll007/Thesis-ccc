import React, { useMemo, useState } from "react";
import { SegmentedControl } from "@/components/ui/primitives";
import { useWorkspace } from "@/store/workspaceStore";
import type { ReferenceRecord } from "@/types/research";
import {
  groupByTopic,
  isExcluded,
  referenceClaimTerms,
  referenceGapTerms,
} from "../intelligence/evidenceLinks";
import {
  claimNode,
  gapNode,
  referenceNode,
  topicNode,
  workstreamNode,
} from "../intelligence/buildKnowledgeGraph";
import { layoutGraph, makeEdge, type ScienceEdge } from "../intelligence/graphLayout";
import type { ScienceNode } from "../intelligence/graphNodes";
import { BarSwatch, LineSwatch, matchNodes, ScienceGraph } from "../intelligence/ScienceGraph";

type LinkLevel = "workstreams" | "claims";

const LEGEND = [
  { swatch: <BarSwatch className="bg-verified" />, label: "Topic or verified paper" },
  { swatch: <BarSwatch className="bg-warning" />, label: "Evidence gap" },
  { swatch: <LineSwatch />, label: "Recorded topic tag" },
  { swatch: <LineSwatch dashed />, label: "Shared term, not support" },
];

export function CitationNetwork({
  references,
  query,
  focusRequest,
}: {
  references: ReferenceRecord[];
  query: string;
  focusRequest: number;
}) {
  const { mindMap, claims, validation } = useWorkspace();
  const [level, setLevel] = useState<LinkLevel>("workstreams");

  const graph = useMemo(() => {
    const nodes = new Map<string, ScienceNode>();
    const edges: ScienceEdge[] = [];
    const usable = claims.filter((c) => !isExcluded(c));

    for (const [topic, refs] of groupByTopic(references)) {
      nodes.set(`topic:${topic}`, topicNode(topic, refs));
      for (const r of refs) {
        const refId = `ref:${r.key}`;
        const paper = referenceNode(r);
        // One title line each, so all 22 papers fit a landscape canvas.
        nodes.set(refId, { ...paper, width: 300, height: 46, data: { ...paper.data, lines: 1 } });
        edges.push(makeEdge(`topic:${topic}`, refId, { relation: "record" }));

        const linked = usable
          .map((claim) => ({ claim, terms: referenceClaimTerms(r, claim) }))
          .filter((l) => l.terms.length > 0);
        if (level === "claims") {
          for (const { claim, terms } of linked) {
            nodes.set(`claim:${claim.claim_id}`, claimNode(claim));
            edges.push(
              makeEdge(refId, `claim:${claim.claim_id}`, { relation: "term", label: `shared term: ${terms.join(", ")}` })
            );
          }
        } else {
          for (const w of mindMap?.workstreams ?? []) {
            const inWs = linked.filter((l) => w.claim_ids.includes(l.claim.claim_id));
            if (inWs.length === 0) continue;
            nodes.set(`ws:${w.id}`, workstreamNode(w));
            const terms = [...new Set(inWs.flatMap((l) => l.terms))].join(", ");
            const ids = inWs.map((l) => l.claim.claim_id).join(", ");
            edges.push(makeEdge(refId, `ws:${w.id}`, { relation: "term", label: `${terms}: ${ids}` }));
          }
        }
        for (const g of validation?.evidenceGaps ?? []) {
          const terms = referenceGapTerms(r, g);
          if (terms.length === 0) continue;
          nodes.set(`gap:${g.id}`, gapNode(g));
          edges.push(makeEdge(refId, `gap:${g.id}`, { relation: "term", label: `named in gap: ${terms.join(", ")}` }));
        }
      }
    }
    return { nodes: layoutGraph([...nodes.values()], edges, "LR", 150), edges };
  }, [references, claims, mindMap, validation, level]);

  const matches = useMemo(() => matchNodes(graph.nodes, query), [graph, query]);

  return (
    <div className="flex h-full flex-col">
      <div className="flex shrink-0 flex-wrap items-center gap-x-3 gap-y-1.5 border-b border-line px-3 py-1.5">
        <SegmentedControl<LinkLevel>
          value={level}
          onChange={setLevel}
          options={[
            { value: "workstreams", label: "Link to workstreams" },
            { value: "claims", label: "Link to claims" },
          ]}
        />
        <p className="min-w-0 flex-1 text-[11px] text-ink-muted">
          The registry does not record which claim cites which paper. Dashed links mark a term both records contain.
        </p>
      </div>
      <div className="min-h-0 flex-1">
        <ScienceGraph
          nodes={graph.nodes}
          edges={graph.edges}
          matches={matches}
          focusRequest={focusRequest}
          legend={LEGEND}
        />
      </div>
    </div>
  );
}
