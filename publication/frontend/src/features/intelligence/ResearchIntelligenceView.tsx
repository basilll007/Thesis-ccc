import React, { useMemo, useState } from "react";
import { Network } from "lucide-react";
import { EmptyState, ErrorState, LoadingState, SegmentedControl } from "@/components/ui/primitives";
import { useWorkspace } from "@/store/workspaceStore";
import { buildKnowledgeGraph, type Layers } from "./buildKnowledgeGraph";
import { isExcluded } from "./evidenceLinks";
import { FilterPill, SearchField, SwitchPill } from "./GraphControls";
import type { LayoutDirection } from "./graphLayout";
import { VerificationIcon } from "./graphNodes";
import { BarSwatch, LineSwatch, matchNodes, ScienceGraph } from "./ScienceGraph";

const LEGEND = [
  { swatch: <VerificationIcon status="VERIFIED" />, label: "Re-derives from its artifact" },
  { swatch: <BarSwatch className="bg-accent" />, label: "Empirical claim" },
  { swatch: <BarSwatch className="bg-warning" />, label: "Simulation claim" },
  { swatch: <BarSwatch className="bg-violet" />, label: "Mathematical claim, or figure" },
  { swatch: <BarSwatch className="bg-ink-muted" />, label: "Descriptive claim" },
  { swatch: <LineSwatch />, label: "Recorded link" },
  { swatch: <LineSwatch dashed />, label: "Inferred link, not evidence" },
];

const NO_GAPS: never[] = [];

export function ResearchIntelligenceView() {
  const { mindMap, claims, figures, references, validation, loading, error, refreshAll } = useWorkspace();
  const [query, setQuery] = useState("");
  const [focusRequest, setFocusRequest] = useState(0);
  const [workstreamId, setWorkstreamId] = useState<string | null>(null);
  const [direction, setDirection] = useState<LayoutDirection>("LR");
  const [layers, setLayers] = useState<Layers>({
    claims: true,
    figures: true,
    citations: false,
    gaps: false,
    quarantined: false,
  });
  const gaps = validation?.evidenceGaps ?? NO_GAPS;

  const graph = useMemo(
    () =>
      mindMap
        ? buildKnowledgeGraph({ mindMap, claims, figures, references, gaps, layers, workstreamId, direction })
        : null,
    [mindMap, claims, figures, references, gaps, layers, workstreamId, direction]
  );
  const matches = useMemo(() => (graph ? matchNodes(graph.nodes, query) : null), [graph, query]);

  if (!mindMap || !graph) {
    if (loading) return <LoadingState label="Loading the project mind map…" />;
    if (error) return <ErrorState message={error} onRetry={() => void refreshAll()} />;
    return (
      <EmptyState
        icon={<Network className="h-4.5 w-4.5" />}
        title="No mind map found"
        description="Run publication/scripts/build_mind_map.py to generate evidence/project_mind_map.json, then refresh."
      />
    );
  }

  const toggle = (key: keyof Layers) => (on: boolean) => setLayers((l) => ({ ...l, [key]: on }));
  const excludedCount = claims.filter(isExcluded).length;

  return (
    <div className="flex h-full flex-col">
      <div className="shrink-0 space-y-2 border-b border-line bg-surface px-3 py-2">
        <div className="flex flex-wrap items-center gap-2">
          <SearchField
            value={query}
            onChange={setQuery}
            onSubmit={() => setFocusRequest((n) => n + 1)}
            placeholder="Search the graph"
            resultLabel={`${matches?.size ?? 0} found`}
            className="w-52"
          />
          <div className="flex flex-wrap items-center gap-1.5" role="group" aria-label="Graph layers">
            <SwitchPill label="Claims" count={claims.length - excludedCount} checked={layers.claims} onChange={toggle("claims")} />
            <SwitchPill label="Figures" count={figures.filter((f) => f.use === "main").length} checked={layers.figures} onChange={toggle("figures")} />
            <SwitchPill label="Citations" count={references.length} checked={layers.citations} onChange={toggle("citations")} />
            <SwitchPill label="Gaps" count={gaps.length} checked={layers.gaps} onChange={toggle("gaps")} />
            <SwitchPill label="Quarantined C15-C18" count={excludedCount} checked={layers.quarantined} onChange={toggle("quarantined")} danger />
          </div>
          <SegmentedControl<LayoutDirection>
            value={direction}
            onChange={setDirection}
            options={[
              { value: "LR", label: "Left → Right" },
              { value: "TB", label: "Top → Bottom" },
            ]}
            className="ml-auto"
          />
        </div>
        <div className="flex flex-wrap items-center gap-1.5" role="group" aria-label="Workstream filter">
          <FilterPill active={workstreamId === null} onClick={() => setWorkstreamId(null)}>
            All
          </FilterPill>
          {mindMap.workstreams.map((w) => (
            <FilterPill
              key={w.id}
              active={workstreamId === w.id}
              onClick={() => setWorkstreamId(w.id)}
              count={w.claim_ids.length}
              title={`${w.title}. ${w.dataset}`}
            >
              {w.title.replace(/\s*\(.*\)$/, "")}
            </FilterPill>
          ))}
        </div>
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
