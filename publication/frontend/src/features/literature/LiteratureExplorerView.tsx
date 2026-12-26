import React, { useMemo, useState } from "react";
import { BookOpen } from "lucide-react";
import { Button, EmptyState, ErrorState, LoadingState, SegmentedControl } from "@/components/ui/primitives";
import { useWorkspace } from "@/store/workspaceStore";
import { groupByTopic, topicLabel } from "../intelligence/evidenceLinks";
import { FilterPill, SearchField } from "../intelligence/GraphControls";
import { referenceTarget } from "../intelligence/inspectTargets";
import { CitationNetwork } from "./CitationNetwork";
import { CoverageStrip } from "./CoverageStrip";
import { CopyButton, ReferenceCard } from "./ReferenceCard";

type Mode = "library" | "network";
type Sort = "newest" | "oldest" | "key";

export function LiteratureExplorerView() {
  const { references, inspect, inspectorTarget, loading, error, refreshAll } = useWorkspace();
  const [mode, setMode] = useState<Mode>("library");
  const [query, setQuery] = useState("");
  const [focusRequest, setFocusRequest] = useState(0);
  const [topic, setTopic] = useState<string | null>(null);
  const [sort, setSort] = useState<Sort>("newest");
  const [expanded, setExpanded] = useState<Set<string>>(new Set());

  const topics = useMemo(() => groupByTopic(references), [references]);
  const inTopic = useMemo(
    () => (topic ? references.filter((r) => r.topic === topic) : references),
    [references, topic]
  );
  const results = useMemo(() => {
    const terms = query.trim().toLowerCase().split(/\s+/).filter(Boolean);
    const found = inTopic.filter((r) => {
      const text = `${r.key} ${r.title} ${r.authors} ${r.venue} ${r.year} ${r.topic} ${topicLabel(r.topic)} ${r.supports} ${r.doi} ${r.abstract ?? ""}`.toLowerCase();
      return terms.every((t) => text.includes(t));
    });
    return found.sort((a, b) => {
      if (sort === "key") return a.key.localeCompare(b.key);
      const diff = Number(b.year) - Number(a.year);
      return (sort === "newest" ? diff : -diff) || a.key.localeCompare(b.key);
    });
  }, [inTopic, query, sort]);

  if (references.length === 0) {
    if (loading) return <LoadingState label="Loading verified references…" />;
    if (error) return <ErrorState message={error} onRetry={() => void refreshAll()} />;
    return (
      <EmptyState
        icon={<BookOpen className="h-4.5 w-4.5" />}
        title="No verified references"
        description="The bridge returned no rows from evidence/reference_registry.csv."
      />
    );
  }

  const toggleAbstract = (key: string) =>
    setExpanded((prev) => {
      const next = new Set(prev);
      if (!next.delete(key)) next.add(key);
      return next;
    });
  const clearFilters = () => {
    setQuery("");
    setTopic(null);
  };

  return (
    <div className="flex h-full flex-col">
      <div className="shrink-0 space-y-2 border-b border-line bg-surface px-3 py-2">
        <div className="flex flex-wrap items-center gap-2">
          <SegmentedControl<Mode>
            value={mode}
            onChange={setMode}
            options={[
              { value: "library", label: "Verified Library & Coverage", count: references.length },
              { value: "network", label: "Citation Network Graph" },
            ]}
          />
          <SearchField
            value={query}
            onChange={setQuery}
            onSubmit={() => setFocusRequest((n) => n + 1)}
            placeholder={mode === "library" ? "Search titles, authors, abstracts" : "Search the network, Enter to zoom"}
            resultLabel={mode === "library" ? `${results.length} found` : undefined}
            className="min-w-48 flex-1"
          />
          {mode === "library" && (
            <>
              <select
                aria-label="Sort references"
                value={sort}
                onChange={(e) => setSort(e.target.value as Sort)}
                className="h-7.5 cursor-pointer rounded-lg border border-line bg-panel px-2 text-[11px] text-ink"
              >
                <option value="newest">Newest first</option>
                <option value="oldest">Oldest first</option>
                <option value="key">Citation key</option>
              </select>
              <CopyButton
                text={results.map((r) => r.bibtex).filter(Boolean).join("\n\n")}
                label={`Copy ${results.length} BibTeX`}
              />
            </>
          )}
        </div>
        <div className="flex flex-wrap items-center gap-1.5" role="group" aria-label="Topic filter">
          <FilterPill active={topic === null} onClick={() => setTopic(null)} count={references.length}>
            All topics
          </FilterPill>
          {topics.map(([t, refs]) => (
            <FilterPill key={t} active={topic === t} onClick={() => setTopic(t)} count={refs.length}>
              {topicLabel(t)}
            </FilterPill>
          ))}
        </div>
      </div>

      <div className="min-h-0 flex-1">
        {mode === "network" ? (
          <CitationNetwork references={inTopic} query={query} focusRequest={focusRequest} />
        ) : results.length === 0 ? (
          <EmptyState
            title="No matching references"
            description="No verified paper matches this search and topic."
            action={<Button onClick={clearFilters}>Clear filters</Button>}
          />
        ) : (
          <div className="h-full overflow-y-auto">
            {results.map((r) => (
              <ReferenceCard
                key={r.key}
                reference={r}
                selected={inspectorTarget?.kind === "reference" && inspectorTarget.id === r.key}
                expanded={expanded.has(r.key)}
                onToggleAbstract={() => toggleAbstract(r.key)}
                onInspect={() => inspect(referenceTarget(r))}
                onTopic={() => setTopic(r.topic)}
              />
            ))}
          </div>
        )}
      </div>

      <CoverageStrip key={mode} defaultOpen={mode === "library"} references={references} topic={topic} onTopic={setTopic} />
    </div>
  );
}
