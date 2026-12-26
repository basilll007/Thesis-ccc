import type {
  ClaimRecord,
  EvidenceGapItem,
  FigureRecord,
  InspectorTarget,
  MindMapWorkstream,
  ReferenceRecord,
} from "@/types/research";
import { GAP_CATEGORY, gapTitle, isExcluded, topicLabel } from "./evidenceLinks";

export const claimTarget = (c: ClaimRecord): InspectorTarget => ({
  kind: "claim",
  id: c.claim_id,
  title: c.claim_text,
  subtitle: isExcluded(c)
    ? "DO NOT CITE. Quarantined and excluded from the manuscript."
    : `${c.claim_type} · ${c.dataset_id}`,
  data: c,
});

export const referenceTarget = (r: ReferenceRecord): InspectorTarget => ({
  kind: "reference",
  id: r.key,
  title: r.title,
  subtitle: `${r.venue} · ${r.year}`,
  data: r,
});

export const figureTarget = (f: FigureRecord): InspectorTarget => ({
  kind: "figure",
  id: f.figure_id,
  title: f.caption.split(". ")[0],
  subtitle: f.original_path,
  data: f,
});

export const workstreamTarget = (w: MindMapWorkstream): InspectorTarget => ({
  kind: "workstream",
  id: w.id,
  title: w.title,
  subtitle: w.dataset,
  data: w,
});

export const gapTarget = (g: EvidenceGapItem): InspectorTarget => ({
  kind: "gap",
  id: `Gap ${g.id}`,
  title: gapTitle(g),
  subtitle: GAP_CATEGORY[g.category].label,
  data: g,
});

/** Topics are not records of their own, so the inspector shows the registry rows behind one. */
export const topicTarget = (topic: string, refs: ReferenceRecord[]): InspectorTarget => ({
  kind: "file",
  id: "reference_registry.csv",
  title: `Topic: ${topicLabel(topic)}`,
  subtitle: `${refs.length} verified ${refs.length === 1 ? "paper" : "papers"} tagged ${topic}`,
  data: refs.map((r) => ({ key: r.key, title: r.title, doi: r.doi, supports: r.supports })),
});
