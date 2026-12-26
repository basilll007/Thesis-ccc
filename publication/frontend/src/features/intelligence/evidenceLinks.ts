import type {
  ClaimRecord,
  EvidenceGapItem,
  FigureRecord,
  MindMapWorkstream,
  ReferenceRecord,
} from "@/types/research";

/**
 * The evidence layer records claim → workstream links, but no paper → claim or gap → claim links.
 * The links here are derived from a term both records contain. They are navigation aids, drawn
 * dashed and labelled "shared term", and must never be presented as support or as a citation.
 */
interface TermRule {
  label: string;
  left: RegExp;
  right: RegExp;
}

const REFERENCE_CLAIM_RULES: TermRule[] = [
  { label: "Xenium", left: /xenium/i, right: /xenium/i },
  { label: "CosMx", left: /cosmx/i, right: /cosmx/i },
  { label: "BH / FDR", left: /\bFDR\b/, right: /\bBH\b/ },
  { label: "add-one p", left: /add-one/i, right: /add-one/i },
  { label: "segmentation", left: /segmentation/i, right: /segmentation/i },
];

const REFERENCE_GAP_TERMS = ["Squidpy", "COMMOT", "SpatialDM", "LIANA+", "hypoxia"];

const GAP_CLAIM_TERMS = ["pre-registered primary null", "GSE28735", "v0.1.0"];

const has = (text: string, term: string) => text.toLowerCase().includes(term.toLowerCase());

export function isExcluded(claim: ClaimRecord) {
  return claim.manuscript_use === "exclude";
}

export function referenceClaimTerms(ref: ReferenceRecord, claim: ClaimRecord): string[] {
  const claimText = `${claim.dataset_id} ${claim.statistical_test} ${claim.claim_text}`;
  return REFERENCE_CLAIM_RULES.filter(
    (r) => r.left.test(ref.supports) && r.right.test(claimText)
  ).map((r) => r.label);
}

export function referenceGapTerms(ref: ReferenceRecord, gap: EvidenceGapItem): string[] {
  const text = gapText(gap);
  return REFERENCE_GAP_TERMS.filter((t) => has(ref.supports, t) && has(text, t));
}

export function gapClaimTerms(gap: EvidenceGapItem, claim: ClaimRecord): string[] {
  const text = gapText(gap);
  const claimText = `${claim.claim_text} ${claim.dataset_id} ${claim.uncertainty}`;
  return GAP_CLAIM_TERMS.filter((t) => has(text, t) && has(claimText, t));
}

export function gapWorkstreamTerms(gap: EvidenceGapItem, ws: MindMapWorkstream): string[] {
  return ["breast"].filter((t) => has(gapText(gap), t) && has(ws.title, t));
}

export type FigureLink = "same artifact" | "same results directory" | null;

/** Figures record the file they were drawn from; claims record the file they re-derive from. */
export function figureClaimLink(fig: FigureRecord, claim: ClaimRecord): FigureLink {
  if (!fig.data_source || !claim.evidence_artifact) return null;
  if (fig.data_source === claim.evidence_artifact) return "same artifact";
  const dir = (p: string) => p.split("/").slice(0, -1).join("/");
  return dir(fig.data_source) === dir(claim.evidence_artifact) ? "same results directory" : null;
}

/** Exact artifact matches win; the directory is only a fallback. */
export function claimsForFigure(fig: FigureRecord, claims: ClaimRecord[]) {
  const links = claims
    .map((claim) => ({ claim, link: figureClaimLink(fig, claim) }))
    .filter((l) => l.link !== null);
  const exact = links.filter((l) => l.link === "same artifact");
  return exact.length > 0 ? exact : links;
}

/** Some register entries run the title straight into the detail (", from a file 10x …"). */
export function gapText(gap: EvidenceGapItem): string {
  const detail = gap.detail.replace(/`/g, "").trim();
  if (/^Gap #\d+$/.test(gap.title)) return detail;
  if (/^[,;]/.test(detail)) return `${gap.title}${detail}`;
  if (/^[a-z]/.test(detail)) return `${gap.title} ${detail}`;
  return `${gap.title}. ${detail}`;
}

export function gapTitle(gap: EvidenceGapItem): string {
  const detail = gap.detail.trim();
  // "Figures" + "carry baked-in titles …" only makes sense as one sentence.
  const needsDetail = /^Gap #\d+$/.test(gap.title) || /^[a-z]/.test(detail);
  return needsDetail ? gapText(gap).split(/(?<=\.)\s/)[0] : gap.title;
}

/** What the title leaves out, for showing beneath it. */
export function gapDetail(gap: EvidenceGapItem): string {
  return gapText(gap).slice(gapTitle(gap).length).replace(/^[\s.,;]+/, "");
}

export const GAP_CATEGORY: Record<
  EvidenceGapItem["category"],
  { label: string; tone: "warning" | "danger" | "neutral" }
> = {
  blocking_scope: { label: "Blocks submission", tone: "danger" },
  blocking_wider: { label: "Limits wider claims", tone: "warning" },
  withdrawn_defect: { label: "Withdrawn defect", tone: "neutral" },
};

const TOPIC_LABELS: Record<string, string> = {
  ccc_method: "CCC methods",
  ccc_review: "CCC reviews",
  ccc_benchmark: "CCC benchmarks",
  spatial_ccc: "Spatial CCC",
  spatial_model: "Spatial models",
  spatial_tool: "Spatial tools",
  platform: "Platforms",
  artefact: "Artefacts",
  statistics: "Statistics",
  foundation_model: "Foundation models",
  method: "General methods",
  pdac_hypoxia: "PDAC hypoxia",
};

export function topicLabel(topic: string) {
  return TOPIC_LABELS[topic] ?? topic.replace(/_/g, " ");
}

export function groupByTopic(references: ReferenceRecord[]) {
  const map = new Map<string, ReferenceRecord[]>();
  for (const r of references) map.set(r.topic, [...(map.get(r.topic) ?? []), r]);
  return [...map.entries()].sort((a, b) => b[1].length - a[1].length || a[0].localeCompare(b[0]));
}
