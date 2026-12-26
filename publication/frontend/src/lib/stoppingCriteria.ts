/**
 * Parsers for live intelligence stopping-criteria artifacts:
 * - `stop_reasons.json`: `{ literature?, criticism?, experiments?, framing? }`
 * - `missing_experiments.json`: array of rows with `status: "recommended" | "deferred" | "blocked"` and `why: string`
 * - `criticisms.json`: array of rows with `shown: boolean` and `withheld: string` ("" when shown)
 *
 * Strictly preserves backend sentences verbatim — never paraphrases or invents reasons.
 */

export interface StopReasonsMap {
  literature?: string;
  criticism?: string;
  experiments?: string;
  framing?: string;
}

export interface PortfolioExperimentItem {
  id: string;
  experiment: string;
  unlocks?: string;
  effort?: string;
  blocker?: string;
  addresses?: string[];
  priority?: number;
  status?: "recommended" | "deferred" | "blocked" | string;
  why?: string;
}

export interface ExperimentPortfolioView {
  hasStatusSplit: boolean;
  stopReason: string | null;
  recommended: PortfolioExperimentItem[];
  deferred: PortfolioExperimentItem[];
  blocked: PortfolioExperimentItem[];
  unclassified: PortfolioExperimentItem[];
}

export interface EngineCriticismItem {
  id: string;
  severity?: string;
  category?: string;
  problem: string;
  evidence?: string[];
  resolution?: string;
  fix_by?: string;
  raised_by?: string;
  shown: boolean;
  withheld: string;
}

export interface CriticismMaterialityView {
  hasMaterialitySplit: boolean;
  stopReason: string | null;
  shownCount: number;
  withheldCount: number;
  shown: EngineCriticismItem[];
  withheld: EngineCriticismItem[];
}

export function parseStopReasons(raw: unknown): StopReasonsMap {
  if (!raw || typeof raw !== "object" || Array.isArray(raw)) return {};
  const obj = raw as Record<string, unknown>;
  const out: StopReasonsMap = {};
  for (const key of ["literature", "criticism", "experiments", "framing"] as const) {
    const val = obj[key];
    if (typeof val === "string" && val.trim().length > 0) {
      out[key] = val;
    }
  }
  return out;
}

function normalizeExperimentItem(raw: any, idx: number): PortfolioExperimentItem {
  return {
    id: String(raw?.id ?? raw?.experiment_id ?? `EXP-${idx + 1}`),
    experiment: String(raw?.experiment ?? raw?.description ?? raw?.title ?? ""),
    unlocks: typeof raw?.unlocks === "string" ? raw.unlocks : undefined,
    effort: typeof raw?.effort === "string" ? raw.effort : undefined,
    blocker: typeof raw?.blocker === "string" ? raw.blocker : undefined,
    addresses: Array.isArray(raw?.addresses) ? raw.addresses.map(String) : undefined,
    priority: typeof raw?.priority === "number" ? raw.priority : undefined,
    status: typeof raw?.status === "string" ? raw.status : undefined,
    why: typeof raw?.why === "string" && raw.why.trim().length > 0 ? raw.why : undefined,
  };
}

export function parseExperimentPortfolio(
  rawExperiments: unknown,
  rawStopReasons?: unknown
): ExperimentPortfolioView {
  const stopReasons = parseStopReasons(rawStopReasons);
  const stopReason = stopReasons.experiments ?? null;

  if (!Array.isArray(rawExperiments)) {
    return {
      hasStatusSplit: false,
      stopReason,
      recommended: [],
      deferred: [],
      blocked: [],
      unclassified: [],
    };
  }

  const recommended: PortfolioExperimentItem[] = [];
  const deferred: PortfolioExperimentItem[] = [];
  const blocked: PortfolioExperimentItem[] = [];
  const unclassified: PortfolioExperimentItem[] = [];

  for (let i = 0; i < rawExperiments.length; i++) {
    const item = normalizeExperimentItem(rawExperiments[i], i);
    const st = (item.status ?? "").toLowerCase();
    if (st === "recommended") {
      recommended.push(item);
    } else if (st === "deferred") {
      deferred.push(item);
    } else if (st === "blocked") {
      blocked.push(item);
    } else {
      unclassified.push(item);
    }
  }

  return {
    hasStatusSplit: recommended.length > 0 || deferred.length > 0 || blocked.length > 0,
    stopReason,
    recommended,
    deferred,
    blocked,
    unclassified,
  };
}

export function parseCriticismMateriality(
  rawCriticisms: unknown,
  rawStopReasons?: unknown
): CriticismMaterialityView {
  const stopReasons = parseStopReasons(rawStopReasons);
  const stopReason = stopReasons.criticism ?? null;

  if (!Array.isArray(rawCriticisms)) {
    return {
      hasMaterialitySplit: false,
      stopReason,
      shownCount: 0,
      withheldCount: 0,
      shown: [],
      withheld: [],
    };
  }

  const shown: EngineCriticismItem[] = [];
  const withheld: EngineCriticismItem[] = [];
  let hasExplicitShownField = false;

  for (let i = 0; i < rawCriticisms.length; i++) {
    const r = rawCriticisms[i] as Record<string, any>;
    if (typeof r?.shown === "boolean") hasExplicitShownField = true;
    const isShown = typeof r?.shown === "boolean" ? r.shown : true;
    const withheldText = typeof r?.withheld === "string" ? r.withheld : "";
    const item: EngineCriticismItem = {
      id: String(r?.id ?? `C-${i + 1}`),
      severity: typeof r?.severity === "string" ? r.severity : undefined,
      category: typeof r?.category === "string" ? r.category : undefined,
      problem: String(r?.problem ?? ""),
      evidence: Array.isArray(r?.evidence) ? r.evidence.map(String) : undefined,
      resolution: typeof r?.resolution === "string" ? r.resolution : undefined,
      fix_by: typeof r?.fix_by === "string" ? r.fix_by : undefined,
      raised_by: typeof r?.raised_by === "string" ? r.raised_by : undefined,
      shown: isShown,
      withheld: withheldText,
    };

    if (isShown) {
      shown.push(item);
    } else {
      withheld.push(item);
    }
  }

  return {
    hasMaterialitySplit: hasExplicitShownField || withheld.length > 0,
    stopReason,
    shownCount: shown.length,
    withheldCount: withheld.length,
    shown,
    withheld,
  };
}
