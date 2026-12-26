import { describe, expect, it } from "vitest";
import { parseCriticismMateriality, parseExperimentPortfolio, parseStopReasons } from "./stoppingCriteria";

describe("stoppingCriteria parsers match live backend schemas verbatim", () => {
  it("parses stop_reasons.json object keys verbatim", () => {
    const raw = {
      literature: "Stopped literature search after 48 planned queries covered all 5 workstreams.",
      criticism: "Withheld 4 immaterial comments that do not alter any claim or unit of inference.",
      experiments: "Stopped after recommending 2 low-cost sensitivity checks; 3 deferred and 2 blocked.",
    };
    const parsed = parseStopReasons(raw);
    expect(parsed.literature).toBe(raw.literature);
    expect(parsed.criticism).toBe(raw.criticism);
    expect(parsed.experiments).toBe(raw.experiments);
    expect(parsed.framing).toBeUndefined();
  });

  it("splits missing_experiments.json by status (recommended/deferred/blocked) with verbatim why and stop_reasons.experiments", () => {
    const rows = [
      { id: "R2", experiment: "Plant regional gradients at 50, 100 and 400 um", status: "recommended", why: "Directly tests M4 at low compute cost.", priority: 3.0 },
      { id: "R5", experiment: "Spillover-aware re-estimation", status: "deferred", why: "Deferred until a validated spillover model exists.", priority: 0.375 },
      { id: "R7", experiment: "Protein or functional confirmation", status: "blocked", why: "Requires wet-lab experiments outside this computational study.", priority: 0.062 },
    ];
    const stopReasons = {
      experiments: "Stopped recommending experiments after 2 sensitivity checks; remaining items are deferred or blocked.",
    };
    const parsed = parseExperimentPortfolio(rows, stopReasons);
    expect(parsed.hasStatusSplit).toBe(true);
    expect(parsed.stopReason).toBe(stopReasons.experiments);
    expect(parsed.recommended).toHaveLength(1);
    expect(parsed.deferred).toHaveLength(1);
    expect(parsed.blocked).toHaveLength(1);
    expect(parsed.deferred[0].why).toBe("Deferred until a validated spillover model exists.");
    expect(parsed.blocked[0].why).toBe("Requires wet-lab experiments outside this computational study.");
  });

  it("splits criticisms.json by shown boolean, counts withheld items, and preserves withheld sentence + stop_reasons.criticism verbatim", () => {
    const rows = [
      { id: "B1", severity: "high", problem: "Proximity is not communication.", shown: true, withheld: "" },
      { id: "S9", severity: "low", problem: "Minor phrasing preference.", shown: false, withheld: "Does not affect evidence or statistical validity." },
      { id: "S10", severity: "low", problem: "Duplicate caveat.", shown: false, withheld: "Already covered by M1." },
    ];
    const stopReasons = {
      criticism: "Kept 1 material criticism and withheld 2 immaterial items.",
    };
    const parsed = parseCriticismMateriality(rows, stopReasons);
    expect(parsed.hasMaterialitySplit).toBe(true);
    expect(parsed.stopReason).toBe(stopReasons.criticism);
    expect(parsed.shownCount).toBe(1);
    expect(parsed.withheldCount).toBe(2);
    expect(parsed.withheld[0].withheld).toBe("Does not affect evidence or statistical validity.");
  });
});
