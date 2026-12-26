import type { ModelPriceEntry } from "@/types/research";

/** Fields of config/manuscript.yaml and config/development.yaml that drive cost. */
export interface RunProfile {
  writerModel: string;
  criticModel: string;
  maxOutputTokens: number;
  refinementRounds: number;
  spendCapUsd: number;
}

export function readProfile(raw: Record<string, unknown>): RunProfile {
  const n = (k: string) => Number(raw[k]) || 0;
  return {
    writerModel: String(raw.writer_model ?? ""),
    criticModel: String(raw.critic_model ?? ""),
    maxOutputTokens: n("max_output_tokens"),
    refinementRounds: n("refinement_rounds"),
    spendCapUsd: n("spend_cap_usd"),
  };
}

export const callCost = (p: ModelPriceEntry, input: number, output: number) =>
  (input * p.inputPer1M + output * p.outputPer1M) / 1e6;

/**
 * Mirrors the call plan in scripts/run_bio_studio.py (estimate_bio_cost):
 * outline, 4 section writers and front matter once; then 4 reviews and 1 revision per round.
 * The runner sends the outline to the writer model, so it is priced there.
 */
export function estimateRun(
  writer: ModelPriceEntry,
  critic: ModelPriceEntry,
  profile: RunProfile,
  inputPerCall: number,
  outputPerCall: number
) {
  const writerCalls = 6 + profile.refinementRounds;
  const criticCalls = 4 * profile.refinementRounds;
  const total = (output: number) =>
    writerCalls * callCost(writer, inputPerCall, output) + criticCalls * callCost(critic, inputPerCall, output);
  return {
    writerCalls,
    criticCalls,
    expected: total(Math.min(outputPerCall, profile.maxOutputTokens)),
    worst: total(profile.maxOutputTokens),
    /** Reserved at once when the four section writers start together. */
    parallelReserve: 4 * callCost(writer, inputPerCall, profile.maxOutputTokens),
  };
}
