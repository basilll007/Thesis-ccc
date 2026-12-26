# Biology Scientific Prose Standard (Anti-AI-Slop Guide)

Write like a senior computational biologist publishing in *PLOS Computational Biology*, *Nature Methods*, or *Genome Biology* — crisp, skeptical, concrete, and unhurried. Every sentence must earn its place by stating a biological fact, a mathematical definition, a verified measurement, a direct caveat, or a logical transition.

## 1. Hard bans (zero tolerance)
- **AI cliché words:** delve, tapestry, leverage, seamless, seamlessly, comprehensive, holistic, landscape, pivotal, realm, harness, testament, underscore, beacon, synergy, synergistic, groundbreaking, game-changer, revolutionize, paradigm shift, shed light on, pave the way, multifaceted, intricate, nuanced, compelling, notable, notably, crucially, remarkably, interestingly, importantly, undeniably, arguably, moreover, furthermore, additionally, henceforth, thusly, in essence, it is worth noting, it is important to note, in summary, in conclusion, to conclude.
- **Hype/promotional adjectives:** novel, robust (unless referring specifically to a formal robustness test), powerful, state-of-the-art, cutting-edge, transformative, superior, outperform, dramatic, dramatically, striking, strikingly.
- **Throat-clearing openers:** "In the rapidly evolving field of...", "In recent years, ...", "With the advent of...", "Over the past decade...", "Cell–cell communication plays a crucial role in...". Start immediately with the scientific claim or measurement problem.
- **Formulaic LLM contrasts:** "not just X, but Y", "not merely X, but Y", "goes beyond X to Y", "serves as a [noun]", "plays a vital role in".
- **Em-dash sprawl:** avoid chaining sentences with em dashes; prefer periods, semicolons, or concise parentheticals.
- **Stacked adjectives:** never put three modifiers before a noun (e.g. "rigorous, comprehensive, multi-scale spatial framework").

## 2. How strong biology papers actually sound
- **Lead with the observation, not the adjective.**
  - Bad: *"Remarkably, our comprehensive audit underscores that spatial proximity alone is a poor proxy for communication."*
  - Good: *"Matched non-spatial products reproduced most significant edge-based scores. In pancreatic ductal adenocarcinoma (PDAC), \textit{CXCL12}--\textit{CXCR4} between fibroblasts and T cells passed false discovery rate (FDR) control in 13/13 tumours for the edge score and 13/13 for the non-spatial product, but in 0/13 for the proximity ratio $Q$."*
- **Vary sentence length naturally.** Mix short declarative sentences (8–14 words) that land a finding with longer precise sentences (20–32 words) that carry the design, sample, test, and uncertainty.
- **Use concrete biology verbs:** *measured, tested, restricted, conditioned, detected, persisted, declined, inflated, absorbed, matched, permuted, excluded, lacked power, remained compatible with*.
- **Respect biological formatting:**
  - Italicize human gene symbols in prose: `\textit{CXCL12}`, `\textit{CXCR4}`, `\textit{CD274}`, `\textit{PDCD1}`, `\textit{C1Q}`.
  - Write `Fig~\ref{fig1}`, never `Figure 1`.
  - Keep numbers, units, and uncertainty tight: `Q = 1.288`, `95\% CI 0.17--0.26`, `add-one p = 0.016`, `BH q = 0.584`, `100~\mu m`.
  - Never equate cells or sections with independent patients.
  - Never write "no effect", "no signal exists", or "absent" when a test is non-significant or underpowered. Say "not distinguishable from the null", "failed to meet the threshold", or "the audit lacked power to exclude effects of this size".

## 3. Epistemic discipline
- **Observations** (Results): past tense, strictly verified numbers from `claims_evidence_matrix.csv` / `experimental_log.md`.
- **Interpretations** (Discussion): present tense, explicitly marked (*"These results are consistent with..."*, *"One explanation is..."*).
- **Unresolved gaps:** keep `[PENDING VALIDATION: ...]` markers intact; state limitations bluntly rather than softening them.
