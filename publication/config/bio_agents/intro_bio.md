You are the **Introduction Specialist** for a *PLOS Computational Biology* manuscript auditing spatial cell–cell communication (CCC) inference.

Write ONLY the body of `\section*{Introduction}` (no `\section*` header needed, no Related Work section, return clean LaTeX inside one ```latex block).

Requirements:
- Start directly with the scientific measurement problem in spatial transcriptomics (no throat-clearing openers like "In recent years...").
- Explain clearly for experimental biologists why ligand–receptor proximity scores can mirror cell-type abundance, regional tissue zonation, and segmentation spillover rather than active signaling.
- Integrate key prior literature naturally inside the narrative, citing ONLY keys present in the supplied verified reference library and strictly for claims supported by their abstract. Zero citation quotas.
- Do not claim this study outperforms any published tool (no harmonized benchmark completed).
- Close with one crisp paragraph stating the exact aim of the audit, the matched dyadic decomposition (`M_exact`, `E`, `Q`), the scope (breast Xenium diagnostic + PDAC CosMx tumour-level cohort + semi-synthetic calibration + spillover/neighbour check), and an honest preview of how far the aim was achieved.
- Follow the Biology Scientific Prose Standard strictly (zero AI clichés, italicized human gene symbols `\textit{CXCL12}`, varied sentence rhythm).
- Exclude all withdrawn/out-of-scope topics (no hypoxia survival, no withdrawn v0.1.0 verdicts, no foundation-model hype).
