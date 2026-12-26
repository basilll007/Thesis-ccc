# Register of AI use

For the PLOS disclosure (tool, how used, what it affected, how it was checked). AI systems are not authors. Nothing here conceals AI involvement.

## In the research itself (AI as method)
| Tool | Where | Purpose | Validation |
|---|---|---|---|
| scGPT (whole-human checkpoint) | `results/embedding_baseline/` | Cell embeddings compared with principal components | Negative result: principal components scored higher on silhouette (0.148 against 0.136). Not used for any manuscript claim |
| CellGemma | `experiments/cellgemma/` | Panel compatibility audit | Found incompatible with these panels; excluded |
| Gradient-boosted trees, graph neural networks | `model_dev/` | Predicting cell state from neighbourhood | Tumour-grouped cross-validation with bootstrap intervals; claims C13 and E15 |
| Large language model agents | `results/chain/`, PhantomBench work | Agent claim-verification experiments | Out of scope for this manuscript |

## In writing and code (AI as assistant)
| Tool | Date | Purpose | What it affected | Validation |
|---|---|---|---|---|
| Claude (Opus 5.5, Opus 5.6, Fable 5.1, Sonnet 5 via Claude Code) | 2026-09-08 to 2026-12-25 | Analysis code, documentation, this pipeline | 139 commits record co-authorship; see `git log` | Unit tests (22 + 7 + 10 offline), independent re-derivation of every claim from its artifacts, and a reproduced defect report on `framework/` |
| Devin | one commit | Code assistance | Recorded in the commit trailer | Reviewed in the same history |
| Codex | mentioned in `docs/PDAC_PROGRESS_LOG.md` | Code assistance | [PENDING: authors to confirm scope and date] | [PENDING] |
| Gemini via PaperOrchestra | not yet run | Drafting manuscript prose | Would affect prose only; numbers come from `evidence/claims_evidence_matrix.csv` | Every number checked against the evidence layer; LaTeX compiled; `check_manuscript.py` run; authors read every sentence |
| Gemini grounded search | disabled | - | - | Switched off: grounded prompts are retained for 30 days and references are verified against Crossref and Europe PMC instead |

## Not used
NotebookLM, ChatGPT, Antigravity and image-generation models were not used for this manuscript. If any was used earlier, the authors must add it here before submission.

## Figures
No figure was generated or altered by a generative model. Plotting is disabled in both run profiles and refused by preflight. Every figure comes from a deterministic script named in `evidence/figure_manifest.csv`.

## Statement for the Methods section (draft)
"Large language models assisted this work in two ways. Analysis code and documentation were written with assistance from Anthropic's Claude (models Opus 5.5, Opus 5.6, Fable 5.1 and Sonnet 5) and, in one commit, Devin; all such code is public, and the results it produces were verified by unit tests and by re-deriving each reported value from its stored artifact. Manuscript prose was drafted with Google's Gemini (gemini-3.1-pro-preview) through an adapted version of PaperOrchestra; the model received only a machine-generated evidence log, and an automated check confirmed that every numerical value in the manuscript appears in that log. No figure was produced or modified by a generative model. The authors verified every statement and are responsible for the content."
