# Instructions for AI assistants working in publication/

This directory produces a manuscript for peer review. The rules below are not style preferences.

1. Never write a result that is not in `evidence/claims_evidence_matrix.csv`. Do not compute a number and put it in the manuscript: add it to `scripts/claims.py`, where it is rendered from its artifact, and rerun `collect_evidence.py`.
2. Never record author approval. `validate_evidence.py --approve` is for a human author.
3. Never invent authors, affiliations, funding, ethics approvals or acknowledgments; leave `[PENDING ...]` markers alone.
4. Never remove or weaken a limitation, and never describe a non-significant result as absence of an effect.
5. Claims whose `manuscript_use` is `exclude` are withdrawn or out of scope. Do not reinstate them: C17 (hypoxia survival, overlapping cohorts) and C18 (nearest-neighbour defect) are known-wrong.
6. Do not send anything to an external API without the user's explicit approval of a spending limit, and never send `Papers/` (submissions under review elsewhere) or raw patient-level data.
7. Do not make a comparative or superiority claim about any published tool: no harmonised benchmark has been completed.
8. Do not modify `paper-orchestra/`; adapt it at run time in `scripts/run_manuscript.py` and record the change in `audit/paper_orchestra_adaptations.md`.
9. Do not edit files outside `publication/`, and do not overwrite a previous run directory.
10. `raw_materials/experimental_log.md` and `approved_claims.md` are generated. Edit the sources instead.
