# Instructions for AI assistants working in publication/

## 0. Before you change anything here, prove the pipeline is ready

Run this first, every session, before editing a file, answering a question about this folder, or
planning work in it:

```
python publication/scripts/bootstrap.py --check
```

It verifies, in order: the pinned PaperOrchestra checkout is present, at commit
`93a0d18f4d099aacf786c329e274f2c50777243f`, and unmodified; its agents actually import and its CLI
runs; the Python dependencies are installed; pdflatex compiles the PLOS package set; the thesis
artifacts and the pinned history the claims read are present; every configured model has a recorded
price; and all 18 claims still re-derive from their artifacts.

- It prints `READY` and exits 0, or `NOT READY` with one line per problem and the command that fixes it.
- **If it says NOT READY, stop and fix the listed problems first.** Do not edit files, do not work
  around a failing check, and do not disable a check to make it pass. A failing check means the thing
  it guards is actually broken: the evidence check failing means reported numbers no longer match the
  data, and the price check failing means the spend cap can be bypassed.
- If PaperOrchestra is missing, run `python publication/scripts/bootstrap.py` (no `--check`) to clone
  it at the pinned commit and install dependencies. It never installs TeX and never touches
  credentials; for those, follow SETUP.md.
- `no .env` is a note, not a failure. It only blocks a paid run.
- Re-run it after changing anything in `scripts/`, `config/` or `templates/`, and before any paid run.

Never "fix" a check by editing the check. Fix the cause.

## 1. Evidence rules

1. Never write a result that is not in `evidence/claims_evidence_matrix.csv`. Do not compute a number
   and put it in the manuscript: add it to `scripts/claims.py`, where it is rendered from its artifact,
   and rerun `collect_evidence.py`.
2. Never record author approval. `validate_evidence.py --approve` is for a human author.
3. Never invent authors, affiliations, funding, ethics approvals or acknowledgments; leave
   `[PENDING ...]` markers alone.
4. Never remove or weaken a limitation, and never describe a non-significant result as absence of an effect.
5. Claims whose `manuscript_use` is `exclude` are withdrawn or out of scope. Do not reinstate them:
   C17 (hypoxia survival, overlapping cohorts) and C18 (nearest-neighbour defect) are known-wrong.
6. Do not make a comparative or superiority claim about any published tool: no harmonised benchmark
   has been completed.

## 2. Safety rules

7. Do not send anything to an external API without the user's explicit approval of a spending limit,
   and never send `Papers/` (submissions under review elsewhere) or raw patient-level data.
8. Never ask for, accept, echo, log or store an API key. Keys belong in `publication/.env`, written by
   the user with an editor. If the user pastes one into the conversation, tell them to rotate it.
9. Do not modify `paper-orchestra/`; adapt it at run time in `scripts/run_manuscript.py` and record the
   change in `audit/paper_orchestra_adaptations.md`.
10. Do not edit files outside `publication/`, and do not overwrite a previous run directory.

## 3. Repository facts

11. All work is on `main`. Branches were archived as tags on 2026-12-25; do not reference a branch name.
    Reference history by immutable commit SHA, which a full clone of `main` contains.
12. `raw_materials/experimental_log.md` and `approved_claims.md` are generated. Edit the sources instead.
13. The repository is public. Treat anything committed here as published.
