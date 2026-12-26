# Manuscript pipeline for PLOS Computational Biology

Builds a manuscript whose every number is traceable to a thesis artifact. Writing is done by Gemini through an adapted PaperOrchestra; what may be written is decided here, not by the model.

```
scripts/claims.py          claims whose numbers are rendered from artifacts at run time
scripts/collect_evidence.py  -> evidence/, raw_materials/experimental_log.md
scripts/validate_evidence.py re-derives every claim; records author approval
scripts/validate_references.py Crossref + Europe PMC verification -> verified_references.bib
scripts/run_manuscript.py    metered, resumable launcher with a spend cap
scripts/check_manuscript.py  PLOS format and evidence checks on the output
scripts/bootstrap.py         set up or verify this pipeline on a new machine
config/                      two run profiles, prices, and the agent prompts
templates/plos/              PLOS v3.8 template with author-owned blocks marked
raw_materials/               hand-written sources; experimental_log.md is generated
runs/                        one directory per run; never overwritten
reviews/, submission/        readiness assessments and submission drafts
tests/                       offline tests with a deliberately misbehaving stub model
```

## Usage
```
cd publication/scripts
python validate_references.py && python collect_evidence.py && python validate_evidence.py
python validate_evidence.py --approve C01 C02 --by "A. Author"      # authors only
python run_manuscript.py --config manuscript                         # preflight + cost estimate
python run_manuscript.py --config development --backend stub --execute   # offline, free
python run_manuscript.py --config manuscript --execute --max-usd 6
python check_manuscript.py runs/v001/<run>/manuscript/manuscript.tex
```
Without `--execute` nothing is sent anywhere. A paid run needs a key, confirmation of the paid tier, authorisation to disclose the materials, author approval for every claim, and `--max-usd`.

## Guarantees
Numbers are rendered from artifacts, so wording cannot drift from the data; approval is tied to the exact text and lapses if it changes. Claims marked `exclude` never reach the model. The author block, declarations and acknowledgments are restored after every model call. A revision is accepted only if it compiles, introduces no untraceable number and removes no `[PENDING]` marker, never because a reviewer score rose. Spending is capped before each call.
