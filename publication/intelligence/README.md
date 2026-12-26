# Scientific intelligence engine

Reads the thesis repository, searches the literature, criticises the evidence and proposes a framing for PLOS Computational Biology. It stops for the author's decision. It does not write the manuscript.

```
scan -> analyse folders in parallel -> roll up -> plan searches -> search in parallel -> assess --+-> verify citations
                                                       ^------------- topics still thin ----------+
-> score experiments -> criticise and build graph -> frame -> evidence gate and review --+-> dossier -> AUTHOR -> publish
                                                       ^---------- objections -----------+             (revise -> frame)
```

## Use, from publication/
```
.venv/bin/python -m intelligence run                              # free: no model; searches the literature
.venv/bin/python -m intelligence run --backend live --max-usd 2   # OpenAI and/or Gemini, capped
.venv/bin/python -m intelligence resume --run-id ID               # continue after an interruption or spending stop
.venv/bin/python -m intelligence resume --run-id ID --accept --by "Your name"     # authors only
.venv/bin/python -m intelligence trace C08                        # what a claim rests on
.venv/bin/python -m intelligence impact src/pdac/phaseD2_tumour_level.py          # claims that may change with a file
.venv/bin/python -m intelligence search spatial null model        # search research memory
```
Start with `runs/intelligence/<id>/dossier.md`.

## What decides what
| Step | Without a model | A live model adds |
|---|---|---|
| Repository | Incremental scan by git content hash; folders rolled up bottom-up | A summary per top-level folder, redone only when the folder changes |
| Literature | Europe PMC, OpenAlex, Crossref; citation following for thin topics | New queries for thin topics |
| Citations | DOI, title, first author and retraction checked at Crossref and Europe PMC | A support judgement, kept only if its quote is really in the abstract |
| Experiments | Weighted score with vetoes; never above the author's registry | Nothing |
| Criticism | Rules plus the critiques in `reviews/` | Extra problems, kept only if they cite a real claim or experiment |
| Framing | `framing:` in `config/intelligence.yaml` | Wording proposals and a second provider's review |

Results sentences are always the registered claim texts, word for word. `framing.gate` rejects a framing that contains an unsupported number, an excluded claim, an unverified citation, causal, novelty or superiority wording, non-significance written as absence, a unit of inference its claims do not use, or that drops a main claim or a high-severity limitation.

## Memory
`state/research.db` (git-ignored) keeps files, folders, the graph, papers, criticisms and author decisions between runs. Anything derived from a file is marked stale when that file changes. A criticism is marked resolved when its cause is gone. Delete `state/` to start over; nothing else depends on it.

## Limits
- Relevance is keyword coverage of titles and abstracts. It decides what to read, not what is true.
- Without a model every citation is marked "read before citing".
- `impact` follows declared links and path literals in scripts. A path built at run time is not seen.
- The wording rules are patterns. They catch known mistakes, not every possible overclaim.

## Tests
`.venv/bin/python -m pytest intelligence/tests -q -n 3` (offline, no keys)

## Talking to a paused run, and where it stops

The engine stops in exactly one place: it writes `dossier.md` and waits for the author. Nothing it decides
is binding, and nothing is published until a person accepts.

```
python -m intelligence say --run-id <id> --by "Your Name" "Why is R1 not recommended?"
python -m intelligence dialogue --run-id <id>
python -m intelligence resume  --run-id <id> --revise --by "Your Name" --note "Lead with the null model."
python -m intelligence resume  --run-id <id> --accept --by "Your Name" --note "Agreed."
python -m intelligence dismiss M9 --by "Your Name" --why "Addressed in the response to reviewers."
```

`say` costs nothing and starts nothing. A message ending in `?` is answered from the run's own artifacts
and from research memory: no model is called, so a paused run is free to interrogate. Everything said is
stored in `runs/<id>/dialogue.jsonl` and read by the next framing attempt, so an instruction left now takes
effect when you ask for a revision. The same conversation is in the web app, which uses the same files.

### How each loop ends

Every loop has a limit, and the reason it ended is written to `runs/<id>/stop_reasons.json` and repeated in
the dossier. None of them are time limits: the engine stops when more work would not change what you do next.

| Loop | Ends when | Limit |
|---|---|---|
| Literature search | no topic is thin, or no search is left worth running | `limits.literature_rounds` |
| Criticism | every high-severity finding is listed; duplicates, low severity and dismissed ones are recorded only | `limits.criticisms_medium_shown` |
| Experiments | every runnable experiment that answers something no cheaper one answers is recommended | `limits.experiments_recommended` |
| Framing | the reviewer raises nothing further | `limits.framing_rounds` |
| Author | never: the engine waits | — |

Criticism is the loop that cannot end by itself — a reviewer can always raise one more — so the engine ranks
instead of accumulating. A criticism you dismiss is never raised again, in this run or any later one. For
experiments, the engine recommends the smallest set that answers something new: a governance problem or a
missing declaration is not counted as unanswered, because no experiment answers it.

## Runs as a programme

A run is not a query. It has one goal, it inherits from the run before it, and it leaves something behind.

```
python -m intelligence run --name "null-model" --goal "Decide whether the 200 um block null is enough" --phase experiment
python -m intelligence run --name "gradients" --goal "Test the null at 50, 100 and 400 um" --continues 001-null-model
python -m intelligence carry --run-id 002-gradients --by "Your Name" [--drop 001-null-model#3]
python -m intelligence history
python -m intelligence satisfied --with experiments --by "Your Name" --note "R2 and R3 are done."
```

Run ids are `NNN-slug`, in order: `001-null-model`, `002-gradients`. A run started with `--continues` does
**no work** until you approve what it inherits: it writes `carry_forward.json`, stops with exit code 4, and
waits. Only settled things are offered — a decision you made, an instruction you typed, a criticism you
dismissed, a lesson the parent recorded. Findings are never inherited: the next run re-derives those from
the repository, so a stale conclusion cannot outlive the data it came from.

Every run writes `outcome.json`: its goal, whether it was reached, and what it learned. A lesson is acted on,
not just stored: a role whose model failed twice starts on the other provider, an experiment that was blocked
stays out of the recommended set until its blocker changes, a thin topic gets another search round, and your
instructions carry into the next framing. Every such change is written into the run's notes, because learning
that cannot be explained is not learning.

`--phase draft` is refused until you have run `satisfied --with experiments`. The engine never decides that
the science is finished.
