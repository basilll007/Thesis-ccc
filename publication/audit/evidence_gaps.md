# Evidence gaps

## Blocking for the chosen scope
1. **No author approval recorded.** 14 usable claims are PENDING. The launcher refuses a manuscript run until `scripts/validate_evidence.py --approve` records approval per claim.
2. **Administrative facts unknown.** Authors, affiliations, corresponding address, ethics statements of the original collections, acknowledgments, and the code archive DOI. Marked `[PENDING ...]` inside author-owned blocks that the model cannot edit.
3. **Code archive.** No OSI licence file at the repository root and no Zenodo DOI. PLOS requires author-generated code to be public and licensed at publication.
4. **Related manuscripts.** Three AAAI 2027 submissions in `Papers/` overlap this material and must be uploaded with the submission. One is non-anonymous. All three carry a no-distribution notice, so they must not be sent to any external service.
5. **Uncommitted work.** Most previously untracked work was committed to `main` on 2026-12-25. `validate_evidence.py` fails if any usable claim ever rests on an untracked or modified artifact, so this cannot silently regress.

## Blocking only for a wider scope
6. **No harmonised tool comparison.** Squidpy, COMMOT and SpatialDM were run on one section; the LIANA+ comparison (now at `results/v2_phase5/` on `main`) stopped at one section for lack of memory. Until it is finished, no comparative or superiority claim may be made.
7. **One breast sample only**, from a file 10x designates for format validation.
8. **No verified independent cohort.** GSE310352 patient identity, pixel scale and author labels are unverified.
9. **Figures** carry baked-in titles and are PNG. PLOS needs TIFF or EPS at 300-600 dpi, 789-2250 px wide, re-rendered from the producing scripts.
10. **No pre-registered primary null**, so the choice among nulls is a researcher degree of freedom that the Discussion must state.

## Known defects that must stay withdrawn
11. Pooled hypoxia survival estimate: GSE28735 is contained in GSE62452, so 41 patients are counted twice. `FINDINGS.md` on this branch still states the invalid figures and should be corrected.
12. `framework` v0.1.0 verdicts rest on a neighbour graph that discards each cell's nearest neighbour. The code is fixed on `main` (`cellalibi`), verified 500/500 against 0/500 for the old version, but the verdicts it produced remain withdrawn.
