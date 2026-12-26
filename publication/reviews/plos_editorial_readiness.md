# PLOS Computational Biology editorial readiness

**Overall: AMBER.** The evidence is sound and the pipeline enforces it, but the manuscript cannot be submitted until author-owned facts and the code archive exist.

## Article type
**Research Article.** Not Methods: no new method is offered, and the PLOS Methods criterion of wide adoption or exceptional new capability is not met. Not Software: `ccc_audit` is not widely adopted, and its published version contains a defect. The contribution is a measurement and calibration study about what spatial cell-cell communication scores can support.

## Checklist

| Requirement | State | Action |
|---|---|---|
| Insight of interest to the field | GREEN | Calibration and decomposition on two tissues, with a quantified limit of inference |
| Statistics and no pseudoreplication | GREEN | Tumour is the unit for every cohort claim; breast is labelled a single-sample diagnostic |
| Code public and licensed | RED | Add an OSI licence at the repository root and archive a release (for example Zenodo) for a DOI |
| Data availability statement | AMBER | Both datasets are public and CC BY 4.0; write the statement with accessions, licences and checksums |
| Reproducibility | AMBER | Environments and seeds are pinned; no single end-to-end script and no continuous integration |
| Figures to specification | RED | Re-render as TIFF or EPS, 300-600 dpi, 789-2250 px wide, no baked-in titles, "Fig" numbering |
| Benchmark against established tools | AMBER | Not completed; the manuscript makes no comparative claim, which is acceptable if stated plainly |
| AI-use disclosure | AMBER | `AI_USAGE.md` is complete; authors must transfer it into the Methods |
| Related manuscripts declared | RED | Three AAAI 2027 submissions overlap and must be uploaded with the submission |
| Author information | RED | Authors, affiliations, corresponding author, ethics statements, acknowledgments unknown |
| Competing interests, funding | RED | Entered in Editorial Manager by the authors |

## Risks a reviewer will raise
1. *One breast sample proves nothing.* Pre-empted: it is presented as a diagnostic, with the cohort carrying every inferential claim.
2. *This is a negative result.* The positive contribution is the calibration: it shows how large an effect would have had to be to be visible.
3. *Why no comparison with CellChat or LIANA+?* State plainly that it was not completed and make no comparative claim.
4. *The nulls are chosen after seeing the data.* Disclose that no primary null was pre-registered.
5. *Fisher's method assumes independent sections.* Three tumours contribute two sections each; state the assumption.
