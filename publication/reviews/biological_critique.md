# Biological critique

## B1 (HIGH) Proximity is not communication
A ligand and a receptor measured in neighbouring cells says nothing about secretion, diffusion, binding or downstream response. The manuscript must never equate a high Q with signalling. The receiver-response ledger (C07) is the only step that looks for a downstream effect, and it supports nothing. Resolution: wording discipline, enforced by `check_manuscript.py`.

## B2 (HIGH) Segmentation spillover is a competing biological explanation
Macrophages touching a fibroblast carry 23% of the fibroblast excess in fibroblast-marker transcripts (C12). At the distances where communication is claimed, apparent co-expression can be a boundary artefact. Resolution: present C12 beside the proximity result, not in an appendix. A fully corrected re-analysis would need a spillover-aware model and is a substantial new experiment.

## B3 (MEDIUM) CXCL12-CXCR4 is a strong prior, which cuts both ways
The axis was chosen because it is a known immune-exclusion candidate in pancreatic cancer. A positive result would have been hard to separate from expectation, and the negative result is informative about the method rather than about the biology. State this framing explicitly.

## B4 (MEDIUM) Treatment is not modelled
`tumour_level_headline_CAF_T.csv` mixes untreated tumours with ones that received chemoradiotherapy. Neoadjuvant treatment changes stroma and immune infiltration. With 13 tumours there is no power to stratify. Resolution: state it as a limitation; a larger cohort would be needed.

## B5 (MEDIUM) T-cell identity rests on RNA
Protein triangulation is weak (median CD3 AUC 0.598). Few T cells and uncertain labels compound each other. Resolution: already in the methods; keep the word "consensus" defined wherever it appears.

## B6 (LOW) The pancreatic panel measures 960 genes
Absence of a downstream response may reflect the panel, not the tissue. Distinguish "untestable" from "not supported" everywhere, as the ledger does.
