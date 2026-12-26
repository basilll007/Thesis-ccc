# Methodological critique

Severity: HIGH blocks submission, MEDIUM must be stated in the text, LOW is a refinement.

## M1 (HIGH) No pre-registered primary null
Evidence: `results/pdac/v3_phase1/headline_summary_by_null.csv` gives 0, 1 and 2 BH-significant sections under global, 200 um block and 50 um block permutation. Claim C10. Why it matters: the conclusion for a given tumour depends on a choice made after seeing the data. Resolution: report all five nulls as the primary result, as the current claim does, and state in the Discussion that none was pre-registered. No new experiment needed.

## M2 (HIGH) Fisher combination assumes independent sections
Evidence: `results/pdac/phaseD/tumour_level_headline_CAF_T.csv` shows tumours 011, 2626 and 2762 each contributing two sections. Why it matters: dependent p-values make combined evidence look stronger. Resolution: state the assumption; a sensitivity analysis using one section per tumour would settle it and needs no new data.

## M3 (MEDIUM) Power varies by two orders of magnitude between sections
Evidence: C11; detection of a planted two-fold effect is 0% in two sections and 49-100% in the largest. Resolution: never report a per-section verdict without its measured power; prefer the tumour-level summary. Already reflected in the claims.

## M4 (MEDIUM) Zonation control is tested at one spatial scale
Evidence: the planted gradient and the 200 um block null share a scale by construction (`src/pdac/v3_phase2_calibration.py`). Why it matters: the apparent success of that null may be an artefact of matching scales. Resolution: state the limitation. Settling it needs planted gradients at other scales: a simulation, not a wet-lab experiment.

## M5 (MEDIUM) Annotation dependence
Evidence: the pre-registered protein rule failed (precision 0.077 against author labels), and the headline varies across five annotations. Resolution: keep all five in a supplementary table and avoid the word "validated" for consensus labels. The methods text already does this.

## M6 (LOW) The breast panel limits which axes exist
Four pairs are measurable; four of eight focal axes are untestable for a receiver response because targets are absent (C07). State it as a measurement limit, not a biological finding.

## M7 (LOW) Graph choice
Six nearest neighbours is conventional, not derived. Sweeps over k and radius exist in `neighborhood_knn_sweep.csv` and belong in Supporting Information.
