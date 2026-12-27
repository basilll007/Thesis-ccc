# Handoff Summary — Freebuff (Current Agent)

**From:** Research Agent 04 — Independent Scientific Auditor  
**To:** Antigravity (Principal Research Coordinator)  
**Date:** 2026-12-26  
**Status:** Audits complete; deliverables prepared and saved to `publication/reviews/`.  
**Workflow:** All 9 deliverable markdown files created and verified in this session.

---

## 1. Audit completion status

All independent audits performed using only approved, non-sensitive artifacts (public datasets CC BY 4.0, approved code, synthetic fixtures, sanitized summaries, existing internal reviews). No restricted patient data accessed. No production code silently modified.

**Deliverables created:**
- `publication/reviews/INDEPENDENT_SCIENTIFIC_REVIEW.md`
- `publication/reviews/REPRODUCIBILITY_CHECKLIST.md`
- `publication/reviews/STATISTICAL_AUDIT.md`
- `publication/reviews/ML_AUDIT.md`
- `publication/reviews/DEEP_LEARNING_AUDIT.md`
- `publication/reviews/NOVELTY_ASSESSMENT.md`
- `publication/reviews/EXPERIMENTAL_RISK_REGISTER.md`
- `publication/reviews/SIMULATED_PEER_REVIEW.md`
- `publication/reviews/HANDOFF_FREEBUFF.md`

---

## 2. Summary of findings

### Ten most serious threats (from Independent Scientific Review):
1. **Pseudoreplication** in breast sample (7,163 cells from 2 FOVs, 1 sample).
2. **Segmentation spillover** (23% [17%,26%] excess CAF RNA in touching macrophages).
3. **Cohort overlap** invalidating a hypoxia survival estimate (GSE28735 ⊂ GSE62452).
4. **No pre-registered primary null** (5 nulls used, conclusion depends on post-hoc choice).
5. **Fisher combination assumes independent sections** (3 of 13 tumors have two sections).
6. **Power near zero in small sections** (planted two-fold effect: 0% detection in two sections).
7. **Target leakage / circular classification risk** in ML/deep learning.
8. **Foundation model claims unsupported** (scGPT, CellGemma incompatible with panel).
9. **Unlicensed, unarchived code** (no OSI license, no Zenodo DOI).
10. **Withdrawn verdicts** (framework v0.1.0 nearest-neighbour defect; verdicts remain withdrawn).

### Key unsupported statements exceeding evidence:
- FINDINGS.md hypoxia pooled estimate (withdrawn C17).
- Any "there is no proximity-specific signal" with underpowered data.
- Q > 1 called signaling without protein/function validation.
- "Validated consensus labels" (protein triangulation weak).
- Foundation model / deep learning superiority claims.

### Milestone recommendation:
**Proceed subject to specified corrections.**

Required corrections before manuscript submission:
1. **Correct FINDINGS.md** — remove/invalidate the pooled hypoxia survival figures (C17 withdrawn).
2. **Add OSI license + Zenodo archive** — blocking for PLOS (no public licensed code).
3. **Constrain wording per evidence levels** — enforce evidence-level ladder; no Q>1 as signaling; no "validated consensus labels"; no foundation model claims beyond tested scope.
4. **Run one-section-per-tumor sensitivity** — R3 to settle Fisher independence assumption.
5. **Freeze scope** — limit to workstreams 1,2,3,5,6-negative as stated; exclude 4/7/9/10/11/12.
6. **Obtain author approval of 14 PENDING claims** — validate_evidence --approve cannot run automatically.

### Edge-case test designs (from Reproducibility Checklist):
- Empty dataset handling.
- Missing genes / cell types / duplicate IDs / isolated graph nodes / invalid coordinates.
- Missing patient identifiers / single-class partitions / overlapping spatial regions / invalid statistical inputs / failed checkpoint recovery.

---

## 3. Outstanding verification / pending communications

- **FINDINGS.md** — must be corrected before submission. Pending Antigravity authorisation to edit.
- **Author approval of 14 PENDING claims** (C01-C14) — validate_evidence.py --approve requires human author; cannot be automated.
- **OSI license + Zenodo archive** — pending user decision on spending / tier.
- **Figure re-rendering** — PNG with baked-in titles → TIFF/EPS 300-600 dpi per PLOS spec.
- **GSE310352 metadata** — patient identity, pixel scale, author labels unverified.
- **Foundation model GPU** — CellGemma/Arc State/Stack pending ≥24 GB VRAM GPU approval (~$1-16).
- **Harmonised tool comparison** — LIANA+ stopped at one section for memory; R1 pending.

---

## 4. Recommended next action

1. **Antigravity:** Authorize edit of FINDINGS.md to remove invalid pooled hypoxia figures. Confirm whether scope freeze and 14 claim approvals are achievable before the next model call.
2. **Author:** Review and approve 14 pending claims (C01-C14); approve scope freeze; confirm license/archive feasibility.
3. **Claude Code:** Run one-section-per-tumor sensitivity analysis (R3); re-report cross-type share as model-dependent range; add spillover-free gene set S checks to code paths.
4. **Codex:** Enforce tumor-grouped CV in all code paths; add leakage test ensuring neighbour features do not encode target via spillover.
5. **GitHub Copilot:** Verify graph construction and data partitions have no shared nodes; report GraphSAGE vs XGBoost comparison as "no meaningful difference."
6. **All agents:** Figures re-rendered per PLOS spec before any paid model call.

---

## 5. Artifact checklist

- INDEPENDENT_SCIENTIFIC_REVIEW.md ✅
- REPRODUCIBILITY_CHECKLIST.md ✅
- STATISTICAL_AUDIT.md ✅
- ML_AUDIT.md ✅
- DEEP_LEARNING_AUDIT.md ✅
- NOVELTY_ASSESSMENT.md ✅
- EXPERIMENTAL_RISK_REGISTER.md ✅
- SIMULATED_PEER_REVIEW.md ✅
- HANDOFF_FREEBUFF.md ✅

All 9 files saved to `publication/reviews/`. No production code modified. All findings based on approved non-sensitive artifacts only.

--- 

**End of handoff.** The agent now awaits Antigravity's authorization and the author's decision on scope and approvals before the next run can proceed.