# Multi-sample contract v0.1 · proposed

Breast 2-FOV is treated as one historical specimen at most for inference, with zero locally verified donor links. PDAC has 13 derived tumour groups across 16 sections. Neither qualifies for the proposed patient benchmark. Keep diseases and platforms separate. Never synthesize missing IDs from nearby coordinates or filenames.

## Intake required for release

Obtain the original breast demo export for feasibility only. For inference acquire multi-patient breast Xenium sections with documented donor linkage and independent spatial and molecular assessment. For a separate PDAC replication obtain original spatial counts and segmentation, calibrated coordinates, patient and related-section crosswalk, batch, treatment context, panel and independent labels. Confirm access terms, donor overlap and assay compatibility before use. Clinical covariates may be unknown and are excluded from primary features.

All IDs are opaque strings. Store source files read-only with relative URI, bytes, SHA-256, release, assay/software version and provenance. Append versioned derived tables and sparse integer matrices. Validate these relations before any split.

|Object and unique key|Required values and rejection tests|
|---|---|
|sections · dataset_id, sample_id, section_id|Canonical patient_id across releases, related_group_id, slide, batch, panel_id, coordinate frame, native units, transform to µm, valid tissue and tumour mask IDs with source. Reject conflicting parentage or unknown scale for geometry. Quarantine missing patient links for inference.|
|cells · section key plus cell_id|Native x,y and derived x_um,y_um, area_um2, counts, QC flags, segmentation version, polygon reference, type, confidence, annotation source. Reject blank or repeated keys, nonfinite coordinates and failed registration. Flag coincident points for review. Keep unknown types.|
|features · panel_id, feature_id|Probe ID list, stable gene ID, symbol, feature type, control flag, mapping release. Resolve aliases and ambiguous probes explicitly. Reject silent suffixing, mismatched species or duplicate aggregation. Off-panel is unavailable.|
|counts · section and ordered row/column keys|Matrix shape and unique key sets must match cells and features. Verify nonnegative integer entries, order hashes and sums against documented transcript filters and controls. Freeze original before QC.|
|anchors · anchor_id|Section key, mask version, centre in µm, radius, compartment areas, support hash, coverage, spatial state, independent evidence state, reader IDs coded, adjudication, target version, eligibility and reason. Keep every candidate.|
|membership · anchor_id, cell key|Distance in µm, compartment, inclusion flag. Verify common frame, same section and radius. Edges reference member pairs, distance and graph version. No cross-section edges.|
|splits · protocol_id, outer_fold, inner_fold, anchor_id|Group, patient, section, role, block, exclusion reason, target and support hashes. Inner fold null for outer assignment. Require identical scored keys across methods.|

## QC and provenance gates

1. Compare slide landmarks, transforms, bounds and polygon areas against image calibration. Check polygon validity, overlaps, centroid containment, nuclear counts, extreme area/count tails and transcript spillover. Review flagged cases blinded. Record exclusions per slide. Without masks, withhold interface features.
2. Plot detections, negative controls, area, uncertain calls, edge loss and class prevalence by patient, section, batch and panel. Check batch-class overlap. Perfect confounding blocks attribution. Verify marker calls against independent pathology and retain abstentions.
3. Report per gene and lineage the measured denominator, detected count, zero fraction and background by section. Freeze pathway members, minimum coverage, detection and null calibration on external or development data before scoring. Failed coverage or power yields NOT_TESTABLE. Never require minimum T counts for spatial entry.
4. Fork immutable counts into target and predictor views. **Remove target genes, aliases, probes and derived proxies before predictor QC based on expression, library totals, normalization, variable-gene selection, annotation, clustering, masks, embeddings or graph construction.** Rebuild dependent objects or reject them. Keep outcome-derived QC in the evidence branch. Record source dependencies per column. Fit learned steps only inside training folds.
5. Negative tests must reject swapped matrix keys, duplicated cells, pixel-only geometry, held-out genes in totals, split relatives, shared cells and mismatched prediction keys. A zero-T disk remains in the ledger. Mutating a held-out gene must leave predictor bytes unchanged. These are proposed tests, not executed on missing data.
