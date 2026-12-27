# Candidate feature definitions

Claude reviewed the separation of spatial state and testability. Exact masks, cutoffs, markers and radii await sign-off. Sample the independently traced tumour–stroma interface at fixed arc-length spacing (candidate 65 µm, deterministic origin and ordering). Never anchor on T-cell presence. Within each registered field and connected tissue component intersect a 65 µm disk with valid tissue. Record sampled fraction, gaps, and tumour and stroma areas separately. Use a fixed minimum visible area per side agreed on blinded masks. Flag incomplete disks and repeat on full disks. A small denominator yields missing with reason. No interpolation across gaps.

For any compartment C, A(C) is its observed area in mm², N(g,C) the count of QC-valid centroids of type g there. U denotes the entire valid disk. Use unique cells per disk. Require reviewed lineage definitions. Epithelial and pan-immune labels alone cannot resolve tumour or T cells.

|Group|Quantity and construction|Guard|
|---|---|---|
|Composition|Tumour, T, stromal and macrophage densities N(g,U)/A(U). T density separately inside and outside tumour. Macrophage subtype shares among typed macrophages.|Unknown share separate. Zero events with adequate observation are valid.|
|Balance|Immune/tumour count ratio, Shannon diversity −Σ p log p over classified lineages.|Missing for zero denominator. Report classified coverage.|
|Architecture|Median and 90th percentile nearest T distance from malignant cells in µm. Total local density N(all,U)/A(U).|Record no-neighbour fraction, censor at support edge, never encode absence as zero distance.|
|Interface|Signed shortest T-centroid distance to tumour boundary, positive inside. Report median, fraction inside and depth distribution among inside cells.|No interior cells means undefined depth. Exclude all geometry used for target rules.|
|Mixing|Fraction of undirected valid edges between tumour and T among edges incident to tumour. Compare with type permutations within compartment and local blocks preserving counts.|Require exchangeable cells and nonzero eligible edges. Report raw and null-adjusted estimates.|
|Separation|Fraction of nearest tumour–T segments intersecting a reviewed stromal barrier and median fraction of segment length in that barrier.|Missing without registered masks. Reject segments crossing voids.|
|Molecular|Per lineage, fraction with ≥1 observed transcript per measured ligand/receptor and mean log1p counts per 10,000 allowed transcripts per cell. Report denominators and background.|Separate sender and receiver. Co-detection alone cannot establish signalling.|
|Programs|For a frozen signed list, average signed training-standardized lineage means over common measured genes. Report coverage and leave-one-gene-out stability.|No pathway claims with insufficient coverage, background separation or dominance by one gene. Suppression markers reserved for outcome if applicable.|
|Technical|Median allowed transcripts, detected feature fraction, area, negative controls, uncertain fraction, edge coverage, sample QC, section and batch.|QC and technical-only comparator. IDs and batch stay out of the primary model.|

Use radius candidates 20, 30, 40, 65, 100 and 150 µm in a declared sensitivity series with the same anchors and common usable support. Report attrition at every scale. Distinguish polygon contact from neighbourhood context. Compare capped six-nearest neighbours within tissue. Check degree, isolated nodes and edges crossing holes. Absolute position, slide and patient IDs never enter prediction. Apply the endpoint-specific exclusions in [the experiment plan](ML_EXPERIMENT_PLAN.md) to every group.
