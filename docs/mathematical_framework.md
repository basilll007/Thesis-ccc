# Mathematical Framework: Matched Dyadic Cell–Cell Communication Inference

**Working Name:** *Spatially Constrained, Foundation-Model-Informed Cell Communication Framework* (provisional)  
**Status:** Phase 1 core mathematics implemented & unit-tested in [`experiments/matched_ccc_baseline/dyadic_ccc.py`](../experiments/matched_ccc_baseline/dyadic_ccc.py) (12/12 tests passing). Foundation-model integration remains conditional on Phase 2/3 validation.

---

## 1. Input Representations

Let a single-cell spatial transcriptomics tissue section contain $N$ cells indexed $i \in \{1, \dots, N\}$ with:
- Spatial centroid coordinates $\mathbf{x}_i \in \mathbb{R}^2$ (in physical micrometres, $\mu\text{m}$).
- Discrete cell-type label $t_i \in \{1, \dots, T\}$, defining type sets $\mathcal{C}_s = \{i : t_i = s\}$ of size $n_s = |\mathcal{C}_s|$.
- Normalized non-negative gene expression matrix $X \in \mathbb{R}_{\ge 0}^{N \times G}$ (specifically `log1p(CP10k)` from `adata.raw.X`).
- Optional cellular-state embedding $Z \in \mathbb{R}^{N \times d}$ (from PCA, scGPT, State SE, or Stack; strictly excluded from baseline CCC compatibility tests unless ablated).
- Optional model-derived counterfactual perturbation shift $\Delta_p X \in \mathbb{R}^{N \times G}$ (strictly labeled as hypothetical, never observed).

---

## 2. Common Dyadic Compatibility Function $S(i, j, L, R)$

For a directed ligand–receptor pair $(L, R)$ from sender cell $i$ to receiver cell $j$ ($i \ne j$), define a **shared, factorizable** dyadic compatibility function:

$$S(i, j, L, R) = u_i^{(L)} \cdot v_j^{(R)}$$

Three modes are implemented identically across spatial and non-spatial estimands:

| Mode | $u_i^{(L)}$ | $v_j^{(R)}$ | Interpretation |
|---|---|---|---|
| `product` (primary) | $L_i$ | $R_j$ | Multiplicative co-expression compatibility |
| `geom_mean` | $\sqrt{L_i}$ | $\sqrt{R_j}$ | Variance-stabilized geometric mean ($L_i, R_j \ge 0$) |
| `co_detection` | $\mathbf{1}[L_i > 0]$ | $\mathbf{1}[R_j > 0]$ | Binary detection probability (robust to expression magnitude outliers) |

For comparison with historical Squidpy/CellPhoneDB-style tools, we also retain the additive compositional score:

$$C_{sr}(L, R) = \frac{\bar{L}_s + \bar{R}_r}{2}, \qquad \bar{L}_s = \frac{1}{n_s}\sum_{i \in \mathcal{C}_s} L_i, \quad \bar{R}_r = \frac{1}{n_r}\sum_{j \in \mathcal{C}_r} R_j.$$

---

## 3. Matched Non-Spatial vs Spatially Restricted Estimands

Let $\mathcal{P}_{sr} = \{(i, j) : i \in \mathcal{C}_s, j \in \mathcal{C}_r, i \ne j\}$ be the set of all **ordered distinct** sender–receiver cell pairs.

### 3.1 Exact Matched Non-Spatial Dyadic Baseline ($M^{\text{exact}}_{sr}$)

$$M^{\text{exact}}_{sr}(L, R) = \frac{1}{|\mathcal{P}_{sr}|} \sum_{(i, j) \in \mathcal{P}_{sr}} S(i, j, L, R).$$

Using factorization $S(i, j) = u_i v_j$, this evaluates in $O(N)$ time without forming an $N \times N$ matrix:

- **Paracrine ($s \ne r$):**
  $$M^{\text{exact}}_{sr} = \bar{u}_s \cdot \bar{v}_r$$
- **Autocrine ($s = r$, $n_s \ge 2$):**
  $$M^{\text{exact}}_{ss} = \frac{\left(\sum_{i \in \mathcal{C}_s} u_i\right)\left(\sum_{i \in \mathcal{C}_s} v_i\right) - \sum_{i \in \mathcal{C}_s} u_i v_i}{n_s (n_s - 1)}$$

*(For $n_s < 2$, $M^{\text{exact}}_{ss} = \text{NaN}$.)*

**Historical self-loop bias repair:** Earlier code defined $M^{\text{legacy}}_{ss} = \bar{u}_s \bar{v}_s$, which erroneously averages over $i = j$ self-pairs even though graph $G$ excludes self-loops. The exact bias is:

$$M^{\text{legacy}}_{ss} - M^{\text{exact}}_{ss} = \frac{\sum_{i \in \mathcal{C}_s} u_i v_i - n_s \bar{u}_s \bar{v}_s}{n_s(n_s - 1)} = \frac{\operatorname{Cov}_s(u, v)}{n_s - 1} + \dots$$

More precisely, $M^{\text{legacy}}_{ss} - M^{\text{exact}}_{ss} = \frac{1}{n_s - 1} \left(\frac{1}{n_s}\sum_{i \in \mathcal{C}_s} u_i v_i - \bar{u}_s \bar{v}_s\right) = \frac{\operatorname{Cov}^{\text{pop}}_s(u, v)}{n_s - 1}$, which is strictly positive when ligand and receptor are cis-co-expressed within the same cell type and largest for rare cell types (small $n_s$).

### 3.2 Spatial Graph Construction and Distance Weights

Directed spatial graph $G = (V, \mathcal{E})$ excludes all self-loops ($i \ne j$), with Euclidean distances $d_{ij} = \|\mathbf{x}_i - \mathbf{x}_j\|_2$ ($\mu\text{m}$):
- **$k$-NN graph:** each cell connects to its $k$ nearest distinct neighbors ($k \in \{4, 6, 10, 15, 30\}$).
- **Radius graph:** $(i \to j) \in \mathcal{E} \iff 0 < d_{ij} \le r$ ($r \in \{15, 25, 30, 50, 100, 200\}\,\mu\text{m}$).

Weight kernels:
- `uniform`: $w(d_{ij}) = 1$
- `exp`: $w(d_{ij}) = \exp(-d_{ij} / \ell)$
- `inv`: $w(d_{ij}) = (1 + d_{ij} / \ell)^{-1}$

### 3.3 Spatially Restricted & Distance-Weighted Scores ($E^{(w)}_{sr}$, $Q^{(w)}_{sr}$, $\Delta^{(w)}_{sr}$)

Let $\mathcal{E}_{sr} = \{(i \to j) \in \mathcal{E} : t_i = s, t_j = r\}$ and $W_{sr} = \sum_{(i \to j) \in \mathcal{E}_{sr}} w(d_{ij})$. If $|\mathcal{E}_{sr}| > 0$:

$$E^{(w)}_{sr}(L, R) = \frac{1}{W_{sr}} \sum_{(i \to j) \in \mathcal{E}_{sr}} w(d_{ij}) \, S(i, j, L, R).$$

Enrichment contrasts relative to the **exact matched non-spatial baseline**:

$$Q^{(w)}_{sr} = \frac{E^{(w)}_{sr}}{M^{\text{exact}}_{sr}} \quad (M^{\text{exact}}_{sr} > 0), \qquad \Delta^{(w)}_{sr} = E^{(w)}_{sr} - M^{\text{exact}}_{sr}.$$

**Exact boundary identity:** When $G$ is the complete directed graph without self-loops and $w \equiv 1$, $E_{sr} = M^{\text{exact}}_{sr}$, $Q_{sr} = 1$, and $\Delta_{sr} = 0$ identically for all $(s, r)$ including $s = r$.

### 3.4 Sparse Matrix-Vector Evaluation

For type indicator matrix $H \in \{0, 1\}^{N \times T}$, weighted adjacency matrix $A_w \in \mathbb{R}_{\ge 0}^{N \times N}$, and factor vectors $\mathbf{u}_p, \mathbf{v}_p \in \mathbb{R}^N$:

$$W = H^\top A_w H, \qquad \sum_{(i\to j) \in \mathcal{E}_{sr}} w_{ij} u_{ip} v_{jp} = \big((H \odot \mathbf{u}_p)^\top A_w (H \odot \mathbf{v}_p)\big)_{sr}.$$

This achieves $O(T \cdot |\mathcal{E}|)$ time and $O(|\mathcal{E}| + N T)$ memory per permutation without allocating dense $(P, |\mathcal{E}|)$ arrays—enabling 6.25M-edge ($r = 200\,\mu\text{m}$) sweeps on CPU.

---

## 4. Separating Physical Opportunity, Expression Compatibility, and Spatial Coupling

A single global label permutation conflates three mechanisms. We therefore evaluate four explicit null models ($B$ permutations, deterministic `np.random.default_rng(seed)`):

| Null Model | What Is Permuted | What Is Held Fixed | Exact Quantity Tested |
|---|---|---|---|
| `global_label` | Cell-type labels across all cells | $X$, $\mathbf{x}$, $G$ | Joint expression compatibility + cell-type spatial layout |
| `within_type_expr` | Intact expression rows within each cell type $\mathcal{C}_s$ | $\mathbf{x}$, $G$, labels $t$ | Within-type spatial expression coupling ($M^{\text{exact}}$ is **strictly invariant**) |
| `block_label` | Cell-type labels within randomly offset square tiles ($L_t \times L_t$) | $X$, $\mathbf{x}$, $G$, local type counts | Contact enrichment beyond coarse cell-type zonation |
| `within_type_tile_expr` | Intact expression rows within $(t_i, \text{tile}_i)$ strata | $\mathbf{x}$, $G$, labels $t$, local type expression means | Local spatial coupling beyond **both** cell-type layout and regional expression gradients |

### Physical Opportunity Metric
Independently of expression, physical contact opportunity is quantified by:

$$\text{OR}_{sr} = \frac{|\mathcal{E}_{sr}|}{|\mathcal{E}| \cdot p^{\text{rand}}_{sr}}, \qquad p^{\text{rand}}_{sr} = \begin{cases} \frac{n_s n_r}{N(N-1)}, & s \ne r \\ \frac{n_s (n_s - 1)}{N(N-1)}, & s = r. \end{cases}$$

### Statistical Inference & Multiplicity
- One-sided add-one empirical p-value (primary): $p_{+1} = \frac{\#\{\text{null}_b \ge \text{obs}\} + 1}{n_{\text{valid}} + 1}$ (minimum $1/(B+1)$).
- Legacy p-value $p_{\text{legacy}} = \#\{\text{null}_b \ge \text{obs}\}/n_{\text{valid}}$ recorded only for historical reproduction checks.
- Standardized $z = (\text{obs} - \bar{\text{null}}) / s_{\text{null}}$ with sample SD (`ddof=1`; $0$ if $s_{\text{null}} \le 10^{-12}$).
- Benjamini-Hochberg FDR ($q_{\text{BH}}$) across all finite tests within a family.

---

## 5. Key Assumptions & Limitations

1. **Expression $\ne$ protein/signaling:** Transcripts do not prove ligand secretion, receptor binding, or intracellular activation.
2. **Optical/segmentation spillover:** High $Q$ confined strictly to touching distances ($d \le 12\,\mu\text{m}$) that vanishes at $12 < d \le 30\,\mu\text{m}$ may reflect transcript bleed from adjacent cells.
3. **Single-sample vs biological replicates:** Cells within one tissue section are spatially autocorrelated and are **not** independent replicates. Population-level claims require patient/tumour-level aggregation (as in PDAC `13 tumours / 16 sections`).
4. **Denominator suppression:** When $M^{\text{exact}}_{sr}$ is small relative to the global mean, $Q_{sr} = E_{sr}/M^{\text{exact}}_{sr}$ can be large and statistically significant under `global_label` even when $E_{sr}$ itself is below null expectation ($z_E < 0$). Evaluating $Q_{sr}$ under `within_type_expr` and `within_type_tile_expr` eliminates this denominator artifact.

---

## 6. Downstream Response Verification, Decoy Audit, and Evidence Ledger (Cycle 2 — AAAI 2027 Integration)

Implemented in [`experiments/matched_ccc_baseline/evidence_gate.py`](../experiments/matched_ccc_baseline/evidence_gate.py) and [`experiments/matched_ccc_baseline/decoy_audit.py`](../experiments/matched_ccc_baseline/decoy_audit.py) (10/10 unit tests passing), incorporating methods from the repository's three submitted AAAI 2027 manuscripts (`Phantom Claims`, `Passing the Null Is Not Enough`, `AAAI Bridge 2027`).

### 6.1 Receiver Exposure & Nested Conditioning Covariates
For each receiver cell $i \in \mathcal{C}_r$ and signaling radius $r = 30\,\mu\text{m}$:

$$E_i^{(A)} = \sum_{\substack{j \in \mathcal{C}_s \\ 0 < d_{ij} \le r}} x_{L,j} \exp\!\left(-\frac{2 d_{ij}}{r}\right), \qquad N_{A,i} = |\{j \in \mathcal{C}_s : 0 < d_{ij} \le r\}|, \qquad D_i = |\{j \ne i : 0 < d_{ij} \le r\}|,$$

plus competing-sender exposure $E_i^{(-A)} = \sum_{j \notin \mathcal{C}_s,\, 0 < d_{ij} \le r} x_{L,j} e^{-2 d_{ij}/r}$ and $\log(1 + \ell_i)$ where $\ell_i$ is total transcript count. Library-size normalized expression follows $x = \log(1 + c\,\bar{\ell}/\ell)$.

The within-tile exposure–response statistic centers $E^{(A)}$, the mean $z$-scored target readout $Y$ (excluding $L$, $R$, and sender-type marker genes), and covariate matrix $C$ within square tiles ($200\,\mu\text{m}$ on Breast 2-FOV; $250\,\mu\text{m}$ default on full sections), projects orthogonal to $C$ via SVD, and evaluates the partial Pearson $\rho$ under a within-tile permutation null (add-one $p_{+1}$). Five nested specifications are tracked:
1. `unadj`: tile-centered, no covariates.
2. `dens_lib`: adds local density $D_i$ and $\log(1 + \ell_i)$.
3. `sender_count` (*Adjusted Level 4*): adds $N_{A,i}$ to break collinearity between summed ligand exposure and nearby sender count.
4. `full_cond`: adds competing-sender exposure $E_i^{(-A)}$ to address misattribution across co-localized sender types.
5. `full_raw_robust`: additionally requires survival on unnormalized `log1p(counts)` to guard against library-size/density artifacts.

### 6.2 Spatial Autocorrelation, Effective Blocks, Power, and Specificity
Within each tile/block $b$ with $\ge 10$ receivers, partial correlation $r_b$ is transformed to Fisher's $z_b = \operatorname{arctanh}(\operatorname{clip}(r_b, -0.999, 0.999))$. Rook-neighbor Moran's $I$ adjusts the effective block count:

$$I = \frac{n \sum_{(u,v)} d_u d_v}{W \sum_u d_u^2}, \qquad n_{\text{eff}} = \begin{cases} \max\!\left(2,\; n \frac{1 - I}{1 + I}\right), & I > 0.2, \\ n, & \text{otherwise}. \end{cases}$$

The 80%-power minimum detectable effect is $\text{MDE}_z = (t_{1-\alpha^*/2,\nu} + t_{0.80,\nu})\,\text{SE}_z$ with $\nu = \max(1, n_{\text{eff}} - 1)$. Non-target specificity compares $|z_{b,\text{target}}| - |z_{b,\text{ref}}|$ across blocks against receiver-enriched non-target genes (one-sided 95% lower CI $> 0$).

### 6.3 Base-Rate Law & Binding Reporting Ceiling
For a candidate list with true-claim prevalence $\pi$, true-pass rate $\tau$, and false-pass rate $\varphi$:

$$\text{PR}^+ = \frac{(1 - \pi)\varphi}{\pi\tau + (1 - \pi)\varphi}.$$

Every claim receives an explicit `E1`–`E4` status (`supported`, `not_supported`, `underpowered`, or `untestable` when $< 3$ curated targets are measured—abstention, never refutation) and a binding reporting ceiling:

$$\lambda(c) = \max\!\Big(\{b(c)\} \cup \{\text{lev}(e) : e \in \mathcal{R}(c),\; \text{lev}(e) \in \{2, 3, 4\},\; \text{stat}(e) = \text{supported}\}\Big) \in \{0,1,2,3,4\}.$$

### 6.4 Six-Class Real-Tissue Decoy Audit
Construct validity is evaluated by planting known controls directly into real integer counts: `ligand_plant`, `half_ligand_plant` (exact binomial split $L_{\text{drive}} + L_{\text{obs}} = L_{\text{counts}}$), `count_only_decoy` ($N_{A,i}$ only), `regional_field_decoy` (150 µm Gaussian KDE), `carry_over_decoy` ($\text{Poisson}(\alpha \sum c_{\text{target},j})$ spillover), and `shifted_sender_null` (150–400 µm wrapped shift).

---

## 7. Model-Based Counterfactual Perturbation Propagation (Cycle 3)

Implemented in [`experiments/cellgemma/counterfactual_ccc.py`](../experiments/cellgemma/counterfactual_ccc.py). All outputs are strictly labeled **`MODEL_BASED_COUNTERFACTUAL_HYPOTHESIS`** (intracellular expression predictions propagated onto fixed tissue geometry, never experimentally measured signaling).

### 7.1 Overlap-Strict Propagation Operator
Let $X \in \mathbb{R}_{\ge 0}^{N \times G_{\text{panel}}}$ be baseline `log1p` tissue expression, and let $\Delta^{\text{CG}}$ be the CellGemma Stage 2 `ExpressionDecoder` predicted log-fold change vector defined strictly on $G_{\text{overlap}} = G_{\text{panel}} \cap G_{\text{decoder}}$. Unmeasured genes $g \notin G_{\text{overlap}}$ remain bit-identical to baseline (no silent zero-padding):

$$\tilde{X}_{i,g} = \begin{cases} \max\!\bigl(0,\; X_{i,g} + \alpha\, w_i\, \Delta_g^{\text{CG}}\bigr), & g \in G_{\text{overlap}} \text{ (additive-bounded, primary)}, \\ X_{i,g}, & g \notin G_{\text{overlap}}, \end{cases}$$

with sensitivity $\alpha \in \{0.5, 1.0\}$ and cell-eligibility weight $w_i \in [0, 1]$. A clipped multiplicative sensitivity check applies $\tilde{X}_{i,g} = \log\!\bigl(1 + \max(0, (e^{X_{i,g}} - 1)\exp(\operatorname{clip}(\alpha w_i \Delta_g^{\text{CG}}, -3, 3)))\bigr)$.

### 7.2 Uniform vs. Paracrine-Gated Spatial Weighting
1. **Uniform cell-type (systemic perturbation):** $w_i = \mathbb{I}(c_i \in \mathcal{C}_{\text{target}})$.
2. **Paracrine-gated ($r = 30\,\mu\text{m}$):** Using the AAAI `exp(-2d/r)` exposure kernel (excluding self-loops), $e_i = \sum_{j \in \mathcal{C}_{\text{src}},\, 0 < d_{ij} \le r} s_j \exp(-2 d_{ij} / r)$ and $w_i = \mathbb{I}(c_i \in \mathcal{C}_{\text{target}}) \cdot \operatorname{clip}(e_i / p_{95}(e), 0, 1)$.

### 7.3 Scale-Invariance Proposition & Sparse-Gene Ratio Warning
- **Invariance:** Under multiplicative product compatibility $S(i,j,L,R) = x_{L,i} x_{R,j}$, uniformly scaling a ligand across all cells of sender type $A$ by a constant $c > 0$ multiplies both $M_{\text{exact}}$ and $E$ by $c$ while leaving the spatial specificity ratio $Q = E / M_{\text{exact}}$ mathematically invariant ($\text{ratio}_Q \equiv 1$, verified numerically to `1e-10` in `test_cellgemma_counterfactual.py`).
- **Sparse-gene ratio warning:** Propagating a small additive mean-global shift onto a near-zero targeted-panel gene (e.g., `PDCD1` detected in `5/7,163 = 0.07%` cells) can inflate $\Delta Q$ and $\Delta z_{\text{wtt100}}$ sharply from a tiny $\Delta M_{\text{exact}} \approx 10^{-6}$ numerator shift. Detection-rate gating and the AAAI evidence ceiling $\lambda(c)$ are required to prevent misinterpreting such artifacts as signaling changes.

