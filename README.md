# Cardiovascular Proteomics & Bioimage Analysis

*Platelet single-cell transcriptomics · mass-spectrometry proteome integration · imaging-based (10x Xenium) spatial analysis of human atherosclerosis.*

**Series follow-up to** Qiu, X., Nair, M. G., Jaroszewski, L., & Godzik, A. (2024). *Deciphering
abnormal platelet subpopulations in COVID-19, sepsis and systemic lupus erythematosus through
machine learning and single-cell transcriptomics.* **Int. J. Mol. Sci. 25(11), 5941.**
DOI: 10.3390/ijms25115941.

That first-author paper linked platelet transcriptional subpopulations to disease severity and to
endotheliopathy / disseminated intravascular coagulation (DIC) in fatal cases. **This project extends
that line into an explicitly cardiovascular / thrombo-inflammation framing, and adds a
mass-spectrometry platelet-proteome layer** so the transcriptional findings are read alongside the
functional proteome.

![Graphical abstract](case_study/figures/fig0_graphical_abstract.png)

## Results at a glance

Full analysis pipeline executed end-to-end on real public data (SLURM/HPC cluster); the complete
case study with every figure and honest limitations is in [`case_study/`](case_study/README.md).

### Spatial architecture of human carotid atherosclerosis (Xenium)
*120,164 Baysor-segmented cells, 16 sections, two independent gene panels.*
Cell-type composition and co-localization recover textbook plaque pathology **purely from spatial
molecular data**, and the plaque remodeling signature **replicates across both gene panels**.

![Spatial map with histological regions](case_study/figures/fig9_spatial_map_P9.png)
*One section: cells colored by type; histological region polygons overlaid (necrotic core in red) — macrophage foam-cell clusters fill the core, VSMC form the outer wall.*

![Neighborhood remodeling](case_study/figures/fig2_nhood_condition_panel1.png)
*Neighborhood enrichment (squidpy, per-section graphs): plaque drives homotypic aggregation (VSMC–VSMC, Mac–Mac) and loses macrophage–VSMC intermixing.*

![Composition by compartment](case_study/figures/fig7_composition_by_subregion.png)
*Composition across plaque anatomy — media/intima VSMC-dominated; fibrous cap & necrotic core macrophage-rich; luminal thrombus neutrophil/inflammatory.*

### Transcriptome–proteome concordance
*Platelet scRNA-seq pseudobulk (GSE269269) vs PaxDb integrated platelet proteome, 6,902 shared genes.*

![RNA–protein concordance](case_study/figures/fig3_rna_protein_concordance.png)
*Spearman ρ = 0.49 (Pearson 0.40) — within the expected single-cell-RNA vs bulk-proteome range.*

---

## Mathematical Methods

### 1. Pseudobulk Aggregation and Cross-Omics Concordance

The single-cell transcriptome is summarized as a pseudobulk profile — mean log-normalized expression per gene over QC-passing platelets:

$$\bar{x}_g = \frac{1}{n}\sum_{i=1}^{n} \tilde{x}_{ig}, \qquad \tilde{x}_{ig} = \log\left(1 + 10^{4} \cdot \frac{x_{ig}}{\sum_{g'} x_{ig'}}\right),$$

then joined to the integrated PaxDb platelet proteome $\{y_g\}$ (ppm abundances) on HGNC symbols over 6,902 shared genes. Concordance is measured at two levels. **Pearson** on the (log) abundances captures linear agreement,

$$r = \frac{\sum_{g} (x_g - \bar{x})(y_g - \bar{y})}{\sqrt{\sum_{g} (x_g - \bar{x})^2}\ \sqrt{\sum_{g} (y_g - \bar{y})^2}},$$

while **Spearman** is Pearson's coefficient computed on ranks, making it invariant to any monotone re-scaling of either assay:

$$\rho = r\big(\mathrm{rk}(\mathbf{x}),\  \mathrm{rk}(\mathbf{y})\big) = 1 - \frac{6 \sum_{g} d_g^{2}}{G(G^{2} - 1)}, \qquad d_g = \mathrm{rk}(x_g) - \mathrm{rk}(y_g).$$

Observed: $\rho = 0.491$, $r = 0.401$ ($p \approx 0$) — squarely within the range typically reported for single-cell-RNA vs bulk-proteome comparisons; for the anucleate platelet, where translation is constrained, a partial transcript→protein mapping is the expectation, not the exception.

### 2. Spatial Graph and Neighborhood Enrichment

Coordinates are converted pixel→micron ($\times\  0.2125$, the Xenium pixel size). Each tissue section $s$ is modeled as its own proximity graph from a **Delaunay triangulation** of cell centroids (`library_key=section`),

$$\mathcal{G}_s = (\mathcal{V}_s, \mathcal{E}_s),$$

so by construction no edges cross section boundaries. For a cell-type pair $(a, b)$, let $N_{ab}$ count graph edges between types $a$ and $b$; significance against spatial randomness comes from label permutation:

$$Z_{ab} = \frac{N_{ab} - \mathbb{E}_{0}[N_{ab}]}{\mathrm{sd}_{0}(N_{ab})},$$

with $\mathbb{E}_0$, $\mathrm{sd}_0$ taken over permutations of the cell-type labels. Condition contrasts are differences of enrichment scores,

$$\Delta z_{ab} = z_{ab}^{\ \text{Plaque}} - z_{ab}^{\ \text{Control}},$$

which is what reveals the plaque's reorganization into **homotypic patches** (VSMC–VSMC $\Delta z \approx +189$, Mac–Mac $+183$, Neutrophil–Neutrophil $+122$) alongside the collapse of healthy Macrophage–VSMC intermixing ($\Delta z \approx -216$). The same contrast restricted to plaque sections (symptomatic − asymptomatic) isolates the macrophage-centred inflammatory interface of culprit lesions.

### 3. Point-Pattern Analysis: Ripley's K and L

Per-cell-type spatial clustering is quantified against complete spatial randomness (CSR). For $n$ points in a window of area $A$ with intensity $\lambda = n/A$:

$$K(r) = \lambda^{-1}\  \mathbb{E}\big[N(r)\big], \qquad \hat{K}(r) = \frac{A}{n(n-1)} \sum_{i \neq j} w_{ij}\  \mathbb{1}\left[d_{ij} \leq r\right],$$

where $N(r)$ counts the further points within distance $r$ of a typical point, and $w_{ij}$ is the edge correction for pairs near the window boundary. Besag's variance-stabilized transform centers CSR at zero:

$$L(r) = \sqrt{\frac{K(r)}{\pi}} - r, \qquad L(r) \begin{cases} > 0 & \text{clustering at scale } r,\\ = 0 & \text{CSR},\\ < 0 & \text{regularity}. \end{cases}$$

### 4. Composition and Anatomical Gradients

Cell-type composition per condition/compartment is the simplex vector $p_c = n_c / \sum_{c'} n_{c'}$ — recovering the classic macrophage/foam-cell expansion (~7% → 34%) with reciprocal loss of contractile VSMC (~81% → 47%). The necrotic-core gradient bins composition by the signed distance field $d(\mathbf{x}, \partial\ \mathrm{NC})$ to the core boundary, showing macrophages peaking in a rim $\sim$100–200 µm around the core with reciprocal VSMC exclusion.

### 5. Leakage-Controlled Machine Learning

Severity/outcome models are evaluated under **patient-stratified grouped cross-validation** (StratifiedGroupKFold): folds preserve the class ratio while keeping donors disjoint,

$$\mathcal{G}_{\text{train}} \cap \mathcal{G}_{\text{test}} = \varnothing \quad \text{at donor level},$$

so no patient's cells can inflate the estimate. Classifiers: gradient-boosted trees (regularized second-order objective, closed-form leaf weights $w_j^{*} = -G_j / (H_j + \lambda)$) and a deep neural network (softmax cross-entropy). Reported metric: AUC $= P(s_i > s_j \mid y_i = 1, y_j = 0)$, mean ± sd over 5 donor-disjoint folds.

**Honest result** (acute-MI platelet cohort, small donor count):

| Model | AUC (5-fold, donor-disjoint) |
|-------|:---:|
| XGBoost | 0.498 ± 0.076 |
| DNN | 0.426 ± 0.029 |

At-chance performance under a leakage-free protocol is itself the methodological point: with single-digit donor counts and patient-level splitting, the honest generalization estimate is near 0.5 — pooled-cell CV would manufacture spurious skill by letting donor-specific signatures leak across folds. This stage serves as a small-N methodology demonstration; the biologically productive arms of the project are the proteome integration and the spatial analysis.

---

## Project Scope

- **Cross-disease platelet atlas.** Integration and batch correction across cohorts; subpopulation identification and annotation with a cardiovascular/thrombo-inflammation lens.
- **Leakage-controlled outcome modeling.** Patient-stratified XGBoost/DNN on platelet subpopulation structure (extends the IJMS 2024 pipeline). **[done]**
- **Transcriptome–proteome integration.** Alignment of the platelet single-cell transcriptome with a public mass-spec platelet proteome. **[done]** Spearman ρ = 0.49, 6,902 shared genes.
- **Spatial/imaging arm.** Xenium carotid atherosclerosis: neighborhood enrichment, Ripley's K, anatomical-compartment mapping, symptomatic contrast, two-panel replication. **[done — see `case_study/`]**
- **Target prioritization (next).** Causal / foundation-model ranking of platelet-driven cardiovascular targets.

## Data Sources (public, verifiable)

| Arm | Dataset | Source |
|---|---|---|
| Proteome | PaxDb v6 integrated human platelet proteome (7,930 proteins, ppm) | pax-db.org `9606-PLATELET-integrated.txt` |
| Transcriptome | Acute-MI platelet scRNA-seq pseudobulk | GEO [GSE269269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269269) |
| Spatial | Xenium human carotid atherosclerosis (Baysor cells, 2 panels, 16 sections) | [Zenodo 17526248](https://doi.org/10.5281/zenodo.17526248) (*Nat Commun* 2025) |

## Repository Layout

```
configs/            defaults.yaml + local.yaml / hpcc.yaml (paths, params, env)
src/platelet_cv/    reusable library (io, qc, integration, ml, proteome, spatial, cluster)
scripts/            runnable stages 00-08 (thin orchestrators), each with results/
case_study/         full narrative, all figures, honest limitations
tests/              unit tests for src/ (pure numpy)
docs/               data sources, data contracts, pipeline index, experiment log
```

## Limitations

- The proteome concordance correlates a **single-cohort scRNA pseudobulk** against an **integrated multi-study proteome** (not matched donors) — a concordance sanity analysis, not paired proteogenomics.
- The spatial arm uses **author-provided segmentation and cell-type labels** (Baysor); the contribution is the spatial-statistics layer, cross-condition contrast, and cross-panel replication — not new segmentation.
- Neighborhood z-scores scale with cell count; comparisons use matched per-section graph construction.

## Author

**Xinru Qiu** — UCR School of Medicine
📧 xinru.qiu@ucr.edu · xinru.reina.qiu@gmail.com · 🐙 [@xqiu625](https://github.com/xqiu625)
