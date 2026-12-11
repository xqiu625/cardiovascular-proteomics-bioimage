# Exploratory Cardiovascular Transcriptome, Proteome & Spatial Bioimage Case Study

This case study synthesizes two independent descriptive arms—**purified platelet multi-omics** (acute MI scRNA-seq + PaxDb reference proteomics) and **human carotid atherosclerosis spatial bioimaging** (10x Xenium + pathologist histology). It does not establish a mechanistic link between circulating platelets and carotid plaque tissue. See the [project overview](../README.md), [claim traceability ledger](../docs/claim_traceability.md), and [reproduction guide](../docs/reproduce.md).

![Overview](figures/fig0_graphical_abstract.png)

## 1. Platelet Purification, Subpopulations & Reference Concordance

Strict per-cell `log1p(CP10K)` gating (`min_platelet_score >= 2.0`, `>= 3` platelet markers, `max` across 17 non-platelet lineage markers `<= 3.5`, `margin >= 0.5`) isolates **1,177 purified platelets (1.27%)** from 93,002 QC-passing PBMC cells across 10 acute MI donors (5 PR, 5 NPR). All 7 Harmony/Leiden clusters express `PPBP/PF4/TMSB4X` in ~100% of cells with minimal leukocyte/RBC contamination.

![Platelet QC Gating and Subpopulations](figures/fig10_platelet_qc_and_subpops.png)

Across **5,316 shared genes** between purified platelet pseudobulk RNA and the integrated PaxDb platelet proteome (`ln(1 + ppm)`), concordance reaches **Spearman ρ = 0.504** and **Pearson r = 0.428** (donor-balanced RNA mean: **ρ = 0.453**, **r = 0.411**). Because GSE269269 and PaxDb are unmatched cohorts, this quantifies baseline reference agreement rather than paired proteogenomics.

![RNA-Protein Concordance](figures/fig3_rna_protein_concordance.png)

## 2. Leakage-Free Donor-Disjoint Classification (PR vs. NPR)

Stage 04 consumes raw Stage 01 QC counts directly, stratifies the 10 donors before any feature engineering, and fits HVG selection, PCA, and scaling strictly inside each training fold. Both donor-level pseudobulk L2 logistic regression (**donor OOF AUC = 0.52**) and donor-weighted binary DNN (**donor OOF AUC = 0.12**, cell-level fold mean **0.343 ± 0.244**) show null separation on `n = 10` donors—confirming no generalizable PR/NPR platelet signature is supported at this sample size.

![Donor-Disjoint ML Validation](figures/fig11_ml_donor_cv.png)

## 3. Carotid Plaque Cellular Composition & Histology Overlay

In Panel 1 (`120,164` cells across 16 sections; 4 Control patients and 12 Plaque patients, including 4 paired Control/Plaque patients), macrophages rise from **6.9% → 34.0%** of pooled cells (patient median **5.7% → 27.4%**, paired median shift **+13.3%**, MWU `q_BH = 0.009`), while VSMCs decline from **80.5% → 47.4%** (patient median **83.8% → 55.7%**, paired median shift **−22.4%**, MWU `q_BH = 0.079`).

![Control vs Plaque Composition](figures/fig1_composition_condition.png)

Overlaying calibrated Xenium centroids (`× 0.2125 µm/px`) with pathologist-annotated polygons in `Panel1_P9_Pl` (`n = 17,470` cells) and summarizing across plaque subregions confirms macrophage enrichment in the necrotic core (`NC`, 50.6%) and fibrous cap (`FC`, 50.5%), versus VSMC dominance in `Media` (79.8%) and `Intima` (63.0%).

![Plaque Subregion Composition](figures/fig7_composition_by_subregion.png)
![Xenium Spatial Map Panel1_P9_Pl](figures/fig9_spatial_map_P9.png)

## 4. Section-Restricted Neighborhood Enrichment & Ripley Envelopes

Computing Delaunay graphs and permutations strictly within `original_sample` and quantifying size-invariant `log2(O/E)` per section highlights stronger Macrophage–VSMC segregation in Plaque (patient median `−0.32 → −1.00`, MWU `p = 0.013`, `q_BH = 0.21`, exploratory) while illustrating how pooled `Δz` is inflated by unequal cell counts (`N`). Single-section `L(r) − r` curves are evaluated against a 95% pointwise tissue-conditioned random-label envelope rather than zero.

![Spatial Neighborhood Enrichment](figures/fig2_descriptive_delta.png)
![Ripley Conditional Random-Label Envelope](figures/fig5_ripley_label_envelope.png)

## Provenance & Methodological Limits

- All pre-review ML AUCs, unblocked neighborhood Δz plots, uncentered Ripley outputs, and `dist_to_NC` gradient claims remain [withdrawn and archived](../archive/pre_review_b33c1a9/README.md).
- Both Xenium panels measure adjacent 5 µm sections sharing 111 core genes; cross-panel consistency is technical, not independent cohort replication.
- Cell types and histological regions come from the [original Zenodo 17526248 deposit](https://zenodo.org/records/17526248); `dist_to_NC` remains excluded pending empirical polygon-distance unit verification.
