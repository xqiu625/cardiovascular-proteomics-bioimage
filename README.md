# Cardiovascular Proteomics & Spatial Analysis

Exploratory analysis of platelet scRNA-seq, a reference platelet proteome, and author-processed Xenium data from human carotid atherosclerosis. This project follows the platelet transcriptomics work of [Qiu et al., IJMS 2024](https://doi.org/10.3390/ijms25115941).

![Analysis overview](case_study/figures/fig0_graphical_abstract.png)

**Status after the December 2026 code review:** the analysis code and reporting have been corrected. Earlier ML AUC, neighborhood-enrichment and Ripley outputs are [withdrawn and preserved](archive/pre_review_b33c1a9/README.md). Corrected cohort runs remain pending because the recorded HPC inputs/environment could not be located. The retained descriptive tables have been checked arithmetically; their original raw-run provenance is incomplete. See the [claim ledger](docs/claim_traceability.md) and [reproduction instructions](docs/reproduce.md).

## Retained descriptive observations

**RNA–protein concordance.** Across 6,902 shared genes, the submitted expression table gives Spearman ρ = 0.4908 and Pearson r = 0.4012. RNA is the mean log1p-normalized expression of QC-gated cells from GSE269269; protein is ln(1 + ppm) from the integrated PaxDb platelet reference. These are unmatched cohorts, so this is a reference-concordance analysis, not paired proteogenomics or a measure of explained clinical variation.

![Reference concordance](case_study/figures/fig3_rna_protein_concordance.png)

**Xenium cell composition.** In the retained Panel1 table, macrophages comprise approximately 7% of pooled control cells and 34% of pooled plaque cells; VSMC comprise approximately 81% and 47%. These are cell-weighted descriptive proportions, not patient-level effect estimates. The supplied Panel1 dataset was recorded as 120,164 cells across 16 sections; it is not the combined cell count of both panels.

![Descriptive composition](case_study/figures/fig1_composition_condition.png)

The [case study](case_study/README.md) explains the scope and evidence limits.

## Corrected methods

- **PR/NPR classification:** use per-cell QC counts with no pooled gene filtering. Split the 10 donors into class-stratified folds first. Within each training fold, select genes by variance of log1p-normalized expression, fit PCA, and transform held-out cells using that fitted basis. DNN scaling is also fitted on training data. XGBoost and a binary DNN (`BCEWithLogitsLoss`) report cell-level AUC with donor-disjoint folds. This is not severity/outcome prediction or a patient-level AUC. The previous 0.498/0.426 AUCs do not validate this corrected pipeline.
- **Spatial neighborhood enrichment:** both the Delaunay graph and label permutations respect `original_sample`. Outputs include section-level metadata, compositions and enrichment. Pooled Plaque−Control and symptomatic−asymptomatic Δz remain descriptive; no patient-level significance is claimed.
- **Point patterns:** for each type c in one section, count ordered non-self pairs within r, normalize by that type's `n_c(n_c−1)` and the common convex-hull area A, and plot `sqrt(K_c(r)/π)−r`. A 95% pointwise random-label envelope preserves the observed tissue coordinates and type count. No edge correction is applied. This is conditional random labeling, not complete spatial randomness; a positive curve alone is not evidence of clustering. The largest section is a descriptive example, not a cohort inference.
- **Reference correlation:** RNA is averaged after per-cell library-size normalization and log1p. Protein is log1p(ppm), collapsed by maximum abundance for duplicate symbols. Spearman is Pearson correlation of average ranks, which handles tied values. No claim is based on an exact p-value of zero.

The [Zenodo deposit](https://zenodo.org/records/17526248) specifies that the two panels were measured on adjacent sections of the same samples and share 111 core genes. Cross-panel agreement is technical consistency, not independent cohort replication. Segmentation, cell types and histological regions are supplied by the original authors; this project does not infer histology from molecular data alone. Pixel centroids are converted to micrometers by multiplying by 0.2125, as instructed by the deposit. The earlier necrotic-core distance claim is withdrawn until that separate distance field's units are verified.

## Run and verify

```bash
python -m pip install -e '.[singlecell,ml,spatial,reporting,dev]'
make test
make smoke
make audit
make report
```

`make report` explicitly rebuilds derived figures. Scientific stages refuse existing outputs unless `outputs.overwrite` is explicitly enabled in the selected config. Requested Harmony failures stop the run. Each completed run records source hashes, software versions, input/output checksums, arguments and config in a manifest. A set of files is complete only when its manifest verifies.

See [docs/reproduce.md](docs/reproduce.md) for data layout, exact stage commands, SLURM use and current limitations. Edit `configs/hpcc.yaml` for an existing data directory and activate the analysis environment before submitting; no previous lab environment path is assumed.

## Data and repository

| Layer | Source | Scope |
|---|---|---|
| Transcriptome | [GSE269269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269269) | PBMC-derived platelet/MK-like gate; 5 PR and 5 NPR donors |
| Proteome | [PaxDb](https://www.pax-db.org/) human platelet reference | Integrated, unmatched abundance reference; historical source checksum unavailable |
| Spatial | [Zenodo 17526248](https://doi.org/10.5281/zenodo.17526248), CC-BY-4.0 | Author-processed Xenium, adjacent-section panels and supplied histology |

`src/platelet_cv/` contains reusable analysis and output handling; `scripts/` contains runnable stages and compact result tables; `tests/` contains regression checks; `docs/` records data contracts and evidence status; `archive/pre_review_b33c1a9/` contains withdrawn outputs.

Cross-disease atlas construction, clinical outcome prediction, segmentation benchmarks and target prioritization are future work, not completed results in this repository.

**Xinru Qiu** · UCR School of Medicine · [GitHub](https://github.com/xqiu625) · xinru.qiu@ucr.edu
