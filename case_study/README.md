# Exploratory cardiovascular transcriptome, proteome and spatial analysis

This case study combines two separate descriptive arms: platelet RNA–protein reference concordance and vascular tissue composition. It does not establish a mechanistic link between the platelet cohort and the spatial tissue cohort. See the [project overview](../README.md), [claim ledger](../docs/claim_traceability.md) and [reproduction instructions](../docs/reproduce.md).

![Overview](figures/fig0_graphical_abstract.png)

## Platelet reference concordance

The retained GSE269269/PaxDb result table has 6,902 shared gene symbols. Recalculation yields Spearman ρ=0.4908 and Pearson r=0.4012. RNA is a cell-weighted mean of log1p-normalized expression; protein is ln(1+ppm). The source cohort and the integrated proteome are not matched by donor, and original raw-run provenance is incomplete. These numbers describe the submitted table, not an independently reproduced raw-data analysis.

![Concordance](figures/fig3_rna_protein_concordance.png)

## Descriptive tissue composition

The retained Panel1 table records approximately 7%→34% macrophages and 81%→47% VSMC among pooled control/plaque cells. These percentages weight cells, not patients. They do not provide a patient-level confidence interval or establish that a disease causes a cellular change.

![Composition](figures/fig1_composition_condition.png)

Composition within supplied anatomical compartments and the spatial overlay below use the source authors' cell labels and pathologist-annotated regions. They are retained historical descriptive figures, not newly inferred compartments or independently rerun source data.

![Supplied anatomical compartments](figures/fig7_composition_by_subregion.png)
![Cells and supplied histology](figures/fig9_spatial_map_P9.png)

## Corrections and pending reruns

The previous neighborhood maps, symptomatic contrast, cross-panel Δz correlation, Ripley plot and necrotic-core gradient are [withdrawn](../archive/pre_review_b33c1a9/README.md). The earlier ML scores used a jointly fitted representation and are also withdrawn as validation results.

The corrected code uses section-restricted neighborhood permutations, outputs per-section results, and labels pooled z-score contrasts as descriptive. The point-pattern code uses type-specific counts and a common tissue window, with an explicit random-label envelope; it does not use L>0 as a clustering criterion. PR/NPR classifiers select genes and fit PCA inside donor folds. No corrected cohort-level results are claimed until those jobs run with verified inputs.

Both Xenium panels use adjacent sections of the same samples and share 111 core genes. Their agreement can assess technical consistency, not independent biological replication. Histological regions were defined by a cardiovascular pathologist and transferred to Xenium images; the analysis is therefore not based purely on molecular data. These design details and the centroid conversion factor come from the [original deposit](https://zenodo.org/records/17526248).

The recorded historical HPC paths no longer existed when checked on 2026-12-11. No replacement 302038 directory was found in the two checked project roots. Raw-data reruns, original provenance recovery and the units of `dist_to_NC` remain outstanding.
