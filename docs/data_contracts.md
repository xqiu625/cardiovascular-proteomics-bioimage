# Active data contracts

These contracts describe required inputs and known limits. They do not assert that missing historical inputs were re-verified in December 2026. Candidate future datasets remain in [data_sources.md](data_sources.md).

| Input | Required fields/layout | Interpretation and validation |
|---|---|---|
| GSE269269 | Ten `GSM..._<sample>_{matrix.mtx,features.tsv,barcodes.tsv}.gz` triplets; samples PR1–5/NPR1–5 | Human PBMC preparation, not purified platelets; PR/NPR is plaque rupture status. Raw nonnegative counts required. Historical submitted QC table reports 95,621 input cells, 3,181 gated cells; these are pipeline records, not verified source-paper counts. |
| PaxDb platelet reference | Tab-separated `gene_name`, `abundance` (ppm); `#` metadata comments | Require finite nonnegative values; duplicate symbols aggregate by maximum; save ln(1+ppm). Retained processed table contains 7,931 rows; old prose said 7,930, and the historical raw checksum is unavailable. |
| Xenium Panel1/2 | One `<panel>*final_data.h5ad` each; obs `x_pixel`, `y_pixel`, `final_high_level_celltype`, `original_sample`, `patient`, `condition`, `symptomatic` | Centroids convert by ×0.2125 to µm; do not use erroneous deposited x_um/y_um. Require complete grouping metadata and one patient/group per section. |
| Region overlay | Panel1_P9_D Xenium Explorer CSV, two metadata rows followed by X/Y/Selection | Must correspond to Panel1_P9_Pl, with X/Y in µm. Region definitions and cell types are supplied by source authors. |

[Zenodo 17526248](https://zenodo.org/records/17526248) documents adjacent sections separated by 5 µm and 111 shared core genes across the panels. The supplied region boundaries derive from a cardiovascular pathologist's histology annotations. These are technical consistency data, not independent cohort validation or molecular-only region inference.

The `dist_to_NC` field's units were not verified. It is not converted or analyzed by the repaired region script. Restore that analysis only with a primary-source unit definition or a checked distance calculation in one coordinate frame.

For every restored input, record its accession/version, file checksum, relevant columns, normalization state, sample/patient mapping and license. Verify these against the deposit and paper before interpreting new results. Current manifests record the actual files and software used by each run.
