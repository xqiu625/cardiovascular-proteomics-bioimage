# Claim traceability after review

The original raw-run manifests are unavailable. A hash of an existing result proves which table was checked; it does not prove which raw data or software generated it. `retained_artifacts.json` records the exact retained/withdrawn files from commit `b33c1a99f797120234e5689a726fa709265ea1a6`. New runs must supply completion manifests before any claim is promoted.

| ID | Statement / output | Input evidence | Code | Status |
|---|---|---|---|---|
| C01 | 6,902 genes; Spearman 0.4908 / Pearson 0.4012 | Submitted RNA–protein CSV and statistics CSV | `src/platelet_cv/proteome.py`; `scripts/99_audit/audit.py` | Arithmetic verified; original raw provenance incomplete |
| C02 | Panel1 pooled macrophage/VSMC composition | Submitted condition-composition CSV | `scripts/08_spatial_imaging/code/make_figures.py` | Descriptive only; no patient-level effect claim |
| C03 | Compartments and cell/region overlay | Historical subregion CSV and Fig7/Fig9 | `region_analysis.py`; supplied author annotations | Retained historical illustration, no new histological inference |
| W01 | Previous 0.498/0.426 AUC | Archived fold/summary CSVs | Previous joint embedding + donor CV | Withdrawn as validation; corrected run pending |
| W02 | Previous neighborhood Δz / symptomatic interface / cross-panel r | Archived neighborhood CSVs and Fig2/4/6 | Previous unblocked permutations | Withdrawn; corrected run pending |
| W03 | L>0 demonstrates clustering | Archived Ripley CSVs and Fig5 | Previous Squidpy output and mislabeled plot | Withdrawn; corrected conditional-label analysis pending |
| W04 | Macrophages peak 100–200 µm from NC | Archived gradient table and Fig8 | Unverified distance conversion | Withdrawn pending distance-unit verification |
| M01 | Fold-isolated gene selection/PCA | Synthetic perturbation tests | `src/platelet_cv/ml.py`; `tests/test_ml.py` | Implementation checked, not cohort validation |
| M02 | Section-restricted permutations | Argument-contract regression test | `src/platelet_cv/spatial.py`; `tests/test_spatial.py` | Implementation checked, full Squidpy/data rerun pending |
| M03 | Correct type-normalized pair counts and scaling | Direct pair-distance and scale-invariance tests | `ripley_label_envelope`; `tests/test_spatial.py` | Numerical self-check, no biological result |

Figure manifests document the December 2026 regeneration from retained tables. Their `inputs_sha256` are processed table hashes; do not relabel those records as historical raw-data manifests. The current overview contains explicit pending-rerun labels.
