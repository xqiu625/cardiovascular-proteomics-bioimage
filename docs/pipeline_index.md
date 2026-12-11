# Pipeline index

| Stage | Current implementation | Evidence status |
|---|---|---|
| 00 | Dependency and data-root check | Local check available (`make setup`) |
| 01 | GSE269269 per-cell QC (`min_genes=100`, `max_pct_mito=20%`) + v3 `log1p(CP10K)` platelet gate (`max` non-platelet filter, ≥3 markers); no pooled gene filter | Completed locally with SHA-256 manifest (95,621 → 1,177 purified platelets across 10 donors) |
| 02 | HVG/PCA and explicit Harmony or PCA (`random_state` seeded) | Completed locally (`X_pca_harmony`, 30 PCs) with manifest |
| 03 | Seeded Leiden clustering, Wilcoxon markers, composition, UMAP & purity marker table | Completed locally (7 clusters C0–C6, all `PPBP+/PF4+/TMSB4X+`) with manifest |
| 04 | Leakage-free PR/NPR classification from Stage 01 raw counts; in-fold HVG/PCA, donor-weighted cell losses, donor-level pseudobulk L2 LogReg baseline | Completed locally (`dnn`, `pseudobulk_logreg`; `xgboost` optional via `--models`) with manifest |
| 05 | PaxDb `#`-header-aware nonnegative abundance ingest, max-aggregation, `ln(1+ppm)` | Completed locally (7,931 genes) with manifest |
| 06 | Mean log-normalized purified platelet RNA vs reference protein concordance (cell-weighted & donor-balanced) | Completed locally (5,316 shared genes; Spearman ρ = 0.504, Pearson r = 0.428) with manifest |
| 07 | Target prioritization | Not implemented; future work |
| 08 | Section-restricted Delaunay + within-section permutations, per-section & patient-level composition, size-invariant `log2(O/E)`, paired-aware Wilcoxon + MWU + BH-FDR, descriptive pooled Δz, single-section random-label `L(r) − r` envelope | Completed locally (Panel1 & Panel2; Control vs Plaque and Plaque symptomatic vs asymptomatic) with manifests |
| 08 regions | Configurable Xenium Explorer polygon input; supplied author subregion composition & spatial overlay (`Panel1_P9_Pl`) | Completed locally with manifest; `dist_to_NC` remains omitted pending empirical unit verification |
| 99 | Retained-artifact snapshot, manifest SHA-256, arithmetic, and local Markdown link audit | `make audit` |

All scientific writers use protected publication and completion manifests (`src/platelet_cv/outputs.py`). See [reproduce.md](reproduce.md) for exact commands and [claim_traceability.md](claim_traceability.md) for claim-to-artifact provenance.
