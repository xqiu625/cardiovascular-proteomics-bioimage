# Cardiovascular Proteomics & Spatial Bioimage Analysis

[![Python >=3.11](https://img.shields.io/badge/python-%3E%3D3.11-blue.svg)](pyproject.toml)
[![Tests](https://img.shields.io/badge/tests-31%20passing-brightgreen.svg)](tests/)
[![Provenance](https://img.shields.io/badge/provenance-SHA--256%20manifests-teal.svg)](docs/claim_traceability.md)
[![Spatial Data](https://img.shields.io/badge/Xenium%20data-CC--BY--4.0-orange.svg)](https://doi.org/10.5281/zenodo.17526248)

An auditable, end-to-end computational pipeline for **platelet multi-omics** (acute MI scRNA-seq + PaxDb reference proteomics) and **human carotid atherosclerosis spatial bioimaging** (10x Xenium + pathologist-annotated histology). This project extends the platelet transcriptomics line of [Qiu et al., *IJMS* 2024](https://doi.org/10.3390/ijms25115941) with strict anti-leakage validation, section-restricted spatial statistics, and SHA-256 completion manifests.

![Cardiovascular Multi-Omics & Spatial Bioimage Overview](case_study/figures/fig0_graphical_abstract.png)

> **Scope note:** Arm 1 (circulating platelets in acute MI) and Arm 2 (carotid plaque tissue sections) come from **independent public cohorts**. They are analyzed as two complementary descriptive & methodological arms—no mechanistic cross-cohort link or clinical diagnostic utility is claimed.

---

## Pipeline Architecture & Anti-Leakage Design

Every stage reserves outputs with exclusive file locks, publishes atomically, and writes a SHA-256 completion manifest (`*.manifest.json`) verified by downstream stages and `make audit`.

```mermaid
flowchart LR
    subgraph ARM1["Arm 1 · Platelet Multi-Omics (GSE269269 + PaxDb)"]
        A0["Raw 10x Triplets<br/>95,621 PBMC · 10 donors"] --> A1["Stage 01 · Per-Cell QC<br/>v3 log1p(CP10K) Gate<br/>1,177 pure platelets"]
        A1 -->|"Raw counts only<br/>(no pooled HVG/PCA)"| A4["Stage 04 · Leakage-Free ML<br/>Donor-Disjoint 5-Fold CV<br/>In-Fold HVG/PCA + Scaling"]
        A1 --> A2["Stage 02 · Harmony<br/>Batch Integration (30 PCs)"]
        A2 --> A3["Stage 03 · Leiden<br/>Subpops + Purity Markers"]
        P0["PaxDb Reference<br/>7,931 platelet proteins"] --> A5["Stage 05 · Proteome Ingest<br/>ln(1 + ppm)"]
        A2 --> A6["Stage 06 · RNA–Protein<br/>Reference Concordance"]
        A5 --> A6
    end

    subgraph ARM2["Arm 2 · Carotid Plaque Spatial Bioimaging (Zenodo 17526248)"]
        S0["Xenium Panel 1 & 2<br/>16 sections · 4 paired pts"] --> S1["Stage 08 · Spatial Stats<br/>×0.2125 µm/px Calibration<br/>Section-Restricted Delaunay"]
        S0 --> S2["Stage 08 · Histology Overlay<br/>Author Subregions & Polygons"]
        S1 --> S3["Patient Composition,<br/>Size-Invariant log2(O/E) &<br/>Ripley L(r)−r Envelopes"]
    end

    A3 & A4 & A6 & S2 & S3 --> AUD["Stage 99 · make report & make audit<br/>SHA-256 Manifests · Arithmetic · Link Checks"]
```

---

## Arm 1 · Platelet Multi-Omics (Acute MI scRNA-seq + PaxDb Proteome)

### 1. Purified Platelet Gating, Harmony Integration & Lineage Purity
Per-cell `log1p(CP10K)` gating (`min_platelet_score ≥ 2.0`, `≥ 3` canonical platelet markers, and `max` across 17 non-platelet leukocyte/RBC lineage markers `≤ 3.5` with `margin ≥ 0.5`) isolates **1,177 purified platelet/MK-like cells (1.27%)** from 93,002 QC-passing PBMC cells across 10 donors—eliminating the monocyte, T/B/NK, neutrophil, basophil, and erythrocyte contamination present in the legacy raw-count mean gate. Across all 7 Harmony/Leiden subpopulations (`C0–C6`), canonical platelet transcripts (`PPBP`, `PF4`, `TMSB4X`, `NRGN`, `GP9`, `ITGA2B`, `TUBB1`) are strongly enriched while contaminant markers (`PTPRC`, `CD3E`, `CD79A`, `NKG7`) remain near zero.

![Platelet QC Gating, Harmony UMAP and Lineage Purity](case_study/figures/fig10_platelet_qc_and_subpops.png)

### 2. Unmatched RNA–Protein Reference Concordance
Aligning mean `log1p`-normalized RNA from the 1,177 purified platelets against `ln(1 + ppm)` from the integrated PaxDb human platelet proteome yields **5,316 shared genes** with **Spearman ρ = 0.504** and **Pearson r = 0.428** (donor-balanced RNA mean: **ρ = 0.453**, **r = 0.411**)—improving over the unpurified legacy gate (`ρ = 0.491, r = 0.401`). Canonical platelet structural and secretory proteins (`TMSB4X`, `PPBP`, `PF4`, `ACTB`, `TUBB1`, `MYH9`) sit at the high-abundance apex of both modalities.

![Platelet RNA-Protein Reference Concordance](case_study/figures/fig3_rna_protein_concordance.png)

### 3. Leakage-Free Donor-Disjoint Classification (PR vs. NPR)
Stage 04 consumes **raw Stage 01 QC counts** directly (rejecting any jointly integrated `.h5ad`), splits the 10 donors (5 plaque-rupture `PR`, 5 non-plaque-rupture `NPR`) into class-stratified folds first, and fits gene selection, PCA, and scaling strictly inside each training fold. On this small donor sample (`n = 10`), neither a donor-level pseudobulk L2 logistic regression (**donor OOF AUC = 0.52**) nor a donor-weighted binary DNN (**donor OOF AUC = 0.12**, cell-level fold mean **0.34 ± 0.24**) separates PR from NPR above chance—an honest negative validation demonstrating why donor-disjoint evaluation prevents inflated biomarker claims.

![Leakage-Free Donor-Disjoint Cross-Validation](case_study/figures/fig11_ml_donor_cv.png)

---

## Arm 2 · Human Carotid Atherosclerosis Spatial Bioimaging

### 1. Single-Cell Spatial Histology & Anatomical Subregion Atlas
Using pixel-to-micron calibrated Xenium centroids (`× 0.2125 µm/px`) overlaid with pathologist-annotated histological polygons from [Zenodo 17526248](https://zenodo.org/records/17526248), spatial tissue mapping resolves the concentric architecture of advanced human carotid plaques: **macrophages dominate the necrotic core (`NC`, 50.6%) and fibrous cap (`FC`, 50.5%)**, whereas **VSMCs dominate the outer `Media` (79.8%) and `Intima` (63.0%)**, and **neutrophils/macrophages enrich in `Lumen` and `Thrombus`**.

| Spatial Cell Map & Pathologist Polygons (`Panel1_P9_Pl`) | Cell-Type Composition by Plaque Subregion (`Panel 1`) |
| :---: | :---: |
| ![Xenium Carotid Plaque Spatial Map](case_study/figures/fig9_spatial_map_P9.png) | ![Subregion Cell Composition](case_study/figures/fig7_composition_by_subregion.png) |

### 2. Control vs. Plaque Cellular Remodeling (Pooled & Per-Patient)
Across Panel 1 (`120,164` cells; `4` Control and `12` Plaque patients, including **4 paired patients** contributing both Control and Plaque sections), macrophages expand from **6.9% → 34.0%** of pooled cells (patient median **5.7% → 27.4%**, paired median shift **+13.3%**, MWU `q_BH = 0.009`), while VSMCs contract from **80.5% → 47.4%** (patient median **83.8% → 55.7%**, paired median shift **−22.4%**, MWU `q_BH = 0.079`).

![Control vs Plaque Cellular Composition](case_study/figures/fig1_composition_condition.png)

### 3. Section-Restricted Neighborhood Enrichment & Conditional Ripley Envelopes
Both the Delaunay graph and label permutations strictly respect section boundaries (`library_key="original_sample"`). Computing size-invariant **log₂(O/E)** per section reveals a critical methodological insight: **Macrophage–VSMC spatial segregation deepens in plaques** (patient median `log₂(O/E)` `−0.32 → −1.00`, MWU `p = 0.013`, `q_BH = 0.21`), whereas raw pooled `Δz` heavily overstates homotypic changes because `|z|` scales with cell count `√N`. For point-pattern geometry, type-normalized `L(r) − r` on `Panel1_P9_Pl` is evaluated against a **95% pointwise conditional random-label envelope** preserving tissue coordinates and cell-type counts rather than comparing against zero.

![Section-Restricted Spatial Neighborhood Enrichment](case_study/figures/fig2_descriptive_delta.png)

![Single-Section Ripley L-r Conditional Random-Label Envelope](case_study/figures/fig5_ripley_label_envelope.png)

---

## Quickstart & Verification

```bash
# 1. Install editable package with analysis extras (Python >= 3.11)
python -m pip install -e '.[singlecell,ml,spatial,reporting,dev]'

# 2. Run unit & stage-entry tests (31 tests)
make test
make smoke

# 3. Rebuild all figures and verify manifests, arithmetic & links
make report
make audit
```

See [docs/reproduce.md](docs/reproduce.md) for raw data download instructions, stage-by-stage CLI commands, and SLURM submission examples. Scientific stages refuse to overwrite existing outputs unless `outputs.overwrite: true` is explicitly set in the config.

---

## Data Sources & Repository Layout

| Layer | Public Source | Scope & Caveats |
|---|---|---|
| **Transcriptome** | [GSE269269](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269269) | Acute MI PBMC 10x triplets (`5 PR`, `5 NPR` donors); purified via per-cell v3 platelet gate (`1,177` cells) |
| **Proteome** | [PaxDb](https://www.pax-db.org/) (`9606-PLATELET-integrated.txt`) | Unmatched human platelet abundance reference (`7,931` genes, `ln(1 + ppm)`) |
| **Spatial** | [Zenodo 17526248](https://doi.org/10.5281/zenodo.17526248) (CC-BY-4.0) | Author-processed carotid Xenium (`Panel 1` & `Panel 2` adjacent sections, 111 shared core genes) + pathologist polygons |

```text
├── src/platelet_cv/       # Reusable library: QC, Harmony, Leiden, leakage-free ML, PaxDb, spatial stats, manifest IO
├── scripts/               # Runnable stages (00–06, 08, 99_audit), SLURM submit scripts, compact CSVs & manifests
├── case_study/            # Narrative synthesis, figure scripts, and verified PNG/PDF figures
├── configs/               # defaults.yaml + local.yaml / hpcc.yaml environment overrides
├── docs/                  # Data contracts, claim traceability ledger, reproduction guide, review resolution
├── tests/                 # 31 unit & workflow regression checks (leakage, permutations, paired stats, manifests)
└── archive/               # Unchanged pre-review withdrawn outputs preserved for audit transparency
```

---

## Audit & Provenance Notes

<details>
<summary><strong>December 2026 Review Resolution & Withdrawn Pre-Review Outputs</strong></summary>

- Earlier pre-review ML AUCs (jointly fitted PCA), unblocked cross-section neighborhood Δz (`+188.6 / +182.6 / −216.3`), uncentered Ripley `L > 0` plots, and `dist_to_NC` gradient claims are [withdrawn and archived unchanged](archive/pre_review_b33c1a9/README.md).
- All active tables and figures in this repository were regenerated end-to-end from raw public inputs with verified SHA-256 completion manifests; see [docs/claim_traceability.md](docs/claim_traceability.md) and [docs/review_resolution_20261211.md](docs/review_resolution_20261211.md).
- Cross-panel Xenium agreement (`Panel 1` vs. `Panel 2`) reflects technical consistency on adjacent sections sharing 111 core genes, not independent cohort replication. Cell segmentation, labels, and histological regions are supplied by the original deposit authors.
- Stage 04 local verification ran `dnn` and `pseudobulk_logreg`; `xgboost` is supported via `--models xgboost,dnn,pseudobulk_logreg` when `xgboost` is installed.
- Future work (not implemented here): cross-disease platelet atlas, clinical outcome modeling, segmentation benchmarks, and Stage 07 target prioritization.

</details>

See the full [case study](case_study/README.md) for detailed biological interpretation and statistical boundaries.

**Xinru Qiu** · UCR School of Medicine · [GitHub](https://github.com/xqiu625) · xinru.qiu@ucr.edu
