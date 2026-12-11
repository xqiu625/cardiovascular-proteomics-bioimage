> Planning/background document. Proposed aims and tools below are not completed results. The current implemented scope and pending reruns are recorded in [pipeline_index.md](pipeline_index.md).

# Roadmap — Cardiovascular Proteomics & Spatial Analysis

Series follow-up to IJMS 2024 (doi:10.3390/ijms25115941). Status legend: 🔲 planned · 🟡 in progress · 🟢 done.

## P0 — Foundation
1. 🔲 Register datasets + run data-fidelity checks (A1 cohorts; A3 MS proteome). -> docs/data_sources.md
2. 🔲 Data contracts (cohorts, conditions, donor/severity labels, units). -> docs/data_contracts.md
3. 🔲 Stage 00 env/data check; Stage 01 ingest + QC (platelet-identity gating).

## P1 — A1 cross-disease platelet CV atlas
4. 🔲 Stage 02 integration + batch correction across cohorts.
5. 🔲 Stage 03 subpopulation ID + annotation (anchor to IJMS 21-consensus markers; add CV states).

## P2 — A2 ML severity/outcome
6. 🔲 Stage 04 XGBoost + DNN outcome models with donor-level CV (extend IJMS pipeline).

## P3 — A3 transcriptome-proteome
7. 🔲 Stage 05 MS platelet-proteome ingest + QC/normalization.
8. 🔲 Stage 06 transcriptome-proteome integration (concordance, protein-level markers).

## P4 — A4 target prioritization
9. 🔲 Stage 07 causal / FM target prioritization for platelet-driven CV targets.

## P5 — Write-up
10. 🔲 submission/ manuscript; hybrid/subscription CV/thrombosis venue (see decisions.md).

## P6 — A5 spatial/imaging cardiovascular arm (OPTIONAL)
11. 🔲 Register imaging datasets (done in data_sources.md §4: Xenium carotid GSE247238/GSE294291;
    CosMx coronary GSE277441; Kuppe 2022 MI Visium; Kanemaru 2023 healthy-heart control).
12. 🔲 Stage 08 spatial/imaging: segmentation (Baysor/Cellpose) + registration + spatial-neighborhood
    statistics on the image-bearing datasets (§4a).
13. 🔲 Decide integration with the platelet line (MI context links GSE269269 §2 <-> Kuppe MI §4b) or
    keep A5 as a standalone spatial methods increment.

### A5 build note (2026-07-24)
Stage 08 is built on **spatialproteomics** (Meyer-Bender 2026, Nat Methods) + **squidpy** — reuse,
don't reinvent segmentation/phenotyping/spatial-stats. Analysis design in
`docs/A5_spatial_imaging_plan.md`; toolbox + ecosystem in `docs/related_work.md`.

## P7 — A6 (OPTIONAL, methods/benchmark) — cell-phenotyping benchmark for multiplexed imaging
14. 🔲 Leakage-aware benchmark of cell-phenotyping on multiplexed-imaging data:
    **gating vs astir vs Leiden vs an imaging/cell foundation model**, scored against human
    annotation where available (Meyer-Bender 2026 provides a human-annotated lymphoma set; use CV
    imaging §4a as the application). Metrics: accuracy vs annotators, robustness to spillover/batch,
    uncertainty calibration. Turns A5 from an application into a methods benchmark.

## Current Verified Scope

Active, verified outputs and evidence boundaries are tracked in [pipeline_index.md](pipeline_index.md) and [claim_traceability.md](claim_traceability.md). Pre-review unblocked neighborhood enrichment Δz and Ripley outputs are [withdrawn and archived](../archive/pre_review_b33c1a9/README.md).
