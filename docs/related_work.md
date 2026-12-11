> Planning/background document. Proposed aims and tools below are not completed results. The current implemented scope and pending reruns are recorded in [pipeline_index.md](pipeline_index.md).

# 302038 — Related Work

## Anchor for the imaging arm (A5/A6)
- **Meyer-Bender M, Vöhringer H, Schniederjohann C, … Bruch PM, Huber W. "Spatialproteomics: an
  interoperable toolbox for analyzing highly multiplexed fluorescence image data." Nature Methods
  (2026).** doi:10.1038/s41592-026-03155-1. Package: `github.com/sagar87/spatialproteomics` (Python,
  xarray; scverse-interoperable via anndata + spatialdata; wraps squidpy).
  - **Why it matters here:** it is the end-to-end toolbox for exactly the Stage 08 pipeline we need —
    segmentation (Cellpose/StarDist/Mesmer wrappers) -> image processing (thresholding/filtering) ->
    protein quantification (expression matrix) -> cell phenotyping (decision-tree **gating**, **astir**
    probabilistic w/ uncertainty, spatially-aware **Leiden**) -> neighborhood + spatial statistics
    (squidpy neighborhood enrichment, **Ripley's K/Cross-K**, homophily, Shannon diversity) ->
    export to anndata/spatialdata. Handles **gigapixel whole-slide** images via Dask; zarr on-disk
    for larger-than-memory.
  - **Demo/design we borrow:** 132 B-cell lymphoma patients (CODEX/PhenoCycler; TMA cores + 5 WSIs,
    6.6M cells); cell-type composition + neighborhood composition + spatial statistics vary with
    disease grade, and an **LDA separates reactive LN -> indolent -> aggressive** (top features:
    cell abundances, homophily, connectivity). Ripley's K shows spatial clustering is lost with
    aggressiveness. -> template for a cardiovascular lesion-stage / MI-zone analysis (see
    `A5_spatial_imaging_plan.md`).
  - **Gaps it leaves (our opening):** the paper compares packages by feature table but does NOT
    rigorously benchmark the **cell-phenotyping** step; it reports astir-vs-human disagreement
    (~17% "Other"), spillover artifacts, and batch-dependent Leiden clusters, and falls back to
    human-in-the-loop thresholding. No imaging/cell **foundation models** are used. -> Aim A6
    (leakage-aware phenotyping benchmark; classical vs FM).

## Ecosystem it plugs into (tools for Stage 08)
- **squidpy** — Palla G et al. Nat Methods 19:171 (2022). Spatial neighborhood enrichment, Ripley's
  K, graph stats. Backbone for our spatial-statistics step.
- **spatialdata** — Marconato L et al. Nat Methods 22:58 (2025). Unified spatial data structure;
  lets us hold Xenium/CosMx images + segmentation + matrices together, and co-analyze spatial
  transcriptomics + proteomics.
- **scverse / anndata** — Virshup I et al. Nat Biotechnol 41:604 (2023). The single-cell ecosystem
  our transcriptomic stages (01–07) already use — imaging arm stays interoperable with them.
- **astir** — Geuenich MJ et al. Cell Systems 12:1173 (2021). Probabilistic cell-type assignment
  with uncertainty (a benchmark contender in A6).
- **MESA** — Ding DY et al. Nat Genet 57:910 (2025). Multiomics & Ecological Spatial Analysis
  (tissue-state quantification).
- **Segmentation:** Cellpose (Stringer 2021, Nat Methods 18:100), StarDist (Schmidt 2018, MICCAI),
  Mesmer (Greenwald 2022, Nat Biotechnol 40:555), **Baysor** (used for the Xenium carotid dataset).
- **Emerging FM angle:** CytoVI (Ingelfinger 2025, bioRxiv 2025.09.07.674699) — deep generative
  modeling of antibody-based single-cell — signals the field moving toward FMs for imaging (A6).

## How this positions 302038
- A5 lets us **reuse** a peer-reviewed, scverse-interoperable toolbox rather than reinvent
  segmentation/phenotyping — fast, credible, and in our reproducible-package style.
- A6 turns the imaging arm into a **methods/benchmark** contribution (our niche: scfm-benchmark,
  CausalTrapBench) instead of only an application — and adds the foundation-model angle the paper omits.
