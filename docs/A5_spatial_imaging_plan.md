> Planning/background document. Proposed aims and tools below are not completed results. The current implemented scope and pending reruns are recorded in [pipeline_index.md](pipeline_index.md).

# 302038 — Aim A5 analysis plan (spatial / imaging cardiovascular arm)

**Optional scope:** cardiovascular *tissue* (heart/artery), added to build bioimage +
spatial-statistics capability. Design mirrors the lymphoma-grade analysis in Meyer-Bender 2026
(Nat Methods; see `related_work.md`), transposed to cardiovascular disease severity.

## Hypothesis
Tissue spatial organization — cell-type composition, cellular neighborhoods, and spatial clustering
statistics — changes systematically with **cardiovascular disease severity** (atherosclerotic lesion
stage; or myocardial-infarction zone), and these spatial descriptors separate severity classes better
than composition alone.

## Datasets (from data_sources.md §4)
- **Primary imaging (segmentation-bearing):** Xenium carotid atherosclerosis — GSE247238 + GSE294291
  (Baysor segmentation, H&E/DAPI). Severity axis: early vs advanced plaque.
- **Second imaging platform:** CosMx/GeoMx coronary — GSE277170/GSE277441 (multiplex IF).
- **MI context (spatial stats on public .h5ad):** Kuppe 2022 Visium — MI zones (control/RZ/BZ/IZ/FZ).
- **Healthy control/reference:** Kanemaru 2023 (open ArrayExpress raw carries H&E).

## Pipeline (Stage 08; built on spatialproteomics + squidpy)
1. **Ingest** images + panels into a spatialproteomics/spatialdata object (or squidpy AnnData for
   Xenium/CosMx cell tables).
2. **Segmentation** (image-bearing sets): use provided Baysor masks where available; else Cellpose/
   StarDist via spatialproteomics wrappers. Record method + params (data contract).
3. **Image processing + quantification:** thresholding/filtering; per-cell expression matrix.
4. **Phenotyping:** decision-tree marker **gating** (auditable; same paradigm as our platelet
   `qc.marker_score`/`platelet_gate`) as primary; astir/Leiden as alternates (feeds A6).
5. **Spatial statistics (squidpy):** neighborhood enrichment, **Ripley's K/Cross-K**, homophily,
   Shannon diversity; cellular-neighborhood clustering.
6. **Feature build:** per-section vectors = cell-type abundances + neighborhood abundances +
   morphology (mean cell area) + spatial-stat summaries.
7. **Model:** LDA (and a held-out ML classifier) to separate severity classes; report top
   discriminative features (expect composition + homophily/connectivity, per the lymphoma template).

## Deliverables
- A reproducible Stage 08 (spatialproteomics/squidpy) + a severity-vs-spatial-organization figure set.
- Optional link back to the platelet line: MI context connects GSE269269 (platelet/MK scRNA, §2)
  with Kuppe MI spatial zones (§4b) — platelet/megakaryocyte localization across MI zones.

## Caveats
- Xenium/CosMx are *tissue* single-cell imaging (immune/vascular/stromal cells), not platelet-purified.
- Verify which GSE sub-series holds the Xenium image/segmentation files before download (data contract).
- Kuppe full-res H&E is behind EGA controlled access; Kanemaru raw (H&E) is open on ArrayExpress.
