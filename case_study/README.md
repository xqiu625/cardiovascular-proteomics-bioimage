# Platelet & Vascular Single-Cell → Proteome & Spatial: A Cardiovascular Case Study (302038)

A follow-up analysis to the platelet single-cell paper (*IJMS* 2024, doi:10.3390/ijms25115941),
built to exercise two skills that recur in computational-biology job descriptions and that were
gaps in my portfolio: **(A3) mass-spectrometry proteome integration** and **(A5) imaging-based
spatial transcriptomics (Xenium) with segmentation-derived cells**. Everything below is real
analysis run on public data on an HPC cluster; result tables and code are in this repo.

## Data (public, verifiable)
| Arm | Dataset | Source |
|---|---|---|
| A3 proteome | PaxDb v6 integrated human platelet proteome (7,930 proteins, ppm) | pax-db.org `9606-PLATELET-integrated.txt` |
| A3 transcriptome | Acute-MI platelet scRNA-seq (GSE269269) pseudobulk | GEO GSE269269 |
| A5 spatial | Xenium human carotid atherosclerosis (Baysor cells, 2 panels, 16 sections) | Zenodo 17526248 (*Nat Commun* s41467-025-67679-4) |

---

## A3 — Transcriptome–proteome concordance
Platelet pseudobulk transcriptome (mean log-normalized expression across QC'd platelets) vs the
integrated PaxDb platelet proteome, joined on HGNC symbol (6,902 shared genes).

**Spearman ρ = 0.491, Pearson r = 0.401** (p ≈ 0) — squarely within the range typically reported
for single-cell-RNA vs bulk-proteome comparisons, i.e. transcript level explains a substantial but
partial fraction of protein abundance, as expected for the anucleate platelet where translation is
constrained.

![RNA-protein concordance](figures/fig3_rna_protein_concordance.png)

---

## A5 — Xenium spatial architecture of the atherosclerotic plaque
Cells are Baysor-segmented (imaging-based); coordinates converted pixel→micron (×0.2125, the Xenium
pixel size — the deposit's own `x_um`/`y_um` columns are erroneous per the Zenodo note). Spatial
graphs are built **per section** (`squidpy`, Delaunay, `library_key=section`) so no edges cross tissue
sections; neighborhood enrichment is contrasted between lesion states.

### Composition
Plaque shows the classic macrophage/foam-cell expansion (~7%→34%) with reciprocal loss of contractile
VSMC (~81%→47%).

![Composition](figures/fig1_composition_condition.png)

### Neighborhood remodeling (Plaque vs Control)
Plaque cells reorganize into **homotypic patches** — strongly increased VSMC–VSMC (Δz ≈ +189),
Macrophage–Macrophage (+183) and Neutrophil–Neutrophil (+122) co-localization (fibrous cap; foam-cell
clusters) — while the healthy-tissue **Macrophage–VSMC intermixing collapses** (Δz ≈ −216).

![Neighborhood enrichment](figures/fig2_nhood_condition_panel1.png)

### Ripley's L
Point-pattern clustering per cell type on a representative plaque section.

![Ripley's L](figures/fig5_ripley_L.png)

### Symptomatic vs asymptomatic plaque
Within plaque only, culprit (symptomatic) lesions gain **inflammatory/immune–macrophage adjacency**
(Inflammatory_mixed–Macrophage, Endothelial–Macrophage, CD8_Teff–Macrophage) — a macrophage-centred
inflammatory interface — whereas asymptomatic plaques retain more homotypic inflammatory/neutrophil clusters.

![Symptomatic delta](figures/fig4_symptomatic_delta_panel1.png)

### Cross-panel replication
The plaque neighborhood-remodeling signature reproduces on the two **independent gene panels** (314 vs
344 genes, largely non-overlapping), a built-in technical replication.

![Cross-panel replication](figures/fig6_crosspanel_replication.png)

### Anatomical compartments of the plaque
Using the deposit's histological subregion labels, cell-type composition recovers textbook plaque
histology **purely from spatial molecular data**: media and intima are VSMC-dominated (80% / 63%),
the fibrous cap and necrotic core are macrophage-rich (~50%), and the luminal thrombus is
neutrophil/inflammatory. A signed distance-to-necrotic-core gradient shows macrophages peaking in a
rim ~100-200 um around the core with reciprocal VSMC exclusion.

![Composition by subregion](figures/fig7_composition_by_subregion.png)
![Necrotic-core gradient](figures/fig8_NC_gradient.png)

A per-section spatial map overlays the histological region polygons (fibrous cap / necrotic core /
intima / lumen) on segmentation-derived single cells:

![Spatial map with regions](figures/fig9_spatial_map_P9.png)

---

## Honest limitations
- A3 correlates a **single-cohort scRNA pseudobulk** against an **integrated multi-study proteome** (not
  matched donors); it is a concordance sanity analysis, not a paired proteogenomic quantification.
- A5 uses **author-provided cell segmentation and cell-type labels** (Baysor); I did not re-segment
  from raw morphology images. The contribution here is the spatial-statistics layer, cross-condition
  contrast, and cross-panel replication — not new segmentation.
- Anatomical composition/gradients use the deposit's own histological subregion labels and distance fields; I did not re-annotate compartments from images.
- Neighborhood z-scores scale with cell count; comparisons use matched per-section graph construction,
  but absolute magnitudes differ between panels/sections.

## Reproduce
Env: dedicated conda (scanpy, squidpy 1.8.2, anndata). Stages: `05_proteomics` → `06_transcriptome_proteome`
(A3); `08_spatial_imaging` (A5). Figures: `scripts/08_spatial_imaging/code/make_figures.py`.
