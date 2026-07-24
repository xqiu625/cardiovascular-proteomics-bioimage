# Cardiovascular Proteomics & Bioimage Analysis

*Platelet single-cell transcriptomics · mass-spectrometry proteome integration · imaging-based (10x Xenium) spatial analysis of human atherosclerosis. Internal code: 302038.*

**Series follow-up to** Qiu, X., Nair, M. G., Jaroszewski, L., & Godzik, A. (2024). *Deciphering
abnormal platelet subpopulations in COVID-19, sepsis and systemic lupus erythematosus through
machine learning and single-cell transcriptomics.* **Int. J. Mol. Sci. 25(11), 5941.**
DOI: 10.3390/ijms25115941.

That first-author paper linked platelet transcriptional subpopulations to disease severity and to
endotheliopathy / disseminated intravascular coagulation (DIC) in fatal cases. **This project extends
that line into an explicitly cardiovascular / thrombo-inflammation framing, and adds a
mass-spectrometry platelet-proteome layer** so the transcriptional findings are read alongside the
functional proteome.

## Results at a glance (A3 + A5 — run on real public data)

Real analyses executed on HPCC (stages 01–08); the full case study with every figure and honest
limitations is in [`case_study/`](case_study/README.md).

### A5 — Xenium spatial architecture of human carotid atherosclerosis
*Zenodo 17526248 — 120,164 Baysor-segmented cells, 16 sections, two independent gene panels.*
Cell-type composition and co-localization recover textbook plaque pathology **purely from spatial
molecular data**, and the plaque remodeling signature **replicates across both gene panels**.

![Spatial map with histological regions](case_study/figures/fig9_spatial_map_P9.png)
*One section: cells colored by type; histological region polygons overlaid (necrotic core in red) — macrophage foam-cell clusters fill the core, VSMC form the outer wall.*

![Neighborhood remodeling](case_study/figures/fig2_nhood_condition_panel1.png)
*Neighborhood enrichment (squidpy, per-section graphs): plaque drives homotypic aggregation (VSMC–VSMC, Mac–Mac) and loses macrophage–VSMC intermixing.*

![Composition by compartment](case_study/figures/fig7_composition_by_subregion.png)
*Composition across plaque anatomy — media/intima VSMC-dominated; fibrous cap & necrotic core macrophage-rich; luminal thrombus neutrophil/inflammatory.*

### A3 — Transcriptome–proteome concordance
*Platelet scRNA-seq pseudobulk (GSE269269) vs PaxDb integrated platelet proteome, 6,902 shared genes.*

![RNA–protein concordance](case_study/figures/fig3_rna_protein_concordance.png)
*Spearman ρ = 0.49 (Pearson 0.40) — within the expected single-cell-RNA vs bulk-proteome range.*

## Strategic framing (see `docs/decisions.md`)
- **Cardiovascular, not obesity.** Platelets are a cardiovascular cell type (thrombosis,
  endotheliopathy, platelet-leukocyte/endothelial crosstalk); the IJMS 2024 paper already lands
  there. The adipose-immunology (obesity/RELMalpha) line is a separate collaboration and is kept
  separate.
- **Sole-first-author series.** Builds an independent platelet research program
  .
- **Deliberate proteomics layer.** Platelets are anucleate, so proteomics is central to platelet
  biology; folding a public mass-spec platelet proteome into this line builds cardiovascular depth
  AND establishes hands-on MS-proteomics experience inside the candidate's own work.
- **Retrospective / computational only** — public + already-collected data; no wet-lab experiments.

## Aims (proposed — see `docs/roadmap.md`)
- **A1.** Cross-disease platelet single-cell atlas with a cardiovascular/thrombo-inflammation lens
  (integration + batch correction across cohorts; subpopulation identification and annotation).
- **A2.** Machine-learning models of severity / clinical outcome from platelet subpopulation
  structure (reuses and extends the IJMS 2024 DNN/XGBoost pipeline). **[done]** patient-stratified StratifiedGroupKFold XGBoost/DNN (leakage-controlled; small-N methodology demo).
- **A3.** Transcriptome-proteome integration: align the platelet single-cell transcriptome with a
  public mass-spec platelet proteome (concordance, protein-level markers). **[done]** Spearman ρ=0.49 vs PaxDb platelet proteome (6,902 genes).
- **A4.** Causal / foundation-model target prioritization for platelet-driven cardiovascular targets.
- **A5 (optional).** Spatial / imaging cardiovascular arm — spatial transcriptomics + multiplex imaging
  of human MI / atherosclerotic tissue, to add bioimage (segmentation/registration) + spatial-statistics
  capability. Scope note: this is *tissue*, not platelets; pursued only to close the bioimage skill gap. **[done — see `case_study/`]** Xenium carotid atherosclerosis: squidpy neighborhood enrichment, Ripley's K, anatomical-compartment mapping, symptomatic contrast, two-panel replication.

## Repository layout (Universal Data Science Pipeline Architecture; mirrors 302037)
```
configs/      defaults.yaml + local.yaml / hpcc.yaml (paths, params, env)
src/platelet_cv/   reusable code (io, qc, integration, ml, proteome, metrics, config)
scripts/      runnable stages (thin orchestrators):
  00_setup/                env + data-availability check
  01_ingest_qc/            ingest platelet scRNA-seq + QC
  02_integration/          cross-cohort integration + batch correction
  03_subpopulations/       clustering, subpopulation ID, annotation
  04_ml_severity_outcome/  ML severity/outcome models (IJMS 2024 pipeline, extended)
  05_proteomics/           public mass-spec platelet proteome ingest + QC/normalization
  06_transcriptome_proteome/ transcriptome-proteome integration
  07_target_prioritization/  causal / FM target prioritization (CV targets)
  99_audit/                traceability / consistency checks
configs/ data/ figures/ logs/ notebooks/ reports/ results/ submission/ tests/ archive/
docs/         projectbrief, roadmap, decisions, data_sources, data_contracts,
              pipeline_index, experiment_log, claim_traceability, memory-bank/
```

## Compute split
Heavy single-cell + proteomics analysis runs on **HPCC** (SLURM), emitting compact CSV/AnnData
summary artifacts scp'd into `results/`; manuscript figures are built **locally** from those.

## Venue (see `docs/decisions.md`)
Prefer **hybrid/subscription** thrombosis/cardiovascular venues (J. Thromb. Haemost.; ATVB; Blood)
or a bioinformatics venue — avoid pure gold open-access/APC where possible.

## Status
**Stages 01–08 executed on HPCC against real public data (2026-07-24):** platelet scRNA-seq ingest/QC
(GSE269269) → integration → 13 subpopulations → patient-stratified ML → transcriptome–proteome
concordance (A3) → Xenium carotid spatial analysis (A5). Result CSVs live under each
`scripts/NN_*/results/`; figures + narrative in [`case_study/`](case_study/README.md). See `docs/roadmap.md`.

## HPCC quickstart (mirrors 302037)
```bash
# on HPCC (UCR), after cloning into project_root and activating the env:
export PATH=/bigdata/godziklab/shared/Xinru/302038/env/bin:$PATH
make setup CONFIG=configs/hpcc.yaml   # verify env + data path (scripts/00_setup/check_env.py)
make test                             # src/ unit tests (6/6, pure numpy)
python scripts/01_ingest_qc/code/ingest_qc.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269 --dry-run
# heavy stages (need data + load_raw implemented): sbatch scripts/01_ingest_qc/submit.sh
```
Compute split: HPCC runs the heavy stages (SLURM) and emits compact CSV/AnnData to results/;
manuscript figures are built locally. Confirm paths/env in configs/hpcc.yaml first.
