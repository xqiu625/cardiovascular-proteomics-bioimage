# 302038 — Data Contracts

FAITHFUL, verified facts for each starter dataset (ground truth = the source publication + the
deposited data). Fields marked **[VERIFY]** are not yet confirmed against the primary source/data
files and MUST be checked (run the reproducible-pipeline `data-fidelity` check) before analysis.
Do not assert a [VERIFY] value as fact in any result.

---

## SC-MI-GSE269269 — acute MI platelet/MK single-cell (CV extension)
- **Accession:** GEO GSE269269 (re-deposited 2024; see corrigendum PMC11337297).
- **Publication (ground truth):** Qian, Gao, Lai et al. 2022, *Front. Immunol.* 13:908815.
  doi:10.3389/fimmu.2022.908815; PMID 35844519.
- **Organism / material:** human; PBMC scRNA-seq (platelets/MKs co-captured, NOT purified).
- **Design:** acute myocardial infarction — 5 plaque-rupture vs 5 non-plaque-rupture (10 samples).
- **Platform:** 10x Chromium 3' v3; Illumina NovaSeq.
- **Scale:** ~82,550 cells total; **megakaryocyte cluster = 1,379 cells (1.67%)**.
- **Labels available:** rupture vs non-rupture (sample-level). Clinical covariates (age/sex/severity): **[VERIFY]** in paper/GEO metadata.
- **Data form:** **[VERIFY]** whether processed counts / Seurat / AnnData are on GEO vs raw FASTQ only.
- **Normalization state at deposit:** **[VERIFY]** (raw counts assumed; confirm).
- **Platelet-identity gating plan:** keep PPBP/PF4/ITGA2B/GP9/TUBB1-high, deplete PTPRC/CD3E/CD14/CD19/NKG7 (see configs/defaults.yaml `qc.*_markers`).
- **Caveat:** small platelet/MK fraction typical of Ficoll/PBMC prep — expect ~1–2% yield; do NOT treat as a purified platelet population.

## PROT-REF-Burkhart2012 — reference human platelet copy-number proteome
- **Accession:** none (predates routine ProteomeXchange deposition). Quantitative matrix is in the article's **supplementary tables**.
- **Publication (ground truth):** Burkhart et al. 2012, *Blood* 120(15):e73–e82. doi:10.1182/blood-2012-04-416594; PMID 22869793.
- **Organism / material:** human platelets, healthy donors (n=4; + intra-donor 3 draws).
- **Platform / quant:** Orbitrap Velos (DDA); label-free with intensity-based **absolute copy-number** estimation.
- **Depth:** ~4,000 proteins identified; **~3,700 with copy numbers**; ~85% of proteome invariant across healthy donors.
- **Feature space / units:** protein (gene-symbol / UniProt) × **copies per platelet**. **[VERIFY]** exact ID namespace + column layout when parsing the supp table.
- **Data form:** supplementary spreadsheet (protein-level matrix) — **no raw reprocessing needed**.
- **Use in 302038:** the reference protein-abundance anchor for A3 transcriptome–proteome concordance (map by gene symbol / UniProt).

## PROT-MPN-PXD046324 — MPN platelet proteome (disease; paired proteo-transcriptomic)
- **Accession:** ProteomeXchange/PRIDE **PXD046324**.
- **Publication (ground truth):** Kelliher, Gamba, Weiss et al. 2024, *Res. Pract. Thromb. Haemost.* (bioRxiv 2023.10.23.563619; PMID 37961700 / PMC10634751). **[VERIFY]** final journal DOI.
- **Organism / material:** human platelets; myeloproliferative neoplasms (polycythemia vera + essential thrombocythemia), thrombosis-prone; ~n=140.
- **Design:** **paired platelet proteome + transcriptome** on the same patients — a natural integration template for A3.
- **Platform / quant:** untargeted MS — instrument/acquisition/quantification **[VERIFY]** on the PRIDE file list.
- **Processed-matrix availability:** **[VERIFY]** that a protein-group quant matrix is deposited (not raw only).
- **Reported validated mediators:** CALR, FcγRIIA (**FCGR2A**), LGALS1.
- **Use in 302038:** primary disease dataset for A3; also a benchmark for the transcriptome–proteome integration method (the paper already pairs the two modalities).

---

## Verification checklist (per dataset, before Stage 01/05 ingest)
1. Resolve the accession and confirm a **processed quant matrix** exists (scRNA: counts/AnnData; proteome: protein-group intensities).
2. Cross-check n (samples/cells/subjects), conditions/labels, platform, and normalization state against the **source paper** — record any discrepancy here.
3. Confirm license/consent permits reuse; record ID namespace (gene symbol vs Ensembl vs UniProt) for cross-modality mapping.
4. Only after this: promote the dataset from `docs/data_sources.md` (candidate) to an active contract above and begin ingest.
