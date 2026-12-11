> Historical candidate registry. This file contains planning notes, not a list of completed analyses. Current input contracts and evidence status are in [data_contracts.md](data_contracts.md) and [claim_traceability.md](claim_traceability.md). Historical "used in runs" notes below lack original run manifests. The retained PaxDb-derived CSV has 7,931 rows; the older 7,930 claim was not independently recovered from raw data.

# 302038 — Data Sources (candidate public datasets)

Registered 2026-07-24. **Only datasets with a real, verifiable accession + citation are listed as
usable.** Confidence: HIGH = accession + citation confirmed; MEDIUM = paper real but accession
unconfirmed/embargoed or metadata gaps; LOW = weak fit or single-sample. **Run the
reproducible-pipeline `data-fidelity` check against each source publication before analysis**
(ground truth = the publication). Ground rule for this project: prefer human; record normalization
state, donor/severity labels, and exclusions verbatim from the source.

## Recommended starter set
- **scRNA-seq anchor:** reuse the IJMS 2024 anchor cohort (COVID/sepsis/SLE PBMC; §1).
- **scRNA-seq CV extension:** **GSE269269** (acute MI; MKs captured) — the cleanest verified CV add (§2).
- **Proteome reference:** **Burkhart 2012** copy-number matrix (supp tables) + **PXD045535** (modern healthy).
- **Proteome CV/disease + integration template:** **PXD046324** (MPN — a *paired* proteo-transcriptomic
  cohort, ideal for A3) and **PXD009356** (ACS vs stable CAD releasate) with baseline **PXD009310**.

Cross-cutting caveats:
- **PBMC/whole-blood scRNA-seq deplete platelets (Ficoll).** Platelets/MKs appear as a small
  co-captured cluster (~1–2%), not a purified population — the same limitation the IJMS 2024 paper
  worked around. Only Wolfsberger (§2) is platelet-purified (and unreleased).
- **Releasate proteome = secreted, not whole-cell.** PXD009356/009310/045535(releasate) measure the
  secreted proteome; map against intracellular scRNA transcripts with that caveat in mind.
- Several PRIDE submissions are flagged "Partial" — **verify a processed protein-quant matrix exists
  (not raw-only)** before committing to a dataset.

---

## 1. ANCHOR — single-cell (used by Qiu et al. 2024, IJMS 25(11):5941; doi:10.3390/ijms25115941)
Aggregate reported: **47,977 platelets / 413 samples**; per-dataset platelet counts NOT itemized in
the paper. Accessions cross-checked against the author repo
(github.com/xqiu625/PlateletSubpop-ML-ScTranscriptomics) and PMC11173046.

| ID | Modality | Source paper (PMID) | Condition | Platform | ~Samples/Cells | Conf | Note |
|----|----------|---------------------|-----------|----------|----------------|------|------|
| GSE150728 | scRNA-seq PBMC | Wilk 2020, Nat Med (32514174) | COVID-19 + HC | 10x 3' | 7 COVID + 6 HC | High | platelets as PBMC cluster |
| GSE149689 | scRNA-seq PBMC | Lee 2020, Sci Immunol (32651212) | COVID-19, flu, HC | 10x | ~11 | High | platelet/MK cluster |
| GSE155673 | scRNA-seq PBMC | Arunachalam 2020, Science (32788292) | COVID-19 + HC | 10x | ~7 COVID + HC | High | anchor |
| GSE158055 | scRNA-seq PBMC/BALF | Ren 2021, Cell (33657410) | COVID-19 atlas | 10x | 284 samp / ~1.46M cells | High | largest anchor; big platelet fraction |
| E-MTAB-10026 | CITE/scRNA PBMC | Stephenson 2021, Nat Med — COMBAT (33879890) | COVID-19 + HC | 10x 5' + CITE | ~130 | High | multimodal (ArrayExpress) |
| GSE151263 | scRNA-seq PBMC | Jiang 2020 — ARDS signature | ARDS/COVID-19 | 10x | small | Med-High | anchor |
| GSE163668 | scRNA-seq PBMC | Combes 2021, Cell (33713619) | COVID-19 severe | 10x | multi | High | **author repo labels COVID, not sepsis** |
| GSE167363 | scRNA-seq PBMC | fatal-sepsis scRNA (Jiang 2021) | **Sepsis (fatal/survivor)** | 10x | ~10 | High | the sepsis arm (also a local /302017/ file) |
| GSE142016 | scRNA-seq | Nakano — SLE neutrophil diversity | **SLE** | 10x | multi | High | the SLE arm |
| EGAS00001004571 | scRNA-seq | Schulte-Schrepping 2020, Cell (32810438) | COVID-19 severe | 10x/BD | large | High | **EGA controlled access** |
| (portal) Bernardes 2020, Immunity | scRNA/multi-omics | Bernardes 2020 (MK response) | COVID-19 | 10x | longitudinal | Med | FastGenomics portal; no GEO |

## 2. CARDIOVASCULAR-RELEVANT single-cell candidates (to extend the atlas)

| ID | Modality | Source paper (DOI/PMID) | Conditions | Platform | ~Samples/Cells | Conf | Note |
|----|----------|-------------------------|------------|----------|----------------|------|------|
| **GSE269269** | scRNA-seq PBMC | Qian/Gao/Lai 2022, Front Immunol 13:908815 (10.3389/fimmu.2022.908815; 35844519) | **Acute MI** (5 plaque-rupture, 5 non-rupture) | 10x 3' v3 | 10 samp / 82,550 cells; **MK = 1,379 (1.67%)** | **High** | **Best direct CV extension.** MKs captured; re-deposited 2024 (corrigendum PMC11337297) |
| Pekayvaz 2025, Immunity 58:1343 (bioRxiv 2024.01.10.574518) | scRNA + CITE, thrombus tissue | 10.1016/j.immuni.2025.04.xxx | **Stroke thrombi** (thrombectomy), N=31 | 10x + CITE (CD41) | 31 patients | Med | **Accession NOT confirmed** — processed on Zenodo (10466854), raw likely EGA controlled. Verify Data Availability before registering |
| Wolfsberger 2024, bioRxiv 2024.10.15.618506 | single-platelet scRNA (PRP) | preprint (not peer-reviewed) | 7 healthy donors | BD Rhapsody AbSeq | 7 donors | Med | Only genuinely **platelet-purified** single-cell reference; **no public accession yet** — watch for GEO release |
| Zhang W 2022, Cancer Gene Ther 29:1636 (10.1038/s41417-022-00476-z; 35650393) | integrated scRNA (BM+PB+cord) | published | healthy **MK meta-atlas** | 10x (integrated) | ~1.2M cells / 132 samp | Med | re-integration of existing datasets — **no single new accession**; trace components; use as MK annotation reference |
| GSE180678 | scRNA-seq | ischemic cardiomyopathy scRNA | Ischemic CM | 10x | **1 sample** | Low | weak — single sample; context only |

### CV single-cell found but NOT usable (data "on request" — do not register)
- Wei Z 2025, Clin Transl Med 15:e70181 (10.1002/ctm2.70181) — AMI intracoronary thrombus, 10,456 cells, MK 0.6% — **no GEO/SRA** (author request only).
- Zhang Z 2025, Hereditas 162:237 (10.1186/s41065-025-00609-y) — STEMI PBMC, 7 pts + 3 ctrl, 71,288 cells, MK = cluster 20 — **no public accession** (request only).

## 3. MASS-SPEC PLATELET PROTEOME

### 3a. Reference / healthy atlases
| Accession | Source paper (DOI/PMID) | What | Platform / quant | Depth | Conf | Note |
|-----------|-------------------------|------|------------------|-------|------|------|
| (no PXD) Burkhart 2012 | Blood 120(15):e73 (10.1182/blood-2012-04-416594; 22869793) | classic human platelet copy-number reference (n=4) | Orbitrap Velos, DDA, LFQ + copy-number | ~4,000 proteins (~3,700 copy #) | High (paper); none (PXD) | **de facto reference matrix** — use the article's supplementary copy-number tables directly (no raw reprocessing) |
| PXD045535 | Houlahan 2024, MCP (10.1016/j.mcpro.2024.100717; 38237698) | modern healthy; resting vs thrombin; releasate + lysate; O-glyco | Fusion Lumos, DDA, LFQ | >1,300 releasate; deep lysate | High | "Partial" submission — verify processed matrix present |
| PXD058404 | Markhus 2025, arXiv:2505.24394 (preprint) | deepest healthy; DIA vs DDA vs TMT; 10 donors | Orbitrap; DIA/DDA/TMT | LFQ-DIA 4,743 (≥7/10 donors) | Med | **NOT resolving publicly yet** (likely embargo) — deepest reference *if/when* released |
| PXD059640 | Karlsson/Malmström 2025, Cell (S0092-8674(25)00286-7) | human proteome distribution atlas; platelets = 1 of 8 blood cell types | MS, DIA (implied) | not platelet-specific | Med (accession); Low (platelet detail) | cross-tissue context / origin-deconvolution, not a platelet-dedicated atlas |
| PXD000747 | Zeiler 2014, MCP (25205226) | **MURINE** platelet copy-number atlas | Orbitrap, DDA | thousands (full range) | High | **mouse** — only for cross-species anchoring |

### 3b. Disease / cardiovascular
| Accession | Source paper (DOI/PMID) | What | Platform / quant | Conf | Note |
|-----------|-------------------------|------|------------------|------|------|
| **PXD046324** | Kelliher 2024, Res Pract Thromb Haemost (bioRxiv 2023.10.23.563619; 37961700) | **MPN (PV+ET) thrombosis, ~n=140; paired proteo-transcriptomic** | untargeted MS (verify) | High (accession); Med (platform) | **Strongest disease set for A3** — itself a paired proteome+transcriptome cohort; a natural integration template. Validated: CALR, FCGR2A, LGALS1 |
| PXD009356 | Parsons 2020, Front Cardiovasc Med 7:101 (10.3389/fcvm.2020.00101; PMC7328343) | **ACS vs stable CAD** platelet releasate (13 vs 14) | Q Exactive, DDA, LFQ | High | directly CV; **releasate (secreted)**, modest depth (318 proteins, 9 DE) |
| PXD009310 | Parsons 2018, Proteomics 18(15):e1800219 (29932309) | healthy + pregnancy **core releasate** (32 donors) | Q Exactive, DDA, LFQ+TPA | High | best low-variance healthy releasate **baseline** for PXD009356 (same lab/platform) |
| PXD011582 | Finamore 2019, J Proteomics 192:258 (30240925) | **diabetes/hyperglycemia**; aspirin acetylome (COX-1 S529) | Q Exactive, DDA, targeted acetyl | High | cardiometabolic / aspirin-resistance; PTM-focused — matrix may be secondary to acetyl-site tables |

### CV proteome found but NOT usable (no public MS accession)
- Gawryś 2022, J Clin Med 11(5):1198 (35268287) — ischemic-stroke platelet proteome, 32 vs 29, days 1/3/7, Velos, DDA, LFQ — **no ProteomeXchange/PRIDE deposit** (paper-only).
- Gel-based (2D-DIGE) ACS/STEMI and coronary-thrombus studies — lack public MS depositions; not recommended.

---

## 4. SPATIAL / IMAGING — human cardiovascular tissue (OPTIONAL Aim A5)
Added 2026-07-24. This arm is **optional scope expansion**: it shifts from platelet-centric to
cardiovascular *tissue* and adds a **bioimage / spatial-single-cell** methodological layer
(segmentation, registration, spatial statistics) that the platelet sequencing/MS data do NOT
cover. **Key distinction below: which datasets actually ship
segmentation-relevant IMAGES vs which give spot-matrix `.h5ad` only.**

### 4a. Ships segmentation-relevant images (image-bearing datasets)
| ID / accession | Modality | Source paper (DOI/PMID) | Condition | Images? | Conf | Note |
|----------------|----------|-------------------------|-----------|---------|------|------|
| **GSE247238 + GSE294291** (ext ref GSE159677) | **Xenium** in situ + scRNA + bulk | Pauli/Maegdefessel 2025, Nat Commun (10.1038/s41467-025-67679-4; 41413386; PMC12717225) | carotid atherosclerosis (12 advanced + 4 early) | **YES** — H&E + DAPI + Xenium morphology + **Baysor cell segmentation** outputs | High (paper); Med (which GSE sub-series holds the Xenium image/seg files — verify) | **Strongest single choice for a segmentation arm** (subcellular Xenium + real segmentation on human plaque) |
| **GSE277170 (GeoMx) + GSE277441 (CosMx)** | GeoMx DSP + **CosMx SMI** (imaging) | Campos/Mauro 2025, EMBO Mol Med (10.1038/s44321-025-00280-w; 40847214; PMC12514278) | coronary atherosclerosis (9 sections / 3 donors) | **YES** — H&E + multiplex IF (SYTO13, CD45, CD4, PanCK) + CosMx single-cell images | High | different imaging platform (CosMx/IF) — complements the Xenium carotid set |

### 4b. Spatial-statistics yes, but processed release is spot-matrix `.h5ad` only (images behind raw/EGA)
| ID / accession | Modality | Source paper (DOI/PMID) | Condition | Images? | Conf | Note |
|----------------|----------|-------------------------|-----------|---------|------|------|
| **Kuppe 2022** — Zenodo 10.5281/zenodo.6578047 (+6578553, +7098004); EGA EGAS00001006330; CELLxGENE 8191c283-...; HCA e9f36305-... | 10x **Visium** + snRNA + snATAC | Kuppe 2022, Nature 608:766 (10.1038/s41586-022-05060-x; 35948637) | **human MI** across zones (control/RZ/BZ/IZ/FZ) | **Partial** — Visium H&E exists but the **Zenodo `.h5ad` objects are matrix-only**; full-res H&E ships with **EGA controlled-access** raw (spaceranger) | High (accessions); Med (sample counts) | best-known human MI spatial resource; great for zone/niche spatial-stats on public `.h5ad`; pixel segmentation needs the EGA raw |
| **Kanemaru 2023** — ArrayExpress E-MTAB-12975 (Visium), E-MTAB-12916/12919 (multiome); heartcellatlas.org; CELLxGENE 3116d060-... | 10x **Visium** + multiome + single-molecule imaging | Kanemaru 2023, Nature 619:801 (10.1038/s41586-023-06311-1) | **healthy** adult heart (25 donors, 8 regions) — CONTROL reference | **YES** for Visium (raw in ArrayExpress = open, carries H&E) + single-molecule imaging | High (accessions); Med (imaging-file location/platform) | large clean healthy-heart control/reference; ArrayExpress raw is OPEN (unlike Kuppe's EGA) — better for getting H&E images |

### 4c. Verify accession before registering (real papers, accession unconfirmed)
- **Sun 2023, JACC 81(23):2213 (10.1016/j.jacc.2023.04.008; 37286250)** — carotid plaque-rupture Visium (6 plaques) + histology + EM. On-topic; **GEO/AE accession NOT confirmed** (paywalled Data Availability) — read it directly before use.
- **"Myeloid Niches in Human Atherosclerotic Plaques" 2025, bioRxiv 10.1101/2025.10.09.681522** — **Visium HD + IMC** + scRNA. Would be a strong Visium-HD/IMC imaging arm; **preprint, no verified accession** — monitor for the published deposit.

### A5 recommendation
- To build the **bioimage/segmentation** skill on public, peer-reviewed data: start with **GSE247238/GSE294291 (Xenium carotid, Baysor segmentation)**; add **GSE277441 (CosMx coronary)** for a second imaging platform.
- For **spatial-statistics / niche** work tied to the MI context (aligns with GSE269269 in §2): use **Kuppe 2022** `.h5ad` (matrix-level) and **Kanemaru 2023** (open ArrayExpress raw if H&E images are needed).
- Caveat: this arm is heart/vascular *tissue*, not platelets — keep it clearly scoped as optional A5.

---

## Immediate to-do (from this registry)
1. Retrieve the Data Availability accessions for **Pekayvaz 2025** and **Wolfsberger 2024** before registering them as usable.
2. Confirm **PXD058404** public availability; until then treat **Burkhart 2012 supp matrix + PXD045535** as the reference.
3. For each dataset chosen, verify a **processed quant matrix** exists (scRNA: counts/AnnData; proteome: protein-group intensities) and run the **data-fidelity** check vs the source paper -> fill `docs/data_contracts.md`.
4. (A5, optional) If pursuing the imaging arm: pull **GSE247238/GSE294291** (Xenium + Baysor segmentation) first; hand-verify the Sun/JACC and myeloid-preprint accessions before registering them.

## RESOLVED downloadable sources (A3 / A5) — used in runs

### A3 proteome — PaxDb v6 integrated human platelet proteome
- URL: https://www.pax-db.org/downloads/latest/datasets/9606/9606-PLATELET-integrated.txt
- Historical note reported 7,930 proteins; retained processed CSV has 7,931 rows, raw count unverified. Tab-delimited; columns = gene_name (HGNC symbol), string_external_id, abundance (ppm).
- 11 `#`-comment lines to skip. Integrated weighted average across platelet MS studies (Kim 2014, PXD045535, PXD008119, Martens 2005). ppm = relative abundance, ideal for RNA-vs-protein concordance.
- Note: Burkhart 2012 copies/platelet supplement is browser-only (ASH Cloudflare 403); PXD045535/PXD046324 are raw MS only (no processed matrix). PaxDb is the scriptable substitute.

### A5 spatial — Xenium human carotid atherosclerosis (Zenodo 17526248, CC-BY-4.0)
- URL: https://zenodo.org/api/records/17526248/files/xenium_final_dataset.zip/content (~265 MB)
- Two AnnData: Panel1 (120,164 cells x 314 genes), Panel2. 16 sections, Baysor-segmented, cell-type annotated.
- obs: final_high_level_celltype (8 types), condition (Plaque/Control), original_sample, patient, symptomatic, dist_to_{Lumen,FC,NC,Intima,Media}, clinical covariates.
- COORD UNITS: obsm['spatial'] and x_pixel/y_pixel are in PIXELS; true microns = pixel * 0.2125 (Xenium pixel size). The dataset's x_um/y_um columns are erroneous (Zenodo note) — recompute.
- NOT in GEO GSE247238/GSE294291 (those are scRNA-seq only). Paper: Nat Commun s41467-025-67679-4.
