# 302038 — Pipeline Index (live stage table)

| Stage dir | Inputs | Outputs | Status |
|-----------|--------|---------|--------|
| 00_setup | configs | env/data check | 🟡 skeleton (check_env.py; tests green) |
| 01_ingest_qc | raw scRNA-seq | QC'd AnnData | 🟡 skeleton (qc/gating + orchestrator; load_raw() TODO) |
| 02_integration | QC'd AnnData | integrated embedding | 🔲 planned |
| 03_subpopulations | integrated | clusters + annotations | 🔲 planned |
| 04_ml_severity_outcome | subpop features | outcome models + metrics CSV | 🔲 planned |
| 05_proteomics | MS proteome | normalized protein matrix | 🔲 planned |
| 06_transcriptome_proteome | 03 + 05 | integrated markers | 🔲 planned |
| 07_target_prioritization | 03/06 | ranked CV targets | 🔲 planned |
| 08_spatial_imaging | CV spatial/imaging | segmentation + phenotyping + spatial stats + LDA | 🟡 skeleton (spatialproteomics+squidpy; load_spatial() TODO) — optional A5 |
| 99_audit | all | traceability report | 🔲 planned |
