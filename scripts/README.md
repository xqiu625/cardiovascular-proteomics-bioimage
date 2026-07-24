# scripts/ — runnable pipeline stages (thin orchestrators)

Each `NN_stage/` directory is a stage: `code/` (logic), `submit.sh` (SLURM on HPCC),
and `results/` (stage outputs; compact summaries are scp'd to `../../results/`).
Numbering encodes dependency order.

| Stage | Purpose | Status |
|-------|---------|--------|
| 00_setup | env + data-availability check | planned |
| 01_ingest_qc | ingest platelet scRNA-seq cohorts + QC | planned |
| 02_integration | cross-cohort integration + batch correction | planned |
| 03_subpopulations | clustering, subpopulation ID, annotation | planned |
| 04_ml_severity_outcome | ML severity/outcome models (extends IJMS 2024) | planned |
| 05_proteomics | public mass-spec platelet proteome ingest + QC/normalization | planned |
| 06_transcriptome_proteome | transcriptome-proteome integration | planned |
| 07_target_prioritization | causal / FM target prioritization (CV targets) | planned |
| 99_audit | traceability / consistency checks | planned |

See `docs/pipeline_index.md` for the live stage table.
