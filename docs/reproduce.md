# Reproduce the corrected pipeline

The code is runnable once the inputs below are restored. No corrected full-cohort rerun is included in the December 2026 repair. Historical source files and the recorded `/bigdata/godziklab/shared/Xinru/302038` environment were unavailable when checked. Do not interpret a passing test suite as raw-data replication.

## Environment and paths

Use Python 3.11 or newer (required by the pinned Squidpy version). From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[singlecell,ml,spatial,reporting,dev]'
make test
make smoke
```

`configs/local.yaml` reads `data/` relative to the repository. For HPC, edit only the current `paths.data_root` in `configs/hpcc.yaml`, and activate an environment containing the declared dependencies. Squidpy is pinned to 1.8.2 for its audited section-permutation API. Runtime manifests record the exact other installed versions; a fully locked historical environment is not available.

Expected input layout:

```text
data/raw/GSE269269/GSM..._PR1_matrix.mtx.gz
                 /GSM..._PR1_features.tsv.gz
                 /GSM..._PR1_barcodes.tsv.gz
                 /... all ten PR1–5 and NPR1–5 triplets
data/raw/proteome/9606-PLATELET-integrated.txt
data/raw/xenium_carotid/.../Panel1...final_data.h5ad
                         /.../Panel2...final_data.h5ad
                         /region_coordinates/.../Panel1_P9_D.csv
```

Get the GSE269269 count triplets from its [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269269). Obtain the platelet integrated abundance table from [PaxDb](https://www.pax-db.org/downloads/latest/datasets/9606/9606-PLATELET-integrated.txt); confirm the `gene_name` and `abundance` column names before running Stage 05. `#` metadata lines are ignored. The old file checksum/version cannot be reconstructed from its processed CSV, so a new download is a new input snapshot.

For Xenium, use [Zenodo record 17526248](https://zenodo.org/records/17526248). The record lists `xenium_final_dataset.zip` MD5 `8afac8321a36bdc2e22d9715a8ec8c02` and `region_coordinates.zip` MD5 `6697aba7b02570af4ff32f6854d198b3`. Verify the downloaded archives against that record before extraction. Exactly one matching H5AD per panel must be present. No archive is downloaded automatically by the pipeline.

## Stage commands

Run dependent stages only after the previous command succeeds. Commands assume the repository root and local config; replace `configs/local.yaml` with an edited HPC config if needed.

```bash
python scripts/00_setup/check_env.py --config configs/local.yaml
python scripts/01_ingest_qc/code/ingest_qc.py --config configs/local.yaml --dataset SC-MI-GSE269269
python scripts/02_integration/code/integrate.py --config configs/local.yaml --dataset SC-MI-GSE269269
python scripts/03_subpopulations/code/subpop.py --config configs/local.yaml --dataset SC-MI-GSE269269
python scripts/04_ml_severity_outcome/code/ml_severity.py --config configs/local.yaml --dataset SC-MI-GSE269269 --label condition
python scripts/05_proteomics/code/proteome_ingest.py --config configs/local.yaml --file data/raw/proteome/9606-PLATELET-integrated.txt --gene-col gene_name --value-col abundance --out paxdb_platelet_logppm.csv
python scripts/06_transcriptome_proteome/code/integrate_rna_prot.py --config configs/local.yaml --dataset SC-MI-GSE269269 --proteome-csv scripts/05_proteomics/results/paxdb_platelet_logppm.csv
python scripts/08_spatial_imaging/code/spatial_imaging.py --config configs/local.yaml --panel Panel1 --group-col condition --pair Control,Plaque
python scripts/08_spatial_imaging/code/spatial_imaging.py --config configs/local.yaml --panel Panel2 --group-col condition --pair Control,Plaque
python scripts/08_spatial_imaging/code/spatial_imaging.py --config configs/local.yaml --panel Panel1 --restrict condition=Plaque --group-col symptomatic --pair asympt.,sympt.
python scripts/08_spatial_imaging/code/spatial_imaging.py --config configs/local.yaml --panel Panel2 --restrict condition=Plaque --group-col symptomatic --pair asympt.,sympt.
python scripts/08_spatial_imaging/code/region_analysis.py --config configs/local.yaml --region-csv data/raw/xenium_carotid/region_coordinates/region_coordinates/Panel1_P9_D.csv
make report
make audit
```

Stage 04 now depends on Stage 01, not on the jointly fitted Stage 02/03 embedding. A legacy QC H5AD without `uns['qc_gene_filter'] == 'none_per_cell_qc_v2'` is rejected: rerun Stage 01. Its per-cell gate preserves the full feature universe; minimum-cell and variance filters are fitted on training donors. Stage 02 remains a separate exploratory integration for clustering and reference concordance. A requested Harmony failure is fatal; `integration.method: pca` explicitly selects the uncorrected alternative.

The region command above is for Panel1_P9_Pl and requires the matching Xenium Explorer CSV with X/Y in micrometers. If extraction produces a different nesting, supply that actual path. It does not use `dist_to_NC` or reproduce the withdrawn gradient: that field's units must be verified before a future analysis restores it.

## Outputs and reruns

Each stage's compact tables remain in `scripts/<stage>/results/`; QC and integrated H5ADs are in the configured data root. Outputs are reserved with exclusive per-file locks, written to temporary files, then published. A completion manifest is written last and contains input/output SHA-256, source hashes, Git revision, package versions, command and merged config. Source hashes identify the executed files even if the checkout had uncommitted changes.

Publication of each file is atomic, but a multi-file result set is not a filesystem transaction. Downstream stages require and verify the upstream completion manifests before computing; an unmanifested historical intermediate must be regenerated. A failed replacement invalidates the old completion marker; a failed computation leaves previous results untouched. A hard-killed job can leave `.lock`/`.pending-*` files: verify that no process is writing before manually removing those leftovers.

`outputs.overwrite` defaults to `false`. Retained historical proteome, concordance and composition tables intentionally occupy some output names. Back up those tables before explicitly enabling `overwrite: true` in your selected config for a scientific rerun. Do not blindly rerun against valuable outputs. QC summaries now use a dataset-specific filename and no longer append rows pointing to an overwritten H5AD.

`make report` explicitly authorizes replacing derived figures. It rebuilds the descriptive figures and overview from retained tables, and plots corrected Panel1 spatial outputs only if a corresponding completion manifest verifies. The overview continues to describe ML/spatial cohort reruns as pending until the claim ledger is updated with reviewed run evidence. It does not read archived outputs.

## SLURM

Submit from the repository root after activating the environment. `submit.sh` uses the activated `python`, or the executable selected by `PYTHON`, and honors additional CLI arguments. For example:

```bash
sbatch scripts/01_ingest_qc/submit.sh
sbatch scripts/05_proteomics/submit.sh --file data/raw/proteome/9606-PLATELET-integrated.txt --gene-col gene_name --value-col abundance --out paxdb_platelet_logppm.csv
sbatch scripts/06_transcriptome_proteome/submit.sh --proteome-csv scripts/05_proteomics/results/paxdb_platelet_logppm.csv
sbatch scripts/08_spatial_imaging/submit.sh --panel Panel2 --pair Control,Plaque
```

Wait for successful completion/verified manifests before submitting dependent jobs. Partition, CPU, memory and time directives are UCR examples and must match the target cluster. Stages 05/06 now fail with usage information if required inputs are omitted; they no longer report success without running an analysis.
