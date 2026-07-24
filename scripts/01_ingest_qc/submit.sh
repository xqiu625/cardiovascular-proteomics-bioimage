#!/bin/bash -l
#SBATCH --job-name=302038_s01_ingest_qc
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/s01_%A_%a.out
# One dataset per array task. Set DATASETS to the IDs promoted in docs/data_contracts.md.
set -euo pipefail
# activate the conda env by prepending its bin (no `conda activate` needed)
export PATH=/bigdata/godziklab/shared/Xinru/302038/env/bin:$PATH
DATASETS=(SC-MI-GSE269269)
D=${DATASETS[${SLURM_ARRAY_TASK_ID:-0}]}
python scripts/01_ingest_qc/code/ingest_qc.py --config configs/hpcc.yaml --dataset "$D"
