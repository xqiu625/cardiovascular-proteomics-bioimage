#!/bin/bash -l
#SBATCH --job-name=platelet_cv_01_ingest_qc
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/01_ingest_qc_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
stage_python="${PYTHON:-python}"
"$stage_python" scripts/01_ingest_qc/code/ingest_qc.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269 "$@"
