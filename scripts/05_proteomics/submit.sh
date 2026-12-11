#!/bin/bash -l
#SBATCH --job-name=platelet_cv_05_proteomics
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/05_proteomics_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
stage_python="${PYTHON:-python}"
"$stage_python" scripts/05_proteomics/code/proteome_ingest.py --config configs/hpcc.yaml  "$@"
