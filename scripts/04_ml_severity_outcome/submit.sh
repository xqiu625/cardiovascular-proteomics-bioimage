#!/bin/bash -l
#SBATCH --job-name=platelet_cv_04_ml_severity_outcome
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/04_ml_severity_outcome_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
stage_python="${PYTHON:-python}"
"$stage_python" scripts/04_ml_severity_outcome/code/ml_severity.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269 --label condition "$@"
