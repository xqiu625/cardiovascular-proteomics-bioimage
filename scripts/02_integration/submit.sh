#!/bin/bash -l
#SBATCH --job-name=platelet_cv_02_integration
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/02_integration_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
stage_python="${PYTHON:-python}"
"$stage_python" scripts/02_integration/code/integrate.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269 "$@"
