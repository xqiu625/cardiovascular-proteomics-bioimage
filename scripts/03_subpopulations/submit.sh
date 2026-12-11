#!/bin/bash -l
#SBATCH --job-name=platelet_cv_03_subpopulations
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/03_subpopulations_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
stage_python="${PYTHON:-python}"
"$stage_python" scripts/03_subpopulations/code/subpop.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269 "$@"
