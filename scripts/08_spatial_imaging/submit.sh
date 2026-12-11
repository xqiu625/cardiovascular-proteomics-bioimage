#!/bin/bash -l
#SBATCH --job-name=302038_08_spatial_imaging
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/08_spatial_imaging_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
stage_python="${PYTHON:-python}"
"$stage_python" scripts/08_spatial_imaging/code/spatial_imaging.py --config configs/hpcc.yaml --pair Control,Plaque "$@"
