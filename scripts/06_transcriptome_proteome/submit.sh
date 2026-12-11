#!/bin/bash -l
#SBATCH --job-name=platelet_cv_06_transcriptome_proteome
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/06_transcriptome_proteome_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
stage_python="${PYTHON:-python}"
"$stage_python" scripts/06_transcriptome_proteome/code/integrate_rna_prot.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269 "$@"
