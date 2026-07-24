#!/bin/bash -l
#SBATCH --job-name=302038_03_subpopulations
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/03_subpopulations_%A.out
set -euo pipefail
export PATH=/bigdata/godziklab/shared/Xinru/302038/env/bin:$PATH
python scripts/03_subpopulations/code/subpop.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269
