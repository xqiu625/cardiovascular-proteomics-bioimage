#!/bin/bash -l
#SBATCH --job-name=302038_02_integration
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/02_integration_%A.out
set -euo pipefail
export PATH=/bigdata/godziklab/shared/Xinru/302038/env/bin:$PATH
python scripts/02_integration/code/integrate.py --config configs/hpcc.yaml --dataset SC-MI-GSE269269
