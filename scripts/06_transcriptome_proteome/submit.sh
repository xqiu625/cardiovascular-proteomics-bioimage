#!/bin/bash -l
#SBATCH --job-name=302038_06_transcriptome_proteome
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/06_transcriptome_proteome_%A.out
set -euo pipefail
export PATH=/bigdata/godziklab/shared/Xinru/302038/env/bin:$PATH
echo "edit this submit to pass the stage-specific args (see scripts/06_transcriptome_proteome/code/)"
