#!/bin/bash
#SBATCH --job-name=multiqc
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=fastqc/multiqc_%j.out
#SBATCH --error=fastqc/multiqc_%j.err

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

multiqc . --outdir . --force
