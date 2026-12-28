#!/bin/bash
#SBATCH --job-name=realized_gaps
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=roar_logs/realized_gaps_%j.out
## mean realized gaps by role (bayes/realized/realized_gaps.R); PI Dec 28 2026. Seed 123.
set -euo pipefail
mkdir -p roar_logs
source roar/env.sh; module load gcc/13.4.0
Rscript bayes/realized/realized_gaps.R
