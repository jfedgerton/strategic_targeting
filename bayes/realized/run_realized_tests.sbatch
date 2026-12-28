#!/bin/bash
#SBATCH --job-name=realized_tests
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=roar_logs/realized_tests_%j.out
## H1c / H2d realized-share tests (bayes/realized/realized_tests.R); PI Dec 28 2026. Seed 123.
set -euo pipefail
mkdir -p roar_logs
source roar/env.sh; module load gcc/13.4.0
Rscript bayes/realized/realized_tests.R
