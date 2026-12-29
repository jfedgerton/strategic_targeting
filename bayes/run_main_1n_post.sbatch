#!/bin/bash
#SBATCH --job-name=main1n_post
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=roar_logs/main1n_post_%j.out
## Dec 28 2026 (PI): step 3 of 3 -- everything downstream of the 1/n main frame: surface exports, realized-choice tests and gaps,
## initiator strength, weighted gaps. Figures are redrawn afterwards from these CSVs (bayes/surface_maps/plot_*.py).
set -euo pipefail
source roar/env.sh; module load gcc/13.4.0   # Stan needs this compiler; the system g++ failed to link in job 59213701
Rscript tests/test_settled.R --skip_mv   # mv_lib.sh stays untouched on Roar until the multiverse finishes
Rscript bayes/surface_maps/export_surfaces.R
Rscript bayes/realized/realized_tests.R
Rscript bayes/realized/realized_gaps.R
Rscript bayes/realized/initiator_strength.R
Rscript bayes/realized/weighted_gaps.R
echo MAIN1N_POST_DONE
