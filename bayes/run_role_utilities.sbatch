#!/bin/bash
#SBATCH --job-name=bayes_util
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=roar_logs/bayes_util_%j.out
## Audit fix (Dec 27): recompute role utilities and contrasts on the raw gap scale from the saved draws of the fits already run
## (rung 0, 2a, 2b; weighted stage-1 likelihood, as fitted). Submit from the repo root.
set -euo pipefail
source roar/env.sh
Rscript bayes/role_utilities.R --in=bayes/out_rung0_fmid --draws=bayes/out_rung0_fmid/rung0_draws.rds --tag=rung0
Rscript bayes/role_utilities.R --in=bayes/out_rung2a_fmid --draws=bayes/out_rung2a_fmid/rung2a_draws.rds --tag=rung2a
Rscript bayes/role_utilities.R --in=bayes/out_rung2b_fmid --draws=bayes/out_rung2b_fmid/rung2b_draws.rds --tag=rung2b
