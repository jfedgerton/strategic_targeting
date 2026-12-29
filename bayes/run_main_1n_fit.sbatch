#!/bin/bash
#SBATCH --job-name=main1n_2c
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=roar_logs/main1n_2c_%j.out
## Dec 28 2026 (PI): step 2 of 3 -- rung 2c (the Bayes model closest to the DGP) on the 1/n main frame, same settings as run_rung2c_fit.sbatch.
set -euo pipefail
source roar/env.sh; module load gcc/13.4.0   # Stan needs this compiler; the system g++ failed to link in job 59213701
Rscript tests/test_settled.R --skip_mv   # mv_lib.sh stays untouched on Roar until the multiverse finishes
Rscript bayes/fit_rung2c.R --in=bayes/out_rung2b_fmid --chains=4 --iter=1000 --seed=123 --s1_weights=offset
Rscript bayes/role_utilities.R --in=bayes/out_rung2b_fmid --draws=bayes/out_rung2b_fmid/rung2c_draws.rds --tag=rung2c_v2
echo MAIN1N_2C_DONE
