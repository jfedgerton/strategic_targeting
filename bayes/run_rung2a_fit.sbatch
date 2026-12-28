#!/bin/bash
#SBATCH --job-name=bayes_r2afit
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=roar_logs/bayes_r2afit_%j.out
## Rung-2a REAL-DATA Bayes fit (fixed surfaces + shared state sender effect + dispute effect, joint likelihood). After run_rung2a_export.sbatch. Submit from the repo root.
set -euo pipefail
source roar/env.sh; module load gcc/13.4.0
export CMDSTAN=/storage/group/LiberalArts/default/jfe4_collab/strategic_targeting_joint/joint/cmdstan/cmdstan-2.38.0
Rscript bayes/fit_rung2a.R --in=bayes/out_rung2a_fmid --chains=4 --iter=1000 --seed=123 --s1_weights=offset
Rscript bayes/role_utilities.R --in=bayes/out_rung2a_fmid --draws=bayes/out_rung2a_fmid/rung2a_draws.rds --tag=rung2a_v2
