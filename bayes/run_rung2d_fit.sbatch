#!/bin/bash
#SBATCH --job-name=bayes_r2dfit
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=roar_logs/bayes_r2dfit_%j.out
## Rung-2d REAL-DATA Bayes fit (rung 2b + coalition-specific target effect; audit cancellation check). Uses the rung-2b export.
set -euo pipefail
source roar/env.sh; module load gcc/13.4.0
export CMDSTAN=/storage/group/LiberalArts/default/jfe4_collab/strategic_targeting_joint/joint/cmdstan/cmdstan-2.38.0
Rscript bayes/fit_rung2d.R --in=bayes/out_rung2b_fmid --chains=4 --iter=1000 --seed=123 --s1_weights=offset
Rscript bayes/role_utilities.R --in=bayes/out_rung2b_fmid --draws=bayes/out_rung2b_fmid/rung2d_draws.rds --tag=rung2d
