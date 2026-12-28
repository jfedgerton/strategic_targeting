#!/bin/bash
#SBATCH --job-name=bayes_r2crec20
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=24:00:00
#SBATCH --output=roar_logs/bayes_r2crec20_%A_%a.out
#SBATCH --array=0-3
## Rung-2c recovery simulation (fake data; rung 2b + AME-style sender x target term), 5 replicates, seeds 123-127.
## Needs the venv: python3 -m venv bayes/.venv && bayes/.venv/bin/pip install cmdstanpy pandas numpy  (cmdstanpy 1.0.0 on Roar, Dec 25 2026)
## CmdStan: the GCC-13 build in the strategic_targeting_joint clone (see joint/run_cmdstan_setup.sbatch).
set -euo pipefail
module load gcc/13.4.0
export CMDSTAN=/storage/group/LiberalArts/default/jfe4_collab/strategic_targeting_joint/joint/cmdstan/cmdstan-2.38.0
bayes/.venv/bin/python bayes/rung2c_recovery.py 5 bayes/out_recovery_r2c_v2_t${SLURM_ARRAY_TASK_ID} $((SLURM_ARRAY_TASK_ID * 5))
