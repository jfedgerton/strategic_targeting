#!/bin/bash
#SBATCH --job-name=bayes_r2arec20
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=12:00:00
#SBATCH --output=roar_logs/bayes_r2arec20_%A_%a.out
#SBATCH --array=0-3
## Rung-2a recovery simulation (fake data only; joint Bayes, fixed role surfaces, shared state sender effect, dispute effect, no target RE), 5 replicates, seeds 123-127. Submit from the repo root.
## Needs the venv: python3 -m venv bayes/.venv && bayes/.venv/bin/pip install cmdstanpy pandas numpy  (cmdstanpy 1.0.0 on Roar, Dec 25 2026)
## CmdStan: the GCC-13 build in the strategic_targeting_joint clone (see joint/run_cmdstan_setup.sbatch).
set -euo pipefail
module load gcc/13.4.0
export CMDSTAN=/storage/group/LiberalArts/default/jfe4_collab/strategic_targeting_joint/joint/cmdstan/cmdstan-2.38.0
bayes/.venv/bin/python bayes/rung2a_recovery.py 5 bayes/out_recovery_r2a_v2_t${SLURM_ARRAY_TASK_ID} $((SLURM_ARRAY_TASK_ID * 5))
