#!/bin/bash
#SBATCH --job-name=bayes_r2anob
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=12:00:00
#SBATCH --output=roar_logs/bayes_r2anob_%j.out
## DIAGNOSTIC: rung-2a recovery with NO target effects in the simulated world (R2A_NOB=1); joint Bayes, fixed role surfaces, shared state sender effect, dispute effect, no target RE), 5 replicates, seeds 123-127. Submit from the repo root.
## Needs the venv: python3 -m venv bayes/.venv && bayes/.venv/bin/pip install cmdstanpy pandas numpy  (cmdstanpy 1.0.0 on Roar, Dec 25 2026)
## CmdStan: the GCC-13 build in the strategic_targeting_joint clone (see joint/run_cmdstan_setup.sbatch).
set -euo pipefail
module load gcc/13.4.0
export CMDSTAN=/storage/group/LiberalArts/default/jfe4_collab/strategic_targeting_joint/joint/cmdstan/cmdstan-2.38.0
R2A_NOB=1 bayes/.venv/bin/python bayes/rung2a_recovery.py 5 bayes/out_recovery_r2a_nob
