#!/bin/bash
#SBATCH --job-name=bt_theory15
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=roar_logs/bt_theory15_%j.out
## THEORY entry (PI-approved Dec 28, options 1 + 2): NETC ties / private activation / mode choice + Tullock decisiveness GD = 2 +
## cost of losing CL = 0.1 + spoils-and-ties joining (LAM = 0.5). 50 replicates, seed 123; sensitivity GD = 1.5 (PI Dec 28); jfe4_cr_default (open credits used up this month).
set -euo pipefail
mkdir -p roar_logs sim/bargain_tournament/out/sims
cd sim/bargain_tournament
OMP_NUM_THREADS=1 ../../bayes/.venv/bin/python bt.py --entry THEORY --reps 50 --seed 123 --gd 1.5 --out out/sims/THEORY_g1.5.csv
