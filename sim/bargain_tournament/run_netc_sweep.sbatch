#!/bin/bash
#SBATCH --job-name=bt_netc
#SBATCH --account=open
#SBATCH --partition=open
#SBATCH --requeue
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --array=0-4
#SBATCH --output=roar_logs/bt_netc_%A_%a.out
## Network-bargaining entry (NETC, PI Dec 28): public ties, private activation, mode choice, continuous support. Response curve over the
## selectivity of support (logistic SCALE; smaller = ties predict support more sharply), 50 replicates each, seed 123. Submit from the repo root.
set -euo pipefail
mkdir -p roar_logs
SCALES=(0.25 0.5 1 2 4)
S=${SCALES[$SLURM_ARRAY_TASK_ID]}
mkdir -p sim/bargain_tournament/out/sims
cd sim/bargain_tournament
OMP_NUM_THREADS=1 ../../bayes/.venv/bin/python bt.py --entry NETC --scale $S --reps 50 --seed 123 --out out/sims/NETC_s$S.csv
