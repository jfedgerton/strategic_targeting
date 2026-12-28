#!/bin/bash
#SBATCH --job-name=bt_entry
#SBATCH --account=open
#SBATCH --partition=open
#SBATCH --requeue
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --array=0-8
#SBATCH --output=roar_logs/bt_entry_%A_%a.out
## Failed-bargain ABM tournament (revised plan, Dec 27 2026): one entry per array task, calibration + 50 replicates, seed 123.
## Needs run_bt_prep.sbatch first (sim/bargain_tournament/out/pos_coef.json for the POS entry). Submit from the repo root.
set -euo pipefail
mkdir -p roar_logs
ENTRIES=(NULL POS B0_T3 B1_T3 B2_T3 NOANT PARIAH B0_T0 B0_T2)
E=${ENTRIES[$SLURM_ARRAY_TASK_ID]}
mkdir -p sim/bargain_tournament/out/sims
cd sim/bargain_tournament
EXTRA=""; if [ "$E" = "POS" ]; then EXTRA="--pos_coef out/pos_coef.json"; fi
OMP_NUM_THREADS=1 ../../bayes/.venv/bin/python bt.py --entry $E --reps 50 --seed 123 --out out/sims/$E.csv $EXTRA
