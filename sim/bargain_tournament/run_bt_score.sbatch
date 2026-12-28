#!/bin/bash
#SBATCH --job-name=bt_score
#SBATCH --account=open
#SBATCH --partition=open
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=roar_logs/bt_score_%j.out
## Score every entry against the frozen fingerprints. After run_tournament.sbatch. Submit from the repo root.
set -euo pipefail
mkdir -p roar_logs
cd sim/bargain_tournament
../../bayes/.venv/bin/python score.py --fp fingerprints.json --ref out/reference.json --sims out/sims --out out/tournament_table.csv
