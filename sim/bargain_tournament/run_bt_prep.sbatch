#!/bin/bash
#SBATCH --job-name=bt_prep
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=roar_logs/bt_prep_%j.out
## Tournament prep: the real wars (export_wars.R) and their refit with the simulation's own stage-1 estimator (ref_real.py) -> reference.json,
## pos_coef.json. Needs bayes/out_fp_fmid (run_freeze.sbatch). Submit from the repo root.
set -euo pipefail
source roar/env.sh
Rscript sim/bargain_tournament/export_wars.R --in=bayes/out_fp_fmid --out=sim/bargain_tournament/out/wars.csv
cd sim/bargain_tournament
OMP_NUM_THREADS=1 ../../bayes/.venv/bin/python ref_real.py --wars out/wars.csv --out_dir out
