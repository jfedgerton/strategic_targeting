#!/bin/bash
#SBATCH --job-name=bayes_r0exp
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=roar_logs/bayes_r0exp_%j.out
## Rung-0 real-data export (frequentist fits only; no Bayes fit): main staying-out stage 1 (unit weights) and main monthly stage 2 (one-way),
## fatal MIDs, window 1, main measure. Submit from the repo root. DYF: the dyad-year file the Roar setup built (override with DYF=...).
set -euo pipefail
source roar/env.sh
O=output_full; SPEC='BOOKraw_ptadesta|igo+def+off+pta+dca|pr'
DYF="${DYF:-$O/paper/stayout/DY.rds}"
R_DATATABLE_NUM_THREADS=1 Rscript bayes/export_rung0.R --build=$O/paper/builds/w1_fmid --dump=$O/dumps_lead1n/long_init_bon_w1d_relyear_fmid.rds \
  --exclude_dump=$O/dumps/long_init_bon_w1d_relyear_fmid.rds --positions=$O/positions/positions_core_BOOKraw_ptadesta.rds --spec="$SPEC" \
  --edges_dir=$O/stage2/edges --dyads=$DYF --out=bayes/out_rung0_fmid --rate2=0.05 --seed=123 --export_k=20
