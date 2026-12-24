#!/bin/bash
## roar/mv_setup.sbatch -- setup job before the arrays: variant dumps (run_multiverse.sh step 1), the dyad-year file for the staying-out cells,
## and a record of the R environment. Submit from the repo root: OUT=output_full sbatch --export=ALL roar/mv_setup.sbatch
#SBATCH --job-name=mv_setup
#SBATCH --account=open
#SBATCH --partition=open
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=roar_logs/mv_setup_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"; source roar/env.sh
O="${OUT:?set OUT}"; MV="${MV_DIR:-$O/multiverse}"; mkdir -p $MV/roar $MV/stayout
Rscript -e 'cat("R", R.version.string, "\n"); for (p in c("data.table", "survival", "MASS", "ggplot2", "peacesciencer", "parallel")) cat(p, as.character(packageVersion(p)), "\n")' | tee $MV/roar/environment.txt
echo "commit $(git rev-parse --short HEAD)" >> $MV/roar/environment.txt
CORES=${SLURM_CPUS_PER_TASK:-4} MV_STEPS="1" OUT=$O MV_DIR=$MV bash run_multiverse.sh
## GPT G-061: the dyad-year file is built into a temporary file, checked, then renamed; an existing file is reused only if it reads and its stamp
## (builder code and peacesciencer version) matches
DYF=$MV/stayout/DY.rds; DST="$(sha256sum R/s1_dyads.R | cut -c1-16) $(Rscript -e 'cat(as.character(packageVersion("peacesciencer")))')"
dy_ok() { [ -s $DYF ] && [ "$(cat $DYF.stamp 2>/dev/null)" = "$DST" ] && Rscript -e 'x <- readRDS(commandArgs(TRUE)[1]); stopifnot(is.data.frame(x$DY), nrow(x$DY) > 0)' $DYF > /dev/null 2>&1; }
if ! dy_ok; then rm -f $DYF $DYF.stamp; Rscript R/s1_dyads.R --out=$DYF.tmp.rds
  Rscript -e 'x <- readRDS(commandArgs(TRUE)[1]); stopifnot(is.data.frame(x$DY), nrow(x$DY) > 0)' $DYF.tmp.rds && mv $DYF.tmp.rds $DYF && echo "$DST" > $DYF.stamp; fi
dy_ok || { echo "dyad-year file failed its check"; exit 1; }
echo "MV_SETUP_DONE"
