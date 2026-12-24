#!/bin/bash
## roar/mv_gather.sbatch -- after the arrays (submit with --dependency=afterany:<array job ids>):
##   sbatch --export=ALL,MV=$MV --dependency=afterany:<id1>:<id2>:<id3> roar/mv_gather.sbatch
#SBATCH --job-name=mv_gather
#SBATCH --account=open
#SBATCH --partition=open
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=roar_logs/mv_gather_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"; source roar/env.sh; source config.sh
: "${MV:?set MV to the multiverse folder}"
Rscript roar/mv_gather.R --mv=$MV --main_spec="$MAIN_SPEC"
