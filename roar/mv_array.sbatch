#!/bin/bash
## roar/mv_array.sbatch -- one array element per task line. Submit from the repo root, one array per list (roar/mv_tasks.sh prints the counts):
##   sbatch --export=ALL,TASKS=$MV/roar/tasks_sweep.tsv --array=1-<N>%100 roar/mv_array.sbatch
##   sbatch --export=ALL,TASKS=$MV/roar/tasks_so.tsv    --array=1-<N>%100 roar/mv_array.sbatch
##   sbatch --export=ALL,TASKS=$MV/roar/tasks_tw.tsv    --array=1-<N>%20 --mem=16G --time=24:00:00 roar/mv_array.sbatch
## Preemption on the open partition requeues the element; a rerun skips tasks already OK at this commit.
#SBATCH --job-name=mv_array
#SBATCH --account=open
#SBATCH --partition=open
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --requeue
#SBATCH --output=roar_logs/mv_array_%A_%a.out
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"; source roar/env.sh
: "${TASKS:?set TASKS to a task list}"
bash roar/mv_run.sh "$TASKS" "${SLURM_ARRAY_TASK_ID:?not an array job}"
