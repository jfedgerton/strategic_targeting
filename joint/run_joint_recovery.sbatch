#!/bin/bash
#SBATCH --job-name=joint_recov
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --array=0-4
#SBATCH --output=joint/out/joint_recov_%A_%a.log
## Recovery simulation (audit J-11): scenarios a, b, c03, c05, d; one replicate each; 4 chains x (1000 + 1000); seed 123 + offsets.
## Submit from the repo root: mkdir -p joint/out && sbatch joint/run_joint_recovery.sbatch
set -euo pipefail
module load r/4.2.1 gcc/13.4.0
SCN=(a b c03 c05 d)
Rscript joint/joint_recovery.R ${SCN[$SLURM_ARRAY_TASK_ID]} 1
