#!/bin/bash
#SBATCH --job-name=joint_pilot
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=joint/out/joint_pilot_%j.log
## Joint stage 1-2 model (shared target RE + stage-2 dispute RE), 4 chains x (1000 warmup + 1000 draws), seed 123.
## Submit from the repo root: mkdir -p joint/out && sbatch joint/run_joint_pilot.sbatch
set -euo pipefail
module load r/4.2.1 gcc/13.4.0
[ -n "${CMDSTAN:-}" ] && echo "CMDSTAN=$CMDSTAN"
Rscript joint/joint_fit.R 4 1000 1000
