#!/bin/bash
#SBATCH --job-name=cmdstan_setup
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=joint/out/cmdstan_setup_%j.log
## Project-local CmdStan 2.38.0 built with GCC 13.4 (the shared ~/.cmdstan build does not link under either r/4.2.1's gcc 8.5 or gcc 13).
## Leaves ~/.cmdstan untouched. First, on the login node from the repo root (compute nodes may lack internet; G-039: make both folders first):
##   mkdir -p joint/cmdstan joint/out
##   wget -q -O joint/cmdstan/cmdstan-2.38.0.tar.gz https://github.com/stan-dev/cmdstan/releases/download/v2.38.0/cmdstan-2.38.0.tar.gz
## Then submit from the repo root.
set -euo pipefail
module load r/4.2.1 gcc/13.4.0
mkdir -p joint/cmdstan
Rscript -e 'cmdstanr::install_cmdstan(dir = "joint/cmdstan", release_file = "joint/cmdstan/cmdstan-2.38.0.tar.gz", cores = 4, overwrite = FALSE); cmdstanr::set_cmdstan_path(file.path("joint/cmdstan", "cmdstan-2.38.0")); m <- cmdstanr::cmdstan_model("joint/joint_model.stan", dir = "joint/out", force_recompile = TRUE); cat("COMPILE OK", m$exe_file(), "\n")'
