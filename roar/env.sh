## roar/env.sh -- the R environment on Roar, sourced by every roar/*.sbatch job. Set R_MODULE to the module that provides R 4.x with
## data.table, survival, MASS, ggplot2 and peacesciencer 1.2.0 (check with `module avail r` and roar/mv_setup.sbatch's environment record).
R_MODULE="${R_MODULE:-}"
if [ -n "$R_MODULE" ]; then module load "$R_MODULE" || { echo "cannot load module $R_MODULE"; exit 2; }; fi
command -v Rscript > /dev/null || { echo "Rscript not found: set R_MODULE in roar/env.sh or the job environment"; exit 2; }
export R_DATATABLE_NUM_THREADS=1 OMP_NUM_THREADS=1
