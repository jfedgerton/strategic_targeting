#!/bin/bash
#SBATCH --job-name=main1n_exp
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=roar_logs/main1n_exp_%j.out
## Dec 28 2026 (PI): rebuild the MAIN frame with the settled co-starter weights 1/n (config/settled.R). Step 1 of 3.
## Main staying-out export + fit (bayes/out_fp_fmid), fingerprint refreeze, copy as the rung-2b/2c input (bayes/out_rung2b_fmid).
## The unit-weight folders were renamed *_unit beforehand (kept, not deleted). Submit from the repo root.
set -euo pipefail
source roar/env.sh; module load gcc/13.4.0   # Stan needs this compiler; the system g++ failed to link in job 59213701
Rscript tests/test_settled.R --skip_mv   # mv_lib.sh stays untouched on Roar until the multiverse finishes
for d in bayes/out_fp_fmid bayes/out_rung2b_fmid; do [ ! -e $d ] || { echo "$d exists: rename the unit-weight version first"; exit 1; }; done
O=output_full; SPEC='BOOKraw_ptadesta|igo+def+off+pta+dca|pr'
MV=$O/multiverse_roar; DYF="${DYF:-$MV/stayout/DY.rds}"
R_DATATABLE_NUM_THREADS=1 Rscript bayes/export_rung0.R --build=$O/stage2/builds/w1_fmid --dump=$MV/dumps/lead1n_w1d_fmid.rds \
  --exclude_dump=$O/dumps/long_init_bon_w1d_relyear_fmid.rds --positions=$O/positions/positions_core_BOOKraw_ptadesta.rds --spec="$SPEC" \
  --edges_dir=$O/stage2/edges --dyads=$DYF --out=bayes/out_fp_fmid --rate2=0.05 --seed=123 --export_k=20
Rscript sim/bargain_tournament/freeze_fingerprints.R --in=bayes/out_fp_fmid --out=sim/bargain_tournament/fingerprints.json
cp -r bayes/out_fp_fmid bayes/out_rung2b_fmid
echo MAIN1N_EXPORT_DONE
