#!/bin/bash
## paper/run_main5.sh -- one pipeline for the paper's main table and multiverse figures, settled specification (PI 2027-01-01).
## Steps run in order; each skips if its output exists (delete the folder to refit) and stops on any failure (set -euo pipefail).
##   1 stage 1 (staying out, point fit)            R/s1_stayout.R            (reused: the multiverse main stay-out cell)
##   2 stage 2 alone (point fit)                   paper/s2_alone.R
##   3 joint bootstrap, stages 1 & 2 (B = 2000)    R/s2_monthly_main.R
##   4 latent additive effects (Bayes rung 2a)     bayes/fit_rung2a.R on the 1/n export
##   5 additive and multiplicative effects (AME)   bayes/fit_rung2c.R on the 1/n export (reused: Dec 29 fit)
##   6 main table (LaTeX + CSV)                    paper/main5_table.R
##   7 multiverse figures                          paper/mv_figs.R
## Usage (repo root, on a compute node): bash paper/run_main5.sh [--only=N]   seed 123 throughout
set -euo pipefail
cd "$(dirname "$0")/.."
source roar/env.sh; module load gcc/13.4.0
ONLY=""; for a in "$@"; do case $a in --only=*) ONLY=${a#--only=};; esac; done
run() { [[ -z "$ONLY" || "$ONLY" == "$1" ]]; }
OUT=output_full/paper/main5; mkdir -p $OUT; LOG=$OUT/run_$(date +%Y%m%d_%H%M%S).log
say() { echo "[$(date +%H:%M:%S)] $*" | tee -a $LOG; }
BUILD=output_full/stage2/builds/w1_fmid
DUMP=output_full/multiverse_roar/dumps/lead1n_w1d_fmid.rds
POS=output_full/positions/positions_core_BOOKraw_ptadesta.rds
SPEC='BOOKraw_ptadesta|igo+def+off+pta+dca|pr'
EDGES=output_full/stage2/edges
S1DIR=output_full/multiverse_roar/stayout/w1_fmid/t-each_w-1n_d-none_c-full_r0.25_g-raw_v-1_k-all/positions_core_BOOKraw_ptadesta_n8_c001/6ea10d0195fc
BAYES=bayes/out_rung2b_fmid          # the 1/n export (Dec 28) with the rung 2c fit (Dec 29)
LAE=bayes/out_rung2a_1n_fmid          # rung 2a refit on the same 1/n export
say "settled spec: $SPEC | build $BUILD | dump $DUMP"
for f in $BUILD $DUMP $POS $EDGES $S1DIR/s1_stayout_f45.csv $S1DIR/s1_stayout_coef.csv $BAYES/rung0_standata.rds; do [[ -e $f ]] || { say "MISSING $f"; exit 1; }; done

if run 1; then say "step 1: stage 1 = multiverse main stay-out cell $S1DIR"; grep -q 'BOOKraw_ptadesta' $S1DIR/spec.txt || { say "step 1: spec.txt does not name the main measure"; exit 1; }; fi
if run 2; then if [[ -f $OUT/s2_alone/s2_alone_coef.csv ]]; then say "step 2: reuse"; else say "step 2: stage 2 alone"
  Rscript paper/s2_alone.R --build=$BUILD --positions=$POS --spec="$SPEC" --edges_dir=$EDGES --out=$OUT/s2_alone 2>&1 | tee -a $LOG; fi; fi
if run 3; then if [[ -f $OUT/joint_boot/monthly_main_draws.rds ]]; then say "step 3: reuse"; else say "step 3: joint bootstrap B=2000"
  Rscript R/s2_monthly_main.R --build=$BUILD --dump=$DUMP --positions=$POS --spec="$SPEC" --edges_dir=$EDGES --out=$OUT/joint_boot \
    --B=2000 --cores=${SLURM_CPUS_PER_TASK:-8} --tie=each --rivalry=1 --gaps=raw 2>&1 | tee -a $LOG; fi; fi
if run 4; then if [[ -f $LAE/rung2a_draws.rds ]]; then say "step 4: reuse"; else say "step 4: rung 2a on the 1/n export"
  mkdir -p $LAE; cp $BAYES/rung0_standata.rds $LAE/
  Rscript bayes/fit_rung2a.R --in=$LAE --chains=4 --iter=1000 --seed=123 --s1_weights=offset 2>&1 | tee -a $LOG; fi; fi
if run 5; then [[ -f $BAYES/rung2c_draws.rds ]] || { say "step 5: rung 2c draws missing in $BAYES"; exit 1; }; say "step 5: reuse rung 2c ($BAYES)"; fi
if run 6; then say "step 6: table"
  Rscript paper/main5_table.R --s1=$S1DIR --s2=$OUT/s2_alone --joint=$OUT/joint_boot --lae=$LAE --ame=$BAYES --out=$OUT --draft=${DRAFT:-0} 2>&1 | tee -a $LOG; fi
if run 7; then say "step 7: multiverse figures"; Rscript paper/mv_figs.R --mv=output_full/multiverse_roar --out=$OUT/figs 2>&1 | tee -a $LOG; fi
say "RUN_MAIN5_DONE"
