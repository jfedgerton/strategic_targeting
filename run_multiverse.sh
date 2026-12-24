#!/usr/bin/env bash
## run_multiverse.sh -- the model multiverse (PI 2026-12-19): every relational measure x every window x {fmid, mid} x every model, joint
## two-stage FE point fits. Each cell writes its two separate stages as well (R/lib/s2_cell.R joint_fe_cell):
##   S1NF    stage 1 alone (between targets, no target FE)          S1   stage-1 target-FE contrasts (the joint model's step 1)
##   S2      joint stage 2 (with theta = bbar)                       S2ALONE  stage 2 alone (same design, no theta; only A, C, A_dropcoal, C_dropcoal)
##   S2C / S2ALONEC  model C only: originator entry against the primary initiator - target gap (joint / alone)
## Models (docs/consistency_directions.md):
##   A          bilateral vs coalition initiators (the main init dump)
##   C          pooled stage 1 (06_make_variants.R --variant=pool) + S2_DESIGN_C
##   A_dispwt   model A with each dispute's stage-1 events weighted to sum to its mean event weight (--variant=dispwt)
##   A_dropcoal model A without the 6 disputes with the most coalition events, in both stages (--variant=dropcoal --n=6)
##   C_dispwt / C_dropcoal  model C on the same two robustness frames (the A_* variant dump, then --variant=pool)
##   B, B_dispwt, B_dropcoal  model B (coalition events split by 1 vs 2+ partners, --variant=count) on the main and the two robustness frames
## PI 2026-12-21 stage-1 counting frames (06_make_variants.R): the MAIN stage 1 is A_lead1 (one decision per dispute: the dispute's earliest COW
##   originator; window-promoted co-originators are stage-2 entries only); its coalition flag is the dump's window, so the windows dimension is the
##   onset-window sweep. A_leadonly (F3: every COW originator, unweighted) and A_leadentry (F4: every COW originator, weight 1 / initiating-side
##   size at entry) run on the named measures, as the other robustness frames. A (F1, per event) and A_dispwt (F2) are unchanged.
## Scope: A, B, C over every measure (all layer combinations, incl. the 236 grid measures); *_dispwt and *_dropcoal over the named measures only.
## Order in a fresh output folder: run_all.sh (TYPES=init; it runs run_paper.sh step 1 itself for the book and grid positions),
## then run_stage2.sh steps 1-2 (edges, builds for every window x sample), then this script.
## Steps (each resumable): 1 variant dumps; 2 sweeps; 3 directional-consistency summary (R/consistency.R);
##   4 A_lead1_2way (PI 2026-12-23): the two-way anticipation loop (R/s2_monthly_main.R --twoway=1, point fits) on the lead1 frame for the two
##     named measures x every window x {fmid, mid}; MV_TW_PAR cells at a time (default 4; ~6-8 GB each). Summary: $MV/summary/twoway_named.csv
##     (MV_TW_FRAME=A_lead1n, the default since PI 2026-12-23: folder twoway_lead1n, summary twoway_lead1n_named.csv)
##   5 staying-out cells (PI 2026-12-23): R/s1_dyads.R once, then R/s1_stayout.R on the lead1n frame for every measure x window x sample
##     (25% sampling; named measures also 10% and 50%); MV_SO_PAR cells at a time (default 12). Summary: $MV/summary/stayout_all.csv
##   Steps run in the order 1, 2, 4, 5, 3: the consistency summary reads every other step's cells.
## PI 2026-12-24 decision grid on the lead1n frame (whoever started the war; R/lib/s2_cell.R s1_tie_rule / s1_options), both model sets:
##   main tier     A_lead1n       all measures; co-starters each 1/n (between targets) | step 5: unit weights, 25% sampling (staying out)
##   decision tier A_lead1n_dec   named measures; tie rule (each avg lowest strongest weakest central isolated, plus rand seeds MV_TIE_SEEDS,
##                                default none) x co-starter weight (1n, unit); avg in the between-target model only
##   one-at-a-time A_lead1n_one   named measures, one change from the main spec: drop dispute 31 (1900 China, 8 co-starters), no dyadic
##                                controls, extreme gaps capped at the 1st / 99th percentiles (PI 2026-12-24); staying out also 10% and 50% sampling
##   Sweep folders: A_lead1n, A_lead1n_t-<tie>_w-<weight>, A_lead1n_o-drop31, A_lead1n_o-ctrlnone, A_lead1n_o-gapscapped.
##   Stage 2 of every sweep cell is the main model's monthly MNL (PI 2026-12-24, R/lib/s2_cell.R s2_monthly_design).
## Mechanics check: OUT=output_test WINDOWS="0 1" MV_MAX_CELLS=2 MV_POS="positions_core_BOOKraw_ptadesta.rds,positions_core_Graw.rds" ./run_multiverse.sh
## Usage: OUT=output_v5 ./run_multiverse.sh        (optional: MV_STEPS="1 2 3", MV_MODELS="A A_lead1 B C A_dispwt B_dispwt C_dispwt A_dropcoal B_dropcoal C_dropcoal A_leadonly A_leadentry", MV_WINDOWS="0 1 2 3 4 5 6", MV_MAX_CELLS=0)
set -euo pipefail
cd "$(dirname "$0")"; source config.sh
## MV_DIR (GPT G-048 / G-049): the multiverse folder, default $OUT/multiverse; a mechanics check sets its own (e.g. $OUT/multiverse_check) so it
## never writes to, or is blocked by, the production folders
O="${OUT:-output_init}"; S2=$O/stage2; MV="${MV_DIR:-$O/multiverse}"; mkdir -p $MV/{dumps,sweep,summary,logs}
STEPS="${MV_STEPS:-1 2 3 4}"; MODELS="${MV_MODELS:-A A_lead1 B C A_dispwt B_dispwt C_dispwt A_dropcoal B_dropcoal C_dropcoal A_leadonly A_leadentry A_leadseq A_lead1n A_lead1n_dec A_lead1n_one}"
## PI 2026-12-19: the full sweep over every layer combination is A, B and C; the robustness frames (*_dispwt, *_dropcoal) run on the named
## measures only (the main book measure and its IGO-hyperedge counterpart), every window x sample
NAMED="${MAIN_SPEC};Graw_hyper_book|igo+def+off+dca+pta|pr"; MVW="${MV_WINDOWS:-$WINDOWS}"; MAXC="${MV_MAX_CELLS:-0}"
LOG=$MV/logs/run_$(date +%Y%m%d_%H%M%S).log
say() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }
die() { say "STOP: $*"; exit 1; }
runR() { local PAT=$1; shift; local T; T=$(mktemp); local rc=0; Rscript "$@" > "$T" 2>&1 || rc=$?; cat "$T" >> "$LOG"; grep -E "$PAT" "$T" | cut -c1-250 || true; rm -f "$T"; return $rc; }
has() { [[ " $STEPS " == *" $1 "* ]]; }
h() { shasum -a 256 "$1" | cut -c1-16; }
fresh() { [ -s "$1.stamp" ] && [ "$(cat "$1.stamp")" = "$2" ]; }
stamp() { echo "$2" > "$1.stamp.tmp" && mv "$1.stamp.tmp" "$1.stamp"; }
wtag() { [ "$1" -gt 0 ] && echo "_w${1}d" || echo ""; }
[ -e $O/.created_by_run_all ] || die "$O is not a run_all.sh output folder"
for M in $MODELS; do case $M in A|B|C|A_dispwt|B_dispwt|C_dispwt|A_dropcoal|B_dropcoal|C_dropcoal|A_lead1|A_leadonly|A_leadentry|A_leadseq|A_lead1n|A_lead1n_dec|A_lead1n_one) ;; *) die "unknown model $M";; esac; done
POSD=$O/positions
ALLPOS=$(ls "$POSD"/positions_*.rds 2>/dev/null | grep -v positions_cmp | paste -sd, - || true)
## MV_POS (mechanics checks only): restrict to the listed positions files, e.g. MV_POS="positions_core_BOOKraw_ptadesta.rds,positions_core_Graw.rds"
if [ -n "${MV_POS:-}" ]; then ALLPOS=$(echo "$MV_POS" | tr "," "\n" | sed "s|^|$POSD/|" | paste -sd, -); for f in $(echo $ALLPOS | tr "," " "); do [ -s $f ] || die "MV_POS file missing: $f"; done; fi
[ -n "$ALLPOS" ] || die "no positions files in $POSD"
ls "$POSD"/positions_core_G*.rds > /dev/null 2>&1 || die "grid positions missing in $POSD (run run_paper.sh step 1 first)"
[ -s $POSD/positions_core_BOOKraw_ptadesta.rds ] || die "main book measure missing (run_stage2.sh step 1)"
say "model multiverse | commit $(git rev-parse --short HEAD) | out $MV | models $MODELS | windows $MVW | positions files $(echo $ALLPOS | tr ',' '\n' | wc -l | tr -d ' ') | cores $CORES"

base_dump() { echo $O/dumps/long_init_bon$(wtag $1)_relyear_$2.rds; }
model_dump() { local M=$1 W=$2 SM=$3; case $M in A) base_dump $W $SM;; C) echo $MV/dumps/pool$(wtag $W)_$SM.rds;; A_dispwt) echo $MV/dumps/dispwt$(wtag $W)_$SM.rds;; A_dropcoal) echo $MV/dumps/dropcoal6$(wtag $W)_$SM.rds;; C_dispwt) echo $MV/dumps/dispwt_pool$(wtag $W)_$SM.rds;; C_dropcoal) echo $MV/dumps/dropcoal6_pool$(wtag $W)_$SM.rds;; B) echo $MV/dumps/count$(wtag $W)_$SM.rds;; B_dispwt) echo $MV/dumps/dispwt_count$(wtag $W)_$SM.rds;; B_dropcoal) echo $MV/dumps/dropcoal6_count$(wtag $W)_$SM.rds;; A_lead1) echo $MV/dumps/lead1$(wtag $W)_$SM.rds;; A_leadonly) echo $MV/dumps/leadonly$(wtag $W)_$SM.rds;; A_leadentry) echo $MV/dumps/leadentry$(wtag $W)_$SM.rds;; A_leadseq) echo $MV/dumps/leadseq$(wtag $W)_$SM.rds;; A_lead1n|A_lead1n_dec|A_lead1n_one) echo $MV/dumps/lead1n$(wtag $W)_$SM.rds;; esac; }

## lead1n decision grid (header): configurations "tie|weight|drop|controls" of a model, and the sweep folder of one configuration
lead1n_cfgs() { case $1 in
    A_lead1n) echo "each|1n|none|full|raw";;
    A_lead1n_dec) local c="" t_ w_; for t_ in each avg lowest strongest weakest central isolated $(for s_ in ${MV_TIE_SEEDS:-}; do printf "rand:%s " $s_; done); do
                    for w_ in 1n unit; do [ "$t_|$w_" = "each|1n" ] || c="$c $t_|$w_|none|full|raw"; done; done; echo $c;;
    A_lead1n_one) echo "each|1n|31|full|raw each|1n|none|none|raw each|1n|none|full|capped";;   # PI 2026-12-24: capped = extreme gaps capped at the 1st / 99th percentiles
    *) echo none;; esac; }
lead1n_outm() { local M=$1 CF=$2 t_ w_ d_ c_ g_; [ "$CF" = none ] && { echo $M; return; }; IFS='|' read -r t_ w_ d_ c_ g_ <<< "$CF"
  case $M in A_lead1n_dec) echo ${M%_dec}_t-${t_/:/}_w-$w_;; A_lead1n_one) if [ "$d_" != none ]; then echo ${M%_one}_o-drop$d_; elif [ "$c_" != full ]; then echo ${M%_one}_o-ctrl$c_; else echo ${M%_one}_o-gaps$g_; fi;; *) echo $M;; esac; }

## ---- 1. variant dumps ----
if has 1; then
  for W in $MVW; do for SM in fmid mid; do
    BD=$(base_dump $W $SM); [ -s $BD ] || die "missing stage-1 dump $BD"
    ## A-side frames first (C_* models pool them), so the order below matters
    for M in A_dispwt A_dropcoal B C B_dispwt C_dispwt B_dropcoal C_dropcoal A_lead1 A_leadonly A_leadentry A_leadseq A_lead1n; do
      [[ " $MODELS " == *" $M "* ]] || { [[ $M == A_* ]] && [[ " $MODELS " == *" C_${M#A_} "* || " $MODELS " == *" B_${M#A_} "* ]]; } || { [ $M = A_lead1n ] && [[ " $MODELS " == *" A_lead1n_"* ]]; } || { [ $M = A_leadseq ] && [[ " $MODELS " == *" A_lead1n"* ]]; } || continue
      F=$(model_dump $M $W $SM); SRC=$BD
      case $M in C) ARGS="--variant=pool";; A_dispwt) ARGS="--variant=dispwt";; A_dropcoal) ARGS="--variant=dropcoal --n=6";;
                 C_dispwt) SRC=$(model_dump A_dispwt $W $SM); ARGS="--variant=pool";; C_dropcoal) SRC=$(model_dump A_dropcoal $W $SM); ARGS="--variant=pool";;
                 B) ARGS="--variant=count";; B_dispwt) SRC=$(model_dump A_dispwt $W $SM); ARGS="--variant=count";; B_dropcoal) SRC=$(model_dump A_dropcoal $W $SM); ARGS="--variant=count";;
                 A_lead1) ARGS="--variant=lead1";; A_leadonly) ARGS="--variant=leadonly";; A_lead1n) ARGS="--variant=lead1n";;
                 A_leadentry|A_leadseq) CLF=$S2/builds/w${W}_${SM}/s2_classification_w0_6.rds; [ -s $CLF ] || die "missing $CLF (run_stage2.sh step 2)"; ARGS="--variant=${M#A_} --classification=$CLF --window=$W";; esac
      [ -s $SRC ] || die "missing source dump $SRC for $M"
      ST="$(h R/06_make_variants.R) $(h $SRC) $ARGS"; [[ $M == A_leadentry || $M == A_leadseq ]] && ST="$ST $(h $CLF)"
      { [ -s $F ] && fresh $F "$ST"; } && continue
      runR "pool:|dispwt:|dropcoal:|count:|lead1n:|leadseq:|wrote|Error" R/06_make_variants.R $SRC $F $ARGS || die "variant dump $M w$W $SM failed"
      stamp $F "$ST"
    done
  done; done
  say "1 variant dumps done"
fi

## ---- 2. sweeps: every model x window x sample over every positions file (all measures, incl. the 236 grid measures) ----
GAPS=""
if has 2; then
  for M in $MODELS; do for W in $MVW; do for SM in fmid mid; do
    BLD=$S2/builds/w${W}_${SM}; [ -s $BLD/s2_meta.rds ] || die "missing stage-2 build $BLD (run_stage2.sh step 2)"
    DP=$(model_dump $M $W $SM); [ -s $DP ] || die "missing dump $DP (step 1)"
    DES=ref; [[ $M == C* ]] && DES=C
    ## stage 2 alone is fitted only where the stage-2 rows or design differ (PI 2026-12-19): A, C, A_dropcoal, C_dropcoal. B* and *_dispwt change
    ## stage 1 only, so their stage-2-alone fit would repeat A's (or C's, or the dropcoal frame's) exactly.
    S2A=0; case $M in A|C|A_dropcoal|C_dropcoal|A_lead1n|A_lead1n_one) S2A=1;; esac   # PI 2026-12-24: stage 2 alone in the lead1n main tier and the drop-31 cells
    SPECARG=""; [[ $M == *_* && $M != A_lead1 && $M != A_lead1n ]] && SPECARG="--specs=$NAMED"   # A_lead1 / A_lead1n (MAIN stage 1) sweep every measure
    ## PI 2026-12-24 decision grid (header): one sweep folder per configuration "tie|weight|drop|controls" (lead1n_cfgs, lead1n_outm)
    for CF in $(lead1n_cfgs $M); do
      TIEARG=""; OUTM=$(lead1n_outm $M "$CF")
      if [ "$CF" != none ]; then IFS='|' read -r t_ w_ d_ c_ g_ <<< "$CF"
        case $t_ in rand:*) TIEARG="--tie=rand --tie_seed=${t_#rand:}";; *) TIEARG="--tie=$t_";; esac
        TIEARG="$TIEARG --costart_weight=$w_ --controls=$c_ --gaps=$g_"; [ "$d_" = none ] || TIEARG="$TIEARG --drop_disp=$d_"
      fi
      runR "measures|census|S2_SWEEP_DONE|S2_SWEEP_GAPS|Error" R/s2_05_sweep.R --build=$BLD --dump=$DP --edges_dir=$S2/edges --out=$MV/sweep/${OUTM}/w${W}_${SM} \
        --positions=$ALLPOS --design=$DES --s2alone=$S2A --cores=$CORES --max_cells=$MAXC $SPECARG $TIEARG && rc=0 || rc=$?
      if [ $rc -eq 3 ]; then say "WARNING: $OUTM w$W $SM finished with gaps (rerun to retry)"; GAPS="$GAPS ${OUTM}_w${W}_${SM}"; elif [ $rc -ne 0 ]; then die "sweep $OUTM w$W $SM failed (exit $rc)"; fi
      say "  sweep $OUTM w$W $SM done"
    done
  done; done; done
  say "2 sweeps done"
fi

## ---- 4. A_lead1_2way: two-way anticipation loop, named measures (PI 2026-12-23) ----
if has 4; then
  [ -s $O/layers_dy.rds ] || die "step 4: missing $O/layers_dy.rds (run_all.sh)"
  TWF="${MV_TW_FRAME:-A_lead1n}"; [[ $TWF == A_lead1 || $TWF == A_lead1n ]] || die "MV_TW_FRAME must be A_lead1 or A_lead1n"   # PI 2026-12-23: lead1n is the main frame
  TWD=$MV/twoway; [ $TWF = A_lead1n ] && TWD=$MV/twoway_lead1n; mkdir -p $TWD; PAR="${MV_TW_PAR:-4}"; TWFAIL=""
  tw_cell() { local W=$1 SM=$2 SP=$3 TAG=$4; local DP; DP=$(model_dump $TWF $W $SM); local BD=$S2/builds/w${W}_${SM} OD=$TWD/${TAG}_w${W}_${SM}
    local B0=${SP%%|*}; local PF; if [[ $B0 == G* ]]; then PF=$POSD/positions_core_${B0%%_*}.rds; else PF=$POSD/positions_core_${B0}.rds; fi
    [ -s $DP ] || { echo "missing dump $DP (step 1, $TWF)" > $OD.err; return 1; }; [ -s $BD/s2_meta.rds ] || { echo "missing build $BD" > $OD.err; return 1; }
    [ -s $PF ] || { echo "missing positions $PF" > $OD.err; return 1; }
    local EFL=$S2/edges/edges_book_raw.rds; [[ $B0 == G* ]] && EFL=$S2/edges/grid_layers.rds   # audit A-05: the spec's edge file and every lib file
    local S="$(h R/s2_monthly_main.R) $(for f in R/lib/s2_cf.R R/lib/s2.R R/lib/s2_fit.R R/lib/s2_cell.R R/lib/s2_pairwise.R R/lib/sry.R R/lib/grid.R; do h $f; done) $(h $EFL) $(h $DP) $(h $PF) $(h $O/layers_dy.rds) $(for f in $BD/*.rds; do h $f; done) $SP"
    if [ -s $OD/monthly_main_point.csv ] && fresh $OD/monthly_main_point.csv "$S" && [ -e $OD.ok ]; then rm -f $OD.err; return 0; fi
    rm -f $OD.ok $OD.err   # audit A-06/A-14: only a cell that finishes in this run is marked ok (and summarised)
    mkdir -p $OD; R_DATATABLE_NUM_THREADS=$(( CORES / PAR > 0 ? CORES / PAR : 1 )) Rscript R/s2_monthly_main.R --build=$BD --dump=$DP --positions=$PF --spec="$SP" --edges_dir=$S2/edges --out=$OD --B=0 --cores=1 \
      --twoway=1 --layers=$O/layers_dy.rds > $OD/run.log 2>&1 || { tail -5 $OD/run.log > $OD.err; return 1; }
    stamp $OD/monthly_main_point.csv "$S"; touch $OD.ok; }
  for W in $MVW; do for SM in fmid mid; do for SP in "$MAIN_SPEC" 'Graw_hyper_book|igo+def+off+dca+pta|pr'; do
    TAG=main; [[ $SP == G* ]] && TAG=hyper
    while [ "$(jobs -rp | wc -l | tr -d ' ')" -ge "$PAR" ]; do sleep 5; done
    ( tw_cell $W $SM "$SP" $TAG ) &
  done; done; done; wait
  for f in $TWD/*.err; do [ -e "$f" ] && { say "WARNING: two-way cell $(basename $f .err) failed: $(tail -1 $f)"; TWFAIL="$TWFAIL $(basename $f .err)"; }; done
  runR "TWOWAY_SUMMARY|Error" -e 'library(data.table); d <- commandArgs(TRUE)[1]; fs <- Sys.glob(file.path(d, "*_w*_*", "monthly_main_point.csv")); fs <- fs[file.exists(paste0(dirname(fs), ".ok"))]
    X <- rbindlist(lapply(fs, function(f) { m <- regmatches(basename(dirname(f)), regexec("^(main|hyper)_w([0-9])_(fmid|mid)$", basename(dirname(f))))[[1]]
      cbind(fread(f)[grepl("^TW:S1|^S1NF.coal-bil|^TW:[ABO]:(bbar|mean_tie)", quantity)], measure = m[2], window = as.integer(m[3]), sample = m[4]) }))
    fwrite(X, file.path(d, "..", "summary", paste0(basename(d), "_named.csv"))); cat("TWOWAY_SUMMARY", length(fs), "cells\n")' $TWD || die "two-way summary failed"
  [ -n "$TWFAIL" ] && GAPS="$GAPS twoway:$TWFAIL"
  say "4 ${TWF}_2way done ($TWD; summary $MV/summary/$(basename $TWD)_named.csv)"
fi
## ---- 5. staying-out cells (PI 2026-12-23; tiers PI 2026-12-24): stage 1 with "no attack" as the reference (R/s1_stayout.R) on the lead1n frame.
##   main tier      every measure x window x sample: tie each, unit weights, 25% sampling, full controls
##   decision tier  named measures: tie (each lowest strongest weakest central isolated + MV_TIE_SEEDS rand draws) x weight (1n, unit)
##   one-at-a-time  named measures: drop dispute 31; no dyadic controls; 10% and 50% sampling
##   The no-war sample is drawn before any option (seed 123), with the per-event onset dump's state-years out of the pool (--exclude_dump).
##   The dyad-year file is built first (R/s1_dyads.R). Summary (this run's cells only): $MV/summary/stayout_all.csv
if has 5; then
  SOD=$MV/stayout; mkdir -p $SOD; PAR5="${MV_SO_PAR:-12}"; SOFAIL=""; VIS=$SOD/visited_$(date +%Y%m%d_%H%M%S).txt; : > $VIS
  DYF=$SOD/DY.rds; PSV=$(Rscript -e 'cat(as.character(packageVersion("peacesciencer")))') || die "step 5: peacesciencer not available"
  DST="$(h R/s1_dyads.R) $PSV"
  if ! { [ -s $DYF ] && fresh $DYF "$DST"; }; then runR "directed dyad-years|eligible|S1_DYADS_DONE|Error" R/s1_dyads.R --out=$DYF.tmp.rds || die "dyad-year build failed"; mv $DYF.tmp.rds $DYF; stamp $DYF "$DST"; fi
  ## configurations: "tier|tie|weight|drop|controls|rate|gaps"
  SO_MAIN="main|each|unit|none|full|0.25|raw"
  SO_NAMED=""; for t_ in each lowest strongest weakest central isolated $(for s_ in ${MV_TIE_SEEDS:-}; do printf "rand:%s " $s_; done); do
    for w_ in 1n unit; do [ "$t_|$w_" = "each|unit" ] || SO_NAMED="$SO_NAMED decision|$t_|$w_|none|full|0.25|raw"; done; done
  SO_NAMED="$SO_NAMED decision|each|seq|none|full|0.25|raw"   # PI 2026-12-24: sequential entry weight (A_leadseq frame)
  SO_NAMED="$SO_NAMED one-at-a-time|each|unit|31|full|0.25|raw one-at-a-time|each|unit|none|none|0.25|raw one-at-a-time|each|unit|none|full|0.1|raw one-at-a-time|each|unit|none|full|0.5|raw"
  SO_NAMED="$SO_NAMED one-at-a-time|each|unit|none|full|0.25|capped"   # PI 2026-12-24: extreme gaps capped at the 1st / 99th percentiles
  so_cell() { local W=$1 SM=$2 PF=$3 SP=$4 CF=$5; local tier t_ w_ d_ c_ r_ g_; IFS='|' read -r tier t_ w_ d_ c_ r_ g_ <<< "$CF"
    local DP; DP=$(model_dump A_lead1n $W $SM); [ "$w_" = seq ] && DP=$(model_dump A_leadseq $W $SM); local BD=$S2/builds/w${W}_${SM} EX; EX=$(base_dump $W $SM)
    local TAG; TAG=$(printf "%s" "$SP" | shasum -a 256 | cut -c1-12)
    local CN="t-${t_/:/}_w-${w_}_d-${d_}_c-${c_}_r${r_}_g-${g_}"; local OD=$SOD/w${W}_${SM}/$CN/$(basename $PF .rds)/$TAG
    local A="--tie=${t_%%:*} --costart_weight=${w_/seq/1n} --controls=$c_ --none_rate=$r_ --gaps=$g_ --seed=123"
    [[ $t_ == rand:* ]] && A="$A --tie_seed=${t_#rand:}"; [ "$d_" = none ] || A="$A --drop_disp=$d_"
    local S="$(h R/s1_stayout.R) $(for f in R/lib/s2.R R/lib/s2_fit.R R/lib/sry.R R/lib/s2_cell.R; do h $f; done) $(h $DP) $(h $EX) $(h $PF) $(h $DYF) $BH $SP $A"
    printf "%s\t%s\n" "$OD" "$tier" >> $VIS
    if [ -e $OD.ok ] && fresh $OD/s1_stayout_f45.csv "$S"; then return 0; fi
    rm -f $OD.ok $OD.err; mkdir -p $OD; printf "%s\n" "$SP" > $OD/spec.txt
    R_DATATABLE_NUM_THREADS=1 Rscript R/s1_stayout.R --dump=$DP --positions=$PF --spec="$SP" --build=$BD --dyads=$DYF --exclude_dump=$EX --out=$OD $A > $OD/run.log 2>&1 || { tail -5 $OD/run.log > $OD.err; return 1; }
    stamp $OD/s1_stayout_f45.csv "$S"; touch $OD.ok; }
  for W in $MVW; do for SM in fmid mid; do
    DP=$(model_dump A_lead1n $W $SM); [ -s $DP ] || die "step 5: missing lead1n dump $DP (step 1 with an A_lead1n model)"
    [ -s $(model_dump A_leadseq $W $SM) ] || die "step 5: missing leadseq dump $(model_dump A_leadseq $W $SM) (step 1 builds it with any A_lead1n model)"
    EX=$(base_dump $W $SM); [ -s $EX ] || die "step 5: missing onset dump $EX"
    BD=$S2/builds/w${W}_${SM}; [ -s $BD/s2_meta.rds ] || die "step 5: missing build $BD"
    BH="$(for f in $BD/*.rds; do h $f; done | tr '\n' ' ')"   # audit F15: every build file (bash 3.2: no associative arrays)
    for PF in $(echo $ALLPOS | tr "," " "); do
      SPL=$(Rscript -e 'cat(colnames(readRDS(commandArgs(TRUE)[1])$R), sep = "\n")' $PF) || die "step 5: cannot list measures in $PF"
      [ -n "$SPL" ] || die "step 5: no measures in $PF"
      while IFS= read -r SP; do
        CFS="$SO_MAIN"; [[ ";$NAMED;" == *";$SP;"* ]] && CFS="$CFS $SO_NAMED"
        for CF in $CFS; do
          while [ "$(jobs -rp | wc -l | tr -d ' ')" -ge "$PAR5" ]; do sleep 2; done
          ( so_cell $W $SM $PF "$SP" "$CF" ) &
        done
      done <<< "$SPL"
    done
  done; done; wait
  ## GPT G-043: `wait` does not report a child's failure, so every visited cell must carry a current .ok (a killed worker leaves none)
  NF=0; while IFS=$'\t' read -r od tier; do [ -e $od.ok ] || NF=$((NF + 1)); done < $VIS
  [ "$NF" -gt 0 ] && { say "WARNING: $NF visited staying-out cells have no .ok (failed or killed; .err files where written; listed in $VIS; rerun to retry)"; SOFAIL=" stayout:$NF"; }
  runR "STAYOUT_SUMMARY|Error" -e 'library(data.table); a <- commandArgs(TRUE); d <- a[1]; v <- fread(a[2], header = FALSE, col.names = c("od", "tier"), sep = "\t")
    v <- unique(v)[file.exists(paste0(od, ".ok"))]
    X <- rbindlist(lapply(seq_len(nrow(v)), function(i) { od <- v$od[i]; p <- strsplit(sub(paste0("^", d, "/"), "", od), "/")[[1]]
      m <- regmatches(p[1], regexec("^w([0-9]+)_(fmid|mid)$", p[1]))[[1]]
      cbind(fread(file.path(od, "s1_stayout_f45.csv")), tier = v$tier[i], config = p[2], window = as.integer(m[2]), sample = m[3], positions = p[3],
            spec_id = readLines(file.path(od, "spec.txt"))) }), fill = TRUE)
    fwrite(X, file.path(d, "..", "summary", "stayout_all.csv")); cat("STAYOUT_SUMMARY", nrow(v), "cells\n")' $SOD $VIS || die "staying-out summary failed"
  GAPS="$GAPS$SOFAIL"
  say "5 staying-out cells done ($SOD; summary $MV/summary/stayout_all.csv)"
fi
## step 3 runs last so that it reads every step's cells (PI 2026-12-23)
## ---- 3. directional-consistency summary ----
if has 3; then
  ST="complete"; [ -n "$GAPS" ] && ST="incomplete"   # GPT G-028: a summary of a sweep with gaps is marked provisional
  ## GPT G-044: the surface block reads only the lead1n sweep folders that the current MV_MODELS / MV_TIE_SEEDS / MV_WINDOWS imply
  MAN=$MV/summary/lead1n_manifest.txt; : > $MAN
  for M in $MODELS; do [[ $M == A_lead1n* || $M == A_leadseq ]] || continue; for CF in $(lead1n_cfgs $M); do OM=$(lead1n_outm $M "$CF")
    for W in $MVW; do for SM in fmid mid; do printf "%s\t%s\t%s\n" "$OM" "$W" "$SM" >> $MAN; done; done; done; done
  runR "CONSISTENCY_DONE|consistent|INCOMPLETE|MANIFEST|Error" R/consistency.R --lead1n_manifest=$MAN --status=$ST --sweep_root=$MV/sweep --directions=docs/consistency_directions.md --main_spec="$MAIN_SPEC" \
    --hyper_spec='Graw_hyper_book|igo+def+off+dca+pta|pr' --stayout=$MV/summary/stayout_all.csv --out=$MV/summary || die "consistency summary failed"
  say "3 consistency summary done"
fi
[ -z "$GAPS" ] && say "MULTIVERSE_DONE" || { say "MULTIVERSE_DONE_WITH_GAPS:$GAPS (rerun the same command to retry)"; exit 3; }
