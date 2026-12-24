#!/usr/bin/env bash
## run_paper.sh -- the paper pipeline on the main measure (PI 2026-11-24): networks, main table, Table 1 and figures, the network-measure grid
## (236 measures x fatal MIDs and all MIDs), bootstrapped grid cells, grid summaries and the AME data bundle. Run after run_all.sh (TYPES=init)
## has finished in the same output folder (it supplies layers_dy.rds, the stage-1 dumps and a positions key).
## Steps (each resumable; a finished step is skipped on rerun):
##   1. networks: book PTA/DCA layers; MAIN measure (unweighted book measure, BOOKraw); weighted book measure (BOOKc12, appendix);
##      grid layers and grid positions (236 measures, R/lib/grid.R)
##   2. stage-2 builds, every window x {fmid, mid}, on the main measure, each accepted against its stage-1 init dump (in $OUT/paper/builds,
##      separate from run_stage2.sh builds so the two runners never overwrite each other; audit 2026-11-24)
##   3. main table: two-stage bootstrap of the main cell (B_MAIN draws), fmid and mid at the main window; stage 1 / stage 2 / joint table (appendix) and
##      the five-model ladder of joint models (main text, PI 2026-12-11; L1-L4 refitted on the same B_MAIN draws);
##      marginal-effect plots with 95% bootstrap bands (B_CELL draws, fmid = main text, mid = appendix); missing-data robustness (main_table_robust_*, and a
##      --newstate_t=1 build + bootstrapped cell: year t where t - 1 does not exist)
##   4. Table 1 and draft figures (main measure, main window)
##   5. grid sweep: 236 measures x main window x {fmid, mid} (joint two-stage FE point fits)
##   6. bootstrapped grid cells (R/grid_pick_boot_cells.R; B_CELL; the main-window main cells come from step 3)
##   7. grid summaries (distributions, decision regressions, specification curves)
##   8. permutation tests of the headline results (coalition relational gaps, ties to the attacker, theta); AME dropped 2026-11-24
## Usage: OUT=output_init ./run_paper.sh            (optional: P_STEPS="1 2 3 4 5 6 7", B_MAIN=2000, B_CELL=500)
set -euo pipefail
cd "$(dirname "$0")"; source config.sh
O="${OUT:-output_init}"; [[ "$O" != *" "* ]] || { echo "STOP: OUT must not contain spaces (paths are unquoted in this runner)"; exit 1; }; S2=$O/stage2; PP=$O/paper; mkdir -p $S2/{edges,logs} $PP/{builds,main_table,marginal_effects,table1,sweep,boot,summary,ame}
STEPS="${P_STEPS:-1 2 3 4 5 6 7 8 9 10}"; B_MAIN="${B_MAIN:-2000}"; B_CELL="${B_CELL:-500}"; N_PERM="${N_PERM:-1000}"   # step 8 = permutation tests (AME dropped 2026-11-24)
LOG=$PP/run_$(date +%Y%m%d_%H%M%S).log
say() { echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }
die() { say "STOP: $*"; exit 1; }
runR() { local PAT=$1; shift; local T; T=$(mktemp); local rc=0; Rscript "$@" > "$T" 2>&1 || rc=$?; cat "$T" >> "$LOG"; grep -E "$PAT" "$T" | cut -c1-250 || true; rm -f "$T"; return $rc; }
has() { [[ " $STEPS " == *" $1 "* ]]; }
h() { shasum -a 256 "$1" | cut -c1-16; }
fresh() { [ -s "$1.stamp" ] && [ "$(cat "$1.stamp")" = "$2" ]; }
stamp() { echo "$2" > "$1.stamp.tmp" && mv "$1.stamp.tmp" "$1.stamp"; }
wtag() { [ "$1" -gt 0 ] && echo "_w${1}d" || echo ""; }
GAPS=""; gap() { local rc=$1 NM=$2; [ $rc -eq 0 ] && return 0; [ $rc -eq 3 ] && { say "WARNING: $NM finished with ERROR cells (rerun to retry)"; GAPS="$GAPS $NM"; return 0; }; die "$NM failed (exit $rc)"; }
[ -e $O/.created_by_run_all ] || die "$O is not a run_all.sh output folder"
## Dec 24 2026: the pattern matches a running "bash run_all.sh" (or a stage-1 fit), not a "bash -c ... run_all.sh && ..." chain that launched this
## script (the old pattern matched that chain and stopped the output_full run after stage 1 on Dec 23)
[ "${S2_FORCE:-0}" = "1" ] || ! pgrep -f "^(/bin/|/usr/bin/|/opt/homebrew/bin/)?(ba|z)?sh ([^ -][^ ]*/)?run_all\.sh|R/07_fit_sweep\.R" > /dev/null || die "run_all.sh looks still running (S2_FORCE=1 overrides)"
[ -s $O/layers_dy.rds ] || die "missing $O/layers_dy.rds"
[ -e data_entry ] || die "data_entry link missing (made by run_all.sh)"
[ -s $NETDATA/dca_dyad.csv ] || die "missing $NETDATA/dca_dyad.csv"
POSD=$O/positions; KEYF=$POSD/positions_core_W2contig_ptaall.rds; [ -s $KEYF ] || die "missing positions key $KEYF (from run_all.sh)"
MAINF=$POSD/positions_core_${MAIN_SPEC%%|*}.rds
GMAIN='Graw_count_book|igo+def+off+dca+pta|pr'   # the grid's copy of the main measure (equal to MAIN_SPEC, checked by R/grid_build.R)
## PI 2026-12-21: MAIN stage-1 frame. lead1 = one decision per dispute (the dispute's earliest COW originator; window-promoted co-originators are
## stage-2 entries only), made from the per-event dumps by R/06_make_variants.R --variant=lead1 into $O/dumps_lead1 under the SAME file names, so
## every paper step (main table, bootstrap, marginal effects, Table 1, sweep, permutation, figures) reads the main frame unchanged.
## MAIN_FRAME=event keeps the per-event frame (F1). Stage-2 builds (step 2) always use the per-event dumps (they do not depend on the frame).
## PI 2026-12-23: the MAIN frame is lead1n (main tie rule): as lead1, but when several COW originators start the war together each is its own
## decision weighted 1/n; lead1 (ties broken by lowest ccode) stays available as MAIN_FRAME=lead1. Other tie rules: s1_tie_rule() in R/lib/s2_cell.R (--tie).
MAIN_FRAME="${MAIN_FRAME:-lead1n}"; [[ "$MAIN_FRAME" == lead1n || "$MAIN_FRAME" == lead1 || "$MAIN_FRAME" == event ]] || die "MAIN_FRAME must be lead1n, lead1 or event"
if [ "$MAIN_FRAME" != event ]; then
  DUMPS=$O/dumps_$MAIN_FRAME; mkdir -p $DUMPS
  ## the lead1 dumps are built only when a step that reads stage-1 dumps runs (3-10): run_all.sh calls step 1 alone before the dumps exist
  NEED_D=0; for s_ in $STEPS; do [ "$s_" -ge 3 ] && NEED_D=1; done
  if [ $NEED_D = 1 ]; then for W in $WINDOWS; do for SM in fmid mid; do
    SRC=$O/dumps/long_init_bon$(wtag $W)_relyear_${SM}.rds; F=$DUMPS/long_init_bon$(wtag $W)_relyear_${SM}.rds; [ -s $SRC ] || die "missing stage-1 dump $SRC"
    S="$(h R/06_make_variants.R) $(h $SRC) $MAIN_FRAME"; { [ -s $F ] && fresh $F "$S"; } && continue
    runR "lead1n\?:|wrote|Error" R/06_make_variants.R $SRC $F --variant=$MAIN_FRAME || die "$MAIN_FRAME frame w$W $SM failed"; stamp $F "$S"
  done; done; fi
else DUMPS=$O/dumps; fi
say "paper run | commit $(git rev-parse --short HEAD) | out $PP | main $MAIN_SPEC | cores $CORES | windows $WINDOWS | main window $WINDOW_MAIN | steps $STEPS | B $B_MAIN/$B_CELL | stage-1 frame $MAIN_FRAME ($DUMPS)"

## ---- 1. networks ----
if has 1; then
  BL=$S2/edges/book_layers.rds
  S="$(h R/book_layers.R) $(h $O/layers_dy.rds) $(h data_book/desta_list_of_treaties_02_02.txt) $(h data_book/desta23_dyadic_withdrawal.csv) $(h $NETDATA/dca_dyad.csv)"
  { [ -s $BL ] && fresh $BL "$S"; } || { runR "BOOK_LAYERS_DONE|linked|DCA|Error" R/book_layers.R $O/layers_dy.rds data_book/desta_list_of_treaties_02_02.txt data_book/desta23_dyadic_withdrawal.csv $NETDATA/dca_dyad.csv $BL || die "book layers failed"; stamp $BL "$S"; }
  BRP=$POSD/positions_core_BOOKraw_ptadesta.rds; BRE=$S2/edges/edges_book_raw.rds; S="$(h R/book_measure_raw.R) $(h $O/layers_dy.rds) $(h $KEYF) $(h $BL)"
  { [ -s $BRP ] && [ -s $BRE ] && fresh $BRP "$S"; } || { runR "BOOK_RAW_DONE|pooled|Error" R/book_measure_raw.R $O/layers_dy.rds $BL $KEYF $BRP $BRE || die "main measure failed"; stamp $BRP "$S"; }
  BKP=$POSD/positions_core_BOOKc12_ptadesta.rds; BKE=$S2/edges/edges_book_c12.rds; S="$(h R/book_measure_c12.R) $(h $O/layers_dy.rds) $(h $KEYF) $(h $BL)"
  { [ -s $BKP ] && [ -s $BKE ] && fresh $BKP "$S"; } || { runR "BOOK_MEASURE_DONE|PTA layer|Error" R/book_measure_c12.R $O/layers_dy.rds $KEYF $BKP $BKE $BL || die "weighted book measure failed"; stamp $BKP "$S"; }
  GL=$S2/edges/grid_layers.rds; S="$(h R/grid_layers.R) $(h R/lib/grid.R) $(h $O/layers_dy.rds) $(h $BL) $(for f in data_book/desta23_dyadic_withdrawal.csv data_book/desta23_dyads.csv data_book/desta23_indices.csv data_book/cow_igo_state_year_formatv3.csv.gz data_book/desta_list_of_treaties_02_02.txt; do [ -s $f ] || die "missing $f"; h $f; done)"   # GPT P2-4: the files read, not the manifest
  { [ -s $GL ] && fresh $GL "$S"; } || { runR "GRID_LAYERS_DONE|IGO count|PTA depth|Error" R/grid_layers.R $O/layers_dy.rds $BL data_book $GL --cores=$CORES || die "grid layers failed"; stamp $GL "$S"; }
  GS=$POSD/grid_specs.csv; S="$(h R/grid_build.R) $(h R/lib/grid.R) $(h $GL) $(h $KEYF) $(h $BRP) $(h $BKP)"
  { [ -s $GS ] && fresh $GS "$S"; } || { runR "GRID_BUILD_DONE|specs in|vs BOOKraw|vs BOOKc12|constant|Error" R/grid_build.R $GL $KEYF $BRP $POSD --cores=$CORES --c12=$BKP || die "grid positions failed"; stamp $GS "$S"; }
  rm -f $POSD/positions_core_BOOKc12_ptaany.rds
  say "1 networks done"
fi
[ -s $MAINF ] || die "missing $MAINF (step 1)"
GRIDPOS=""; if has 5 || has 6; then for B in raw dca1 ally sryc12 srydist syc12 sydist; do F=$POSD/positions_core_G$B.rds; [ -s $F ] || die "missing grid positions $F (step 1)"; GRIDPOS="$GRIDPOS${GRIDPOS:+,}$F"; done   # exactly the 7 blocks (audit 2026-11-24)
  [ "$(($(wc -l < $POSD/grid_specs.csv) - 1))" -eq 236 ] || die "grid_specs.csv does not list 236 measures"; fi

## ---- 2. builds ----
if has 2; then
  for W in $WINDOWS; do for SM in fmid mid; do
    BD=$PP/builds/w${W}_${SM}; DP=$O/dumps/long_init_bon$(wtag $W)_relyear_${SM}.rds; [ -s $DP ] || die "missing stage-1 dump $DP"
    BST="$(h R/s2_01_build_riskset.R) $(h R/lib/s2.R) $(h R/lib/s2_cell.R) $(h R/lib/sry.R) $(h $S2/edges/edges_book_raw.rds) $(h $DP) $(h $MAINF) $(h $O/layers_dy.rds) $(h data_entry/manifest.csv) $MAIN_SPEC $W $SM"
    [ -s $BD/s2_meta.rds ] && grep -q "written (release build)" $BD/s2_build.log 2>/dev/null && fresh $BD/.build "$BST" && continue
    rm -rf $BD; FD=$([ $SM = fmid ] && echo stage1 || echo mid)
    runR "acceptance|FAILED|written|Error" R/s2_01_build_riskset.R --data_entry=data_entry --layers=$O/layers_dy.rds --positions=$MAINF --poscol="$MAIN_SPEC" \
      --out=$BD --window=$W --fatal_def=$FD --dump_bcjs=$DP --edges_dir=$S2/edges || die "build w$W $SM failed"
    stamp $BD/.build "$BST"
  done; done
  say "2 builds done"
fi

## ---- 3. main table (main measure, main window, fmid and mid) ----
if has 3; then
  MC=$PP/main_table/cells.csv
  printf 'file,spec_id,window,sample,rule,n_boot,cell_id\n%s,%s,%s,fmid,main,%s,m_fmid\n%s,%s,%s,mid,main,%s,m_mid\n' "$(basename $MAINF)" "$MAIN_SPEC" $WINDOW_MAIN $B_MAIN "$(basename $MAINF)" "$MAIN_SPEC" $WINDOW_MAIN $B_MAIN > $MC
  runR "draws ok|census|INVALID|SKIPPED|S2_BOOT_DONE|S2_BOOT_GAPS|Error" R/s2_07_boot_cells.R --cells=$MC --posdir=$POSD --builds_root=$PP/builds --dumps_dir=$DUMPS \
    --edges_dir=$S2/edges --out=$PP/main_table/boot --cores=$CORES && rc=0 || rc=$?; gap $rc main_boot
  for SM in fmid mid; do   # (2026-11-26) skipped when its outputs are stamped with the same code, cell summary, build and inputs
    DPM=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds; BDM=$PP/builds/w${WINDOW_MAIN}_${SM}
    MTS="$(h R/main_table.R) $(h R/lib/s2.R) $(h R/lib/s2_fit.R) $(h R/lib/s2_cell.R) $(h R/lib/sry.R) $(h $PP/main_table/boot/m_$SM/summary.csv) $(h $BDM/s2_meta.rds) $(h $BDM/s2_oneshot_w${WINDOW_MAIN}.rds) $(h $DPM) $(h $MAINF) $(h $S2/edges/edges_book_raw.rds) $B_CELL"
    if [ -s $PP/main_table/$SM/main_table_wide.csv ] && fresh $PP/main_table/$SM/main_table_wide.csv "$MTS"; then say "main table $SM up to date (skipped)"; continue; fi
    runR "MAIN_TABLE_DONE|Error" R/main_table.R --build=$BDM --dump=$DPM --positions=$MAINF \
      --spec="$MAIN_SPEC" --edges_dir=$S2/edges --cell_dir=$PP/main_table/boot/m_$SM --out=$PP/main_table/$SM --cores=$CORES || die "main table $SM failed"
    stamp $PP/main_table/$SM/main_table_wide.csv "$MTS"
  done
  ## marginal effects: fatal MIDs (main text, $PP/marginal_effects) and all MIDs (appendix, $PP/marginal_effects_mid; PI 2026-12-11)
  for SM in fmid mid; do MEO=$PP/marginal_effects$([ $SM = mid ] && echo _mid || echo "")
    runR "MARGINAL_EFFECTS_DONE|bootstrap:|Error" R/marginal_effects.R --build=$PP/builds/w${WINDOW_MAIN}_${SM} --dump=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds \
      --positions=$MAINF --spec="$MAIN_SPEC" --edges_dir=$S2/edges --n_boot=$B_CELL --out=$MEO --cores=$CORES || die "marginal effects $SM failed"
  done
  ## missing-data robustness (PI 2026-11-24): year t when t - 1 does not exist (new states), stage 2 only (stage 1 comes from the run_all dumps);
  ## a --newstate_t=1 build at the main window (fmid) and one bootstrapped cell (B_CELL), Bayesian bootstrap with seed 123. Its dispute list adds
  ## the recovered disputes, so its draws are NOT draw-for-draw identical to the main cell's (re-audit P2)
  ## G-032: the risk-set builder takes the per-event dump ($O/dumps), as step 2 does; the bootstrap cell below still reads $DUMPS (main frame)
  NSB=$PP/robust_newstate/builds/w${WINDOW_MAIN}_fmid; DPN=$O/dumps/long_init_bon$(wtag $WINDOW_MAIN)_relyear_fmid.rds
  NST="$(h R/s2_01_build_riskset.R) $(h R/lib/s2.R) $(h R/lib/s2_cell.R) $(h R/lib/sry.R) $(h $S2/edges/edges_book_raw.rds) $(h $DPN) $(h $MAINF) $(h $O/layers_dy.rds) $(h data_entry/manifest.csv) $MAIN_SPEC $WINDOW_MAIN newstate_t"
  if ! { [ -s $NSB/s2_meta.rds ] && fresh $NSB/.build "$NST"; }; then rm -rf $NSB
    runR "acceptance|FAILED|written|newstate_t|Error" R/s2_01_build_riskset.R --data_entry=data_entry --layers=$O/layers_dy.rds --positions=$MAINF --poscol="$MAIN_SPEC" \
      --out=$NSB --window=$WINDOW_MAIN --fatal_def=stage1 --dump_bcjs=$DPN --edges_dir=$S2/edges --newstate_t=1 || die "newstate build failed"; stamp $NSB/.build "$NST"; fi
  NC=$PP/robust_newstate/cells.csv
  printf 'file,spec_id,window,sample,rule,n_boot,cell_id\n%s,%s,%s,fmid,newstate_t,%s,ns_fmid\n' "$(basename $MAINF)" "$MAIN_SPEC" $WINDOW_MAIN $B_CELL > $NC
  runR "draws ok|census|INVALID|SKIPPED|S2_BOOT_DONE|S2_BOOT_GAPS|Error" R/s2_07_boot_cells.R --cells=$NC --posdir=$POSD --builds_root=$PP/robust_newstate/builds --dumps_dir=$DUMPS \
    --edges_dir=$S2/edges --out=$PP/robust_newstate/boot --cores=$CORES && rc=0 || rc=$?; gap $rc newstate_boot
  say "3 main table, marginal effects and missing-data robustness done"
fi

## ---- 4. Table 1 and figures ----
if has 4; then
  rm -f "$PP"/table1/*.png "$PP"/table1/*.pdf "$PP"/table1/*.csv   # no stale figures from an earlier design (audit 2026-11-24)
  runR "TABLE1_FIGURES_DONE|Error" R/table1_figures.R --positions=$MAINF --spec="$MAIN_SPEC" --edges_dir=$S2/edges \
    --build_fmid=$PP/builds/w${WINDOW_MAIN}_fmid --dump_fmid=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_fmid.rds \
    --build_mid=$PP/builds/w${WINDOW_MAIN}_mid --dump_mid=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_mid.rds --out=$PP/table1 || die "Table 1 failed"
  say "4 Table 1 and figures done"
fi

## ---- 5. grid sweep ----
if has 5; then
  for SM in fmid mid; do
    runR "chunk|measures|census|S2_SWEEP_DONE|S2_SWEEP_GAPS|Error" R/s2_05_sweep.R --build=$PP/builds/w${WINDOW_MAIN}_${SM} --dump=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds \
      --edges_dir=$S2/edges --out=$PP/sweep/w${WINDOW_MAIN}_${SM} --positions=$GRIDPOS --cores=$CORES && rc=0 || rc=$?; gap $rc sweep_$SM
  done
  say "5 grid sweep done"
fi

## ---- 6. bootstrapped grid cells ----
if has 6; then
  CST="$(h R/grid_pick_boot_cells.R) $(h $POSD/grid_specs.csv) $MAIN_SPEC $WINDOW_MAIN $WINDOWS $B_CELL"   # regenerate the list when its inputs change (audit 2026-11-24)
  ## (2026-11-26) the cell list lives OUTSIDE the boot folder ($PP/boot_cells.csv): s2_07 refuses a folder that holds files but no fingerprint, so a
  ## list written inside a fresh boot folder made every first run stop. A boot folder without fingerprint.tsv holding anything but its log
  ## (an older run, or an old cell list) is moved aside, never reused.
  if [ -d "$PP/boot" ] && [ ! -f "$PP/boot/fingerprint.tsv" ] && [ -n "$(find "$PP/boot" -mindepth 1 -maxdepth 1 ! -name s2_boot.log -print -quit)" ]; then
    LEG="$PP/boot_legacy_$(date +%Y%m%d_%H%M%S)"; mv "$PP/boot" "$LEG"; say "moved a grid boot folder without provenance to $LEG (not reused)"; fi
  GC=$PP/boot_cells.csv
  { [ -s $GC ] && fresh $GC "$CST"; } || { runR "wrote|Error" R/grid_pick_boot_cells.R --posdir=$POSD --main_spec="$MAIN_SPEC" --main_window=$WINDOW_MAIN --windows="$WINDOWS" \
    --b_main=$B_MAIN --b_cell=$B_CELL --out=$GC || die "cell list failed"; stamp $GC "$CST"; }
  runR "draws ok|census|INVALID|SKIPPED|S2_BOOT_DONE|S2_BOOT_GAPS|Error" R/s2_07_boot_cells.R --cells=$GC --posdir=$POSD --builds_root=$PP/builds --dumps_dir=$DUMPS \
    --edges_dir=$S2/edges --out=$PP/boot --cores=$CORES && rc=0 || rc=$?; gap $rc grid_boot
  say "6 bootstrapped grid cells done"
fi

## ---- 7. grid summaries ----
if has 7; then
  runR "GRID_SUMMARY_DONE|Error" R/grid_summary.R --sweeps=$PP/sweep/w${WINDOW_MAIN}_fmid,$PP/sweep/w${WINDOW_MAIN}_mid --main_spec="$GMAIN" --out=$PP/summary || die "grid summary failed"
  say "7 grid summaries done"
fi

## ---- 8. permutation tests (PI 2026-11-27): main measure, main window; fmid all four tests, mid the stage-2 tests (ties, theta) ----
if has 8; then
  for SM in fmid mid; do
    TS_=$([ $SM = fmid ] && echo 1,2,3,4,5 || echo 2,3,4)   # test 5 = coalition-label permutation (PI 2026-12-21)
    PST="$(h R/permutation.R) $(h R/lib/s2.R) $(h R/lib/s2_fit.R) $(h R/lib/s2_cell.R) $(h R/lib/sry.R) $(h $PP/builds/w${WINDOW_MAIN}_${SM}/s2_meta.rds) $(h $DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds) $(h $MAINF) $(h $S2/edges/edges_book_raw.rds) $N_PERM $TS_"
    if [ -s $PP/permutation/$SM/permutation_results.csv ] && fresh $PP/permutation/$SM/permutation_results.csv "$PST"; then say "permutation $SM up to date (skipped)"; continue; fi
    runR "observed|permutations usable|reusing|PERMUTATION_DONE|Error" R/permutation.R --build=$PP/builds/w${WINDOW_MAIN}_${SM} --dump=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds \
      --positions=$MAINF --spec="$MAIN_SPEC" --edges_dir=$S2/edges --out=$PP/permutation/$SM --n_perm=$N_PERM --cores=$CORES --tests=$TS_ || die "permutation $SM failed"
    stamp $PP/permutation/$SM/permutation_results.csv "$PST"
  done
  say "8 permutation tests done"
fi
## ---- 9. manuscript tables and figures (PI 2026-12-11): summary statistics, joining by ties, paper figures, LaTeX tables (into $PP/tex, $PP/figures) ----
if has 9; then
  SM=fmid; MB=$PP/builds/w${WINDOW_MAIN}_${SM}; MD=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds; mkdir -p $PP/tex $PP/figures
  runR "TABLE_SUMMARY_DONE|Error" R/table_summary.R --build=$MB --dump=$MD --positions=$MAINF --spec="$MAIN_SPEC" --edges_dir=$S2/edges --out=$PP/tex || die "summary statistics failed"
  for SMT in fmid mid; do MEO=$PP/marginal_effects$([ $SMT = mid ] && echo _mid || echo "")   # ties figure, fatal (main text) and all MIDs (appendix); resumes from saved blocks
    runR "point fit|block|usable|FIG_TIES_DONE|Error" R/fig_ties.R --build=$PP/builds/w${WINDOW_MAIN}_${SMT} --dump=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SMT}.rds \
      --positions=$MAINF --spec="$MAIN_SPEC" --edges_dir=$S2/edges --out=$MEO --n_boot=$B_CELL --cores=$CORES || die "ties figure $SMT failed"
  done
  runR "wrote|skipped|PAPER_FIGURES_DONE|Error" R/paper_figures.R --paper=$PP || die "paper figures failed"
  runR "wrote|TABLES_TEX_DONE|mismatch|Error" R/tables_tex.R --paper=$PP || die "LaTeX tables failed"
  say "9 manuscript tables and figures done ($PP/tex, $PP/figures)"
fi
## ---- 10. MAIN two-stage model (PI 2026-12-21): lead1 stage 1 (between targets) + theta + MONTHLY stage 2 with live sides, dispute Bayesian
## bootstrap (B_MAIN draws) of both stages; fmid = main text, mid = appendix. Needs MAIN_FRAME=lead1 (R/s2_monthly_main.R checks the frame).
## PI 2026-12-23: TWOWAY=1 (default) adds the two-way anticipation loop (TW:* quantities; R/lib/s2_cf.R), iterated in the point fit and in every
## bootstrap draw; the one-way quantities are kept beside it. Needs $O/layers_dy.rds (run_all.sh) and peacesciencer.
TWOWAY="${TWOWAY:-1}"; [[ "$TWOWAY" == 0 || "$TWOWAY" == 1 ]] || die "TWOWAY must be 0 or 1"
## memory (cloud test Dec 23): one two-way process peaks at ~7.9 GB and each bootstrap worker adds several GB (2 workers on 15 GB were
## killed). Step 10 therefore uses CORES_MAIN workers, default min(CORES, 10) with TWOWAY=1 (~10 x 8 GB worst case on a 128 GB Mac).
CORES_MAIN="${CORES_MAIN:-$([ "$TWOWAY" = 1 ] && [ "$CORES" -gt 10 ] && echo 10 || echo $CORES)}"
if has 10; then
  [ "$TWOWAY" = 0 ] || [ -s $O/layers_dy.rds ] || die "step 10 (two-way): missing $O/layers_dy.rds (run_all.sh)"
  [ "$MAIN_FRAME" = lead1n ] || [ "$MAIN_FRAME" = lead1 ] || die "step 10 needs MAIN_FRAME=lead1n or lead1"
  for SM in fmid mid; do
    BDM=$PP/builds/w${WINDOW_MAIN}_${SM}; DPM=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds; OM=$PP/monthly_main/$SM
    [ -s $BDM/s2_meta.rds ] && [ -s $DPM ] || die "step 10: missing build $BDM or dump $DPM"
    MMS="$(h R/s2_monthly_main.R) $(h R/lib/s2.R) $(h R/lib/s2_fit.R) $(h R/lib/s2_cell.R) $(h R/lib/s2_pairwise.R) $(h R/lib/sry.R) $(for f in $BDM/*.rds; do h $f; done) $(for f in $S2/edges/edges_book_raw.rds $S2/edges/edges_book_c12.rds; do [ -s $f ] && h $f; done) $(h $DPM) $(h $MAINF) B$B_MAIN TW$TWOWAY $(if [ "$TWOWAY" = 1 ]; then echo "$(h R/lib/s2_cf.R) $(h $O/layers_dy.rds)"; fi)"   # G-035: every build file and the BOOK edge files; two-way inputs
    if [ -s $OM/monthly_main_table.csv ] && fresh $OM/monthly_main_table.csv "$MMS"; then say "monthly main $SM up to date (skipped)"; continue; fi
    runR "point:|monthly rows|monthly ties|bootstrap:|two-way|MONTHLY_MAIN_DONE|Error" R/s2_monthly_main.R --build=$BDM --dump=$DPM --positions=$MAINF --spec="$MAIN_SPEC" \
      --edges_dir=$S2/edges --out=$OM --B=$B_MAIN --cores=$CORES_MAIN --twoway=$TWOWAY --layers=$O/layers_dy.rds || die "monthly main $SM failed"
    stamp $OM/monthly_main_table.csv "$MMS"
  done
  ## PI 2026-12-24: pairwise attack-surface figure and table (R/fig_pairwise.R) from each sample's pairwise_tests.csv / pairwise_maps.csv
  for SM in fmid mid; do OM=$PP/monthly_main/$SM
    runR "FIG_PAIRWISE_DONE|Error" R/fig_pairwise.R --in=$OM --out=$OM || die "pairwise figure $SM failed"; done
  say "10 main two-stage model (monthly stage 2, two-way $TWOWAY) done ($PP/monthly_main)"
  ## PI 2026-12-24: staying-out model (R/s1_stayout.R) on the main frame and measure. Main: unit weights with the dispute x state bootstrap
  ## (B_SO draws, default 1000, seed 123); beside it the 1/n point fit. The no-war sample excludes the per-event onset dump's state-years.
  if [ "$MAIN_FRAME" = lead1n ]; then
    ## PI 2026-12-24: no staying-out bootstrap by default (three-way SEs are the main inference); B_SO=1000 runs it (GPT G-046: this comment
    ## had swallowed the DYF assignment)
    B_SO="${B_SO:-0}"; DYF=$PP/stayout/DY.rds; mkdir -p $PP/stayout
    DST="$(h R/s1_dyads.R) $(Rscript -e 'cat(as.character(packageVersion("peacesciencer")))')" || die "step 10: peacesciencer not available"
    if ! { [ -s $DYF ] && fresh $DYF "$DST"; }; then runR "directed dyad-years|eligible|S1_DYADS_DONE|Error" R/s1_dyads.R --out=$DYF.tmp.rds || die "dyad-year build failed"; mv $DYF.tmp.rds $DYF; stamp $DYF "$DST"; fi
    for SM in fmid mid; do
      BDM=$PP/builds/w${WINDOW_MAIN}_${SM}; DPM=$DUMPS/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds; EXM=$O/dumps/long_init_bon$(wtag $WINDOW_MAIN)_relyear_${SM}.rds
      [ -s $EXM ] || die "step 10: missing onset dump $EXM"
      for CSW in unit 1n; do
        OS=$PP/stayout/${SM}_$CSW; NB_=$B_SO; [ $CSW = 1n ] && NB_=0; OF=$OS/s1_stayout_f45.csv; [ $NB_ -gt 0 ] && OF=$OS/s1_stayout_boot.csv
        SOS="$(h R/s1_stayout.R) $(for f in R/lib/s2.R R/lib/s2_fit.R R/lib/sry.R R/lib/s2_cell.R; do h $f; done) $(h $DPM) $(h $EXM) $(h $MAINF) $(h $DYF) $(for f in $BDM/*.rds; do h $f; done) B$NB_ $CSW"
        if [ -s $OF ] && fresh $OF "$SOS"; then say "staying-out $SM $CSW up to date (skipped)"; continue; fi
        runR "coal-bil:|bootstrap|S1_STAYOUT_DONE|Error" R/s1_stayout.R --dump=$DPM --positions=$MAINF --spec="$MAIN_SPEC" --build=$BDM --dyads=$DYF --exclude_dump=$EXM \
          --out=$OS --costart_weight=$CSW --B=$NB_ --boot_seed=123 --cores=$CORES_MAIN || die "staying-out $SM $CSW failed"
        stamp $OF "$SOS"
      done
    done
    say "10 staying-out model (unit with dispute x state bootstrap; 1/n point fit) done ($PP/stayout)"
  fi
fi
[ -z "$GAPS" ] && say "PAPER_DONE" || { say "PAPER_DONE_WITH_GAPS:$GAPS (rerun the same command to retry ERROR cells)"; exit 3; }
