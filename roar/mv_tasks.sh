#!/usr/bin/env bash
## roar/mv_tasks.sh -- builds the Roar task lists for the model multiverse (PI 2026-12-24, plan "Run the multiverse on Roar as Slurm job arrays").
## Same grid as run_multiverse.sh (both source mv_lib.sh). Run on a Roar login node from the repo root, after the setup job (roar/mv_setup.sbatch:
## variant dumps and the dyad-year file). Writes, in $MV/roar/:
##   tasks_sweep.tsv   one task per (model configuration, window, sample, positions file, chunk of MV_CHUNK measures): R/s2_05_sweep.R --cores=1
##   tasks_so.tsv      one task per (window, sample, positions file, staying-out configuration, chunk of MV_SO_CHUNK measures): R/s1_stayout.R, one call per measure
##   tasks_tw.tsv      one task per (window, sample, named measure): R/s2_monthly_main.R --twoway=1 (heavier: separate array, more memory)
## Each line: key <TAB> kind <TAB> command <TAB> fingerprint (GPT G-059). The key names the task's own output folder, so a regenerated list keeps finished tasks finished.
## Usage: OUT=output_full bash roar/mv_tasks.sh
##        mechanics check: OUT=output_full MV_DIR=output_full/multiverse_roarcheck MV_CHECK=1 bash roar/mv_tasks.sh
## Options: MV_MODELS, MV_WINDOWS (default config.sh WINDOWS), MV_CHUNK (8), MV_SO_CHUNK (8), MV_POS (restrict positions files, as run_multiverse.sh),
##          MV_SKIP_TW=1 (no two-way tasks; local dry runs without layers_dy.rds)
set -euo pipefail
cd "$(dirname "$0")/.."; source config.sh
O="${OUT:-output_init}"; S2=$O/stage2; MV="${MV_DIR:-$O/multiverse}"; RQ=$MV/roar; mkdir -p $RQ
source mv_lib.sh
CHECK="${MV_CHECK:-0}"
MODELS="${MV_MODELS:-A A_lead1 B C A_dispwt B_dispwt C_dispwt A_dropcoal B_dropcoal C_dropcoal A_leadonly A_leadentry A_leadseq A_lead1n A_lead1n_dec A_lead1n_one}"
MVW="${MV_WINDOWS:-$WINDOWS}"; CH="${MV_CHUNK:-8}"; CHS="${MV_SO_CHUNK:-8}"
die() { echo "STOP: $*" >&2; exit 1; }
[ -e $O/.created_by_run_all ] || die "$O is not a run_all.sh output folder"
POSD=$O/positions
ALLPOS=$(ls "$POSD"/positions_*.rds 2>/dev/null | grep -v positions_cmp | paste -sd, - || true)
if [ -n "${MV_POS:-}" ]; then ALLPOS=$(echo "$MV_POS" | tr "," "\n" | sed "s|^|$POSD/|" | paste -sd, -); fi
[ -n "$ALLPOS" ] || die "no positions files in $POSD"
if [ "$CHECK" = 1 ]; then   # mechanics check: the main measure only, main window and sample
  MODELS="A_lead1n A_lead1n_one"; MVW="$WINDOW_MAIN"; ALLPOS=$POSD/positions_core_BOOKraw_ptadesta.rds; NAMED="$MAIN_SPEC"; fi
RS="${RSCRIPT:-Rscript}"
## measures of a positions file, one per line
specs_of() { $RS -e 'cat(colnames(readRDS(commandArgs(TRUE)[1])$R), sep = "\n")' "$1"; }
## shell-quote one argument
q() { printf "%q" "$1"; }
## GPT G-059: content fingerprints. code_hash = every R, shell and config file the tasks run; hin = hash of an input file, or of every file in an
## input folder (cached). Each task's fingerprint (4th column) = its command + the code hash + its inputs' hashes; mv_run.sh reruns a task unless
## its status records the same fingerprint.
code_hash() { cat $(ls R/*.R R/lib/*.R mv_lib.sh config.sh roar/*.sh roar/*.R | sort) | sha256sum | cut -c1-16; }
CODEH=$(code_hash)
declare -A HC
## hashes are cached in HC; fp sets FPV (no command substitution, so the cache persists across tasks)
hin() { local f=$1; if [ -z "${HC[$f]:-}" ]; then
  if [ -d "$f" ]; then HC[$f]=$(find -L "$f" -type f | LC_ALL=C sort | xargs sha256sum | cut -c1-64 | sha256sum | cut -c1-16); else HC[$f]=$(sha256sum "$f" | cut -c1-16); fi; fi; }
fp() { local cmd=$1; shift; local x="$cmd $CODEH"; for f in "$@"; do hin "$f"; x="$x ${HC[$f]}"; done; FPV=$(printf "%s" "$x" | sha256sum | cut -c1-16); }
TS=$RQ/tasks_sweep.tsv.tmp; TO=$RQ/tasks_so.tsv.tmp; TT=$RQ/tasks_tw.tsv.tmp; : > $TS; : > $TO; : > $TT
declare -a PFS; IFS=, read -r -a PFS <<< "$ALLPOS"
## measures per positions file, listed once
SPD=$RQ/specs; mkdir -p $SPD
for PF in "${PFS[@]}"; do [ -s "$PF" ] || die "missing $PF"; specs_of "$PF" > $SPD/$(basename $PF .rds).txt; [ -s $SPD/$(basename $PF .rds).txt ] || die "no measures in $PF"; done
in_named() { [[ ";$NAMED;" == *";$1;"* ]]; }

## ---- sweep tasks (run_multiverse.sh step 2) ----
for M in $MODELS; do for W in $MVW; do for SM in fmid mid; do
  [ "$CHECK" = 1 ] && [ $SM = mid ] && continue
  BLD=$S2/builds/w${W}_${SM}; [ -s $BLD/s2_meta.rds ] || die "missing stage-2 build $BLD (run_stage2.sh step 2)"
  DES=ref; [[ $M == C* ]] && DES=C
  S2A=0; case $M in A|C|A_dropcoal|C_dropcoal|A_lead1n|A_lead1n_one) S2A=1;; esac
  ALLM=0; [[ $M != *_* || $M == A_lead1 || $M == A_lead1n ]] && ALLM=1   # A, B, C and the main stage-1 frames sweep every measure; the rest the named ones
  for CF in $(lead1n_cfgs $M); do
    OUTM=$(lead1n_outm $M "$CF"); [ "$OUTM" != BAD_CONFIG ] || die "bad lead1n configuration $CF"
    [ "$CHECK" = 1 ] && [ $M = A_lead1n_one ] && [[ $OUTM != *o-drop31 && $OUTM != *o-gapscapped ]] && continue
    TIEARG=$(lead1n_args "$CF"); DP=$(cfg_dump $M "$CF" $W $SM); [ -s $DP ] || die "missing dump $DP (setup job)"
    for PF in "${PFS[@]}"; do
      mapfile -t SPL < $SPD/$(basename $PF .rds).txt
      [ "$CHECK" = 1 ] && { K=(); for s in "${SPL[@]}"; do [ "$s" = "$MAIN_SPEC" ] && K+=("$s"); done; SPL=("${K[@]+"${K[@]}"}"); }   # mechanics check: the main measure only
      [ $ALLM = 1 ] || { K=(); for s in "${SPL[@]}"; do in_named "$s" && K+=("$s"); done; SPL=("${K[@]+"${K[@]}"}"); }
      [ ${#SPL[@]} -gt 0 ] || continue
      for ((i = 0; i < ${#SPL[@]}; i += CH)); do
        CHK=$(IFS=';'; echo "${SPL[*]:i:CH}"); KEY="sweep/${OUTM}/w${W}_${SM}/$(basename $PF .rds)_n${CH}_c$(printf %03d $((i / CH + 1)))"   # G-059: chunk size in the key
        CMD="$RS R/s2_05_sweep.R --build=$BLD --dump=$DP --edges_dir=$S2/edges --out=$MV/$KEY --positions=$PF --design=$DES --s2alone=$S2A --cores=1 --specs=$(q "$CHK") $TIEARG"
        fp "$CMD" $BLD $DP $PF $S2/edges; printf "%s\tsweep\t%s\t%s\n" "$KEY" "$CMD" "$FPV" >> $TS
      done
    done
  done
done; done; done

## ---- staying-out tasks (run_multiverse.sh step 5) ----
SOD=$MV/stayout; DYF=$SOD/DY.rds; [ -s $DYF ] || die "missing $DYF (setup job)"
SO_NAMED=$(so_named)
for W in $MVW; do for SM in fmid mid; do
  [ "$CHECK" = 1 ] && [ $SM = mid ] && continue
  BD=$S2/builds/w${W}_${SM}; EX=$(base_dump $W $SM); [ -s $EX ] || die "missing onset dump $EX"
  for PF in "${PFS[@]}"; do
    mapfile -t SPL < $SPD/$(basename $PF .rds).txt
    [ "$CHECK" = 1 ] && { K=(); for s in "${SPL[@]}"; do [ "$s" = "$MAIN_SPEC" ] && K+=("$s"); done; SPL=("${K[@]+"${K[@]}"}"); }
    CFS="$SO_MAIN $SO_NAMED"; [ "$CHECK" = 1 ] && CFS="$SO_MAIN one-at-a-time|each|unit|31|full|0.25|raw|1|all"
    for CF in $CFS; do
      if [ "$CF" = "$SO_MAIN" ]; then SEL=("${SPL[@]}"); else SEL=(); for s in "${SPL[@]}"; do in_named "$s" && SEL+=("$s"); done; fi
      [ ${#SEL[@]} -gt 0 ] || continue
      DP=$(so_dump "$CF" $W $SM); [ -s $DP ] || die "missing staying-out dump $DP (setup job)"
      A=$(so_args "$CF"); CN=$(so_cn "$CF"); TIER=$(so_tier "$CF")
      for ((i = 0; i < ${#SEL[@]}; i += CHS)); do
        KEY="stayout/w${W}_${SM}/$CN/$(basename $PF .rds)_n${CHS}_c$(printf %03d $((i / CHS + 1)))"
        CMD="bash roar/mv_so_cells.sh $(q "$TIER") $DP $PF $BD $DYF $EX $(q "$A") $MV/$KEY"
        for s in "${SEL[@]:i:CHS}"; do CMD="$CMD $(q "$s")"; done
        fp "$CMD" $DP $PF $BD $DYF $EX; printf "%s\tstayout\t%s\t%s\n" "$KEY" "$CMD" "$FPV" >> $TO
      done
    done
  done
done; done

## ---- two-way tasks (run_multiverse.sh step 4; lead1n frame) ----
[ "${MV_SKIP_TW:-0}" = 1 ] || [ -s $O/layers_dy.rds ] || die "missing $O/layers_dy.rds"
for W in $MVW; do for SM in fmid mid; do
  [ "${MV_SKIP_TW:-0}" = 1 ] && continue   # local dry runs without layers_dy.rds only
  [ "$CHECK" = 1 ] && [ $SM = mid ] && continue
  DP=$(model_dump A_lead1n $W $SM); BD=$S2/builds/w${W}_${SM}
  for SP in "$MAIN_SPEC" 'Graw_hyper_book|igo+def+off+dca+pta|pr'; do
    [ "$CHECK" = 1 ] && [[ $SP == G* ]] && continue
    TAG=main; [[ $SP == G* ]] && TAG=hyper
    B0=${SP%%|*}; if [[ $B0 == G* ]]; then PF=$POSD/positions_core_${B0%%_*}.rds; else PF=$POSD/positions_core_${B0}.rds; fi
    KEY="twoway_lead1n/${TAG}_w${W}_${SM}"
    CMD="$RS R/s2_monthly_main.R --build=$BD --dump=$DP --positions=$PF --spec=$(q "$SP") --edges_dir=$S2/edges --out=$MV/$KEY --B=0 --cores=1 --twoway=1 --layers=$O/layers_dy.rds"
    fp "$CMD" $BD $DP $PF $S2/edges $O/layers_dy.rds; printf "%s\ttwoway\t%s\t%s\n" "$KEY" "$CMD" "$FPV" >> $TT
  done
done; done

for f in sweep so tw; do mv $RQ/tasks_$f.tsv.tmp $RQ/tasks_$f.tsv; done
## the grid's manifest for the consistency summary (as run_multiverse.sh step 3)
MAN=$RQ/lead1n_manifest.txt; : > $MAN
for M in $MODELS; do [[ $M == A_lead1n* || $M == A_leadseq ]] || continue; for CF in $(lead1n_cfgs $M); do OM=$(lead1n_outm $M "$CF")
  [ "$CHECK" = 1 ] && ! cut -f1 $RQ/tasks_sweep.tsv | grep -q "^sweep/$OM/" && continue   # mechanics check: only the folders it runs
  for W in $MVW; do for SM in fmid mid; do [ "$CHECK" = 1 ] && [ $SM = mid ] && continue; printf "%s\t%s\t%s\n" "$OM" "$W" "$SM" >> $MAN; done; done; done; done
git rev-parse --short HEAD > $RQ/commit.txt; echo $CODEH > $RQ/code_hash.txt
NS=$(wc -l < $RQ/tasks_sweep.tsv | tr -d ' '); NO=$(wc -l < $RQ/tasks_so.tsv | tr -d ' '); NT=$(wc -l < $RQ/tasks_tw.tsv | tr -d ' ')
NSC=$(cut -f3 $RQ/tasks_sweep.tsv | grep -o -- "--specs=[^ ]*" | tr -cd ';\n' | awk '{n += length($0) + 1} END {print n + 0}')
## cost (cloud dry run, Dec 24: 3.4 min per sweep measure, about 1.5 min per staying-out measure; two-way 45 min is a guess): replace with the Roar check timings
echo "tasks: sweep $NS (about $NSC measure cells), staying out $NO, two-way $NT | commit $(cat $RQ/commit.txt), code $CODEH | lists in $RQ"
awk -v a="$NSC" -v b="$(cut -f3 $RQ/tasks_so.tsv | awk '{print NF - 9}' | paste -sd+ - | bc 2>/dev/null || echo 0)" -v c="$NT" \
  'BEGIN { h = (a * 3.4 + b * 1.5 + c * 45) / 60; printf "estimated CPU-hours: %.0f (sweep %.0f, staying out %.0f, two-way %.0f); on 100 open cores about %.1f h wall\n", h, a*3.4/60, b*1.5/60, c*45/60, h / 100 }'
echo "MV_TASKS_DONE"
