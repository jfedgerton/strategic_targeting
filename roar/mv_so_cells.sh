#!/usr/bin/env bash
## roar/mv_so_cells.sh -- one staying-out task: R/s1_stayout.R for each listed measure (as run_multiverse.sh step 5 so_cell), sequentially.
## Usage (written by roar/mv_tasks.sh): bash roar/mv_so_cells.sh TIER DUMP POSFILE BUILD DYADS EXCLUDE_DUMP "ARGS" TASK_DIR SPEC [SPEC ...]
## Each measure gets TASK_DIR/<12-char hash of the spec>/ with spec.txt, tier.txt, the outputs, run.log, and .ok when it finished.
set -uo pipefail
TIER=$1; DP=$2; PF=$3; BD=$4; DYF=$5; EX=$6; A=$7; TD=$8; shift 8
RS="${RSCRIPT:-Rscript}"; mkdir -p "$TD"; NF=0
: "${TASK_FP:?run through roar/mv_run.sh (it sets TASK_FP, the task fingerprint)}"
## GPT G-058: a cell is reused only if its stamp matches the task fingerprint (command, code and inputs) and the measure; stamp and .ok are
## written only after the cell finished. cells.txt lists this task's cells for the gather job (GPT G-060).
: > $TD/cells.txt.tmp
for SP in "$@"; do
  TAG=$(printf "%s" "$SP" | sha256sum | cut -c1-12); OD=$TD/$TAG; STP=$(printf "%s %s" "$TASK_FP" "$SP" | sha256sum | cut -c1-16)
  printf "%s\n" "$OD" >> $TD/cells.txt.tmp
  if [ -e $OD.ok ] && [ "$(cat $OD.stamp 2>/dev/null)" = "$STP" ]; then continue; fi
  rm -f $OD.ok $OD.stamp $OD.err; mkdir -p $OD; printf "%s\n" "$SP" > $OD/spec.txt; printf "%s\n" "$TIER" > $OD/tier.txt
  # shellcheck disable=SC2086
  if R_DATATABLE_NUM_THREADS=1 $RS R/s1_stayout.R --dump=$DP --positions=$PF --spec="$SP" --build=$BD --dyads=$DYF --exclude_dump=$EX --out=$OD $A > $OD/run.log 2>&1; then
    echo "$STP" > $OD.stamp; touch $OD.ok
  else tail -5 $OD/run.log > $OD.err; NF=$((NF + 1)); fi
done
mv $TD/cells.txt.tmp $TD/cells.txt
[ $NF -eq 0 ] || { echo "staying-out task $TD: $NF measures failed"; exit 1; }
