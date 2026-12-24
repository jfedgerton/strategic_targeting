#!/usr/bin/env bash
## roar/mv_run.sh -- runs one task of a Roar task list (roar/mv_tasks.sh). Called by roar/mv_array.sbatch with the list and a line number.
## A task whose status file records this line's fingerprint (command + code + inputs; GPT G-059) is skipped; any other task runs again.
## Status: $MV/roar/status/<key with / as __>.{ok,fail,gaps}, each holding the fingerprint, commit, exit code, run time and memory.
## Usage: bash roar/mv_run.sh TASKFILE LINE
set -uo pipefail
cd "$(dirname "$0")/.."
TF=$1; LN=$2; [ -s "$TF" ] || { echo "missing task list $TF"; exit 2; }
RQ=$(dirname "$TF"); ST=$RQ/status; mkdir -p $ST $RQ/logs
LINE=$(sed -n "${LN}p" "$TF"); [ -n "$LINE" ] || { echo "no line $LN in $TF"; exit 2; }
KEY=$(printf "%s" "$LINE" | cut -f1); KIND=$(printf "%s" "$LINE" | cut -f2); CMD=$(printf "%s" "$LINE" | cut -f3); FP=$(printf "%s" "$LINE" | cut -f4)
[ -n "$FP" ] || { echo "task line without a fingerprint: rebuild the list (roar/mv_tasks.sh)"; exit 2; }
SK=${KEY//\//__}; COMMIT=$(git rev-parse --short HEAD)
## GPT G-059: the code the task runs must be the code the list was built from (content hash, so uncommitted edits count); a task is skipped only
## when its status records this line's fingerprint (command + code + inputs)
CODEH=$(cat $(ls R/*.R R/lib/*.R mv_lib.sh config.sh roar/*.sh roar/*.R | sort) | sha256sum | cut -c1-16)
[ "$CODEH" = "$(cat $RQ/code_hash.txt)" ] || { echo "code changed since the task list was built (code $CODEH, list $(cat $RQ/code_hash.txt)): rebuild the list (roar/mv_tasks.sh)"; exit 2; }
if [ -e $ST/$SK.ok ] && grep -q "^fp $FP$" $ST/$SK.ok; then echo "skip $KEY (ok, fingerprint $FP)"; exit 0; fi
export TASK_FP=$FP   # per-cell stamps in roar/mv_so_cells.sh
rm -f $ST/$SK.ok $ST/$SK.fail $ST/$SK.gaps
LOG=$RQ/logs/$SK.log; T0=$(date +%s)
echo "[$(date '+%F %T')] $KIND $KEY | commit $COMMIT | host $(hostname) | job ${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}" > $LOG
bash -c "$CMD" >> $LOG 2>&1; RC=$?
## R/s2_05_sweep.R exits 3 when it finished with ERROR / INVALID / FAILED cells: recorded as gaps (the gather job reports them)
S="fp $FP\ncommit $COMMIT\nexit $RC\nsecs $(( $(date +%s) - T0 ))\nmaxrss_kb $( (command -v sstat > /dev/null && [ -n "${SLURM_JOB_ID:-}" ] && sstat -n -j ${SLURM_JOB_ID}.batch -o MaxRSS 2>/dev/null | tr -d ' K') || echo NA)"
if [ $RC -eq 0 ]; then printf "$S\n" > $ST/$SK.ok
elif [ $RC -eq 3 ] && [ "$KIND" = sweep ]; then printf "$S\n" > $ST/$SK.gaps   # not ok: a rerun retries the ERROR cells once more; FAILED cells are final and reported
else printf "$S\n" > $ST/$SK.fail; tail -5 $LOG; exit $RC; fi
