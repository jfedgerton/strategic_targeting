#!/usr/bin/env bash
## ============================================================================
## run_fix_sweep.sh -- rerun after the GPT full audit fixes (2026-11-19): pick + 200 plausible measures (Phase A positions),
## coalition status at onset, schemes bc / bcd / bcjs / s22 (pooled M0 comes out of every run).
## Per scheme: base, aggr, expdef (dispute-onset anchor), expdefentry (event anchor), samp5, lag5, samp10, lag10, decomp10;
## bcd / bcjs also dropside hard (disputes 200, 1379) and dropside reviewed (all 13 case-reviewed disputes).
## Run from the repo root:  bash v2/R/run_fix_sweep.sh <phaseA_positions.rds> <layers_dy.rds> <out_dir> <cores> ["<schemes>"]
## ============================================================================
set -euo pipefail
POS="$1"; LAYERS="$2"; OUT="$3"; CORES="${4:-2}"; SCHEMES="${5:-bc bcd bcjs s22}"   # optional 5th arg: subset of schemes, e.g. "bcd bcjs"
mkdir -p "$OUT/dumps" "$OUT/sweep"
LOG="$OUT/run.log"
echo "commit $(git rev-parse HEAD)$(git diff --quiet HEAD -- v2/R || echo '-dirty') | positions $POS | layers $LAYERS | cores $CORES | $(date)" | tee -a "$LOG"

## 1. onset dumps (side rule, flags, provenance)
for T in $SCHEMES; do
  Rscript v2/R/10_clogit_roles.R --comparison=directed --roles=bcj --entry=later --types=$T --rel_scale=year --bilateral=onset --boot=0 --dump_long=TRUE 2>&1 | grep -E "P1-2|check:|dump_long: wrote|Error" | tee -a "$LOG"
  cp v2/output/rel_sweep/long_${T}_bon_relyear_fmid.rds "$OUT/dumps/"
done

## 2. variant dumps
for T in $SCHEMES; do
  B="$OUT/dumps/long_${T}_bon_relyear_fmid.rds"
  Rscript v2/R/24_rel_variants.R "$B" "$OUT/dumps/long_${T}_bon_aggr.rds" --variant=aggr 2>&1 | grep -E "aggr:|dispute start|Error" | tee -a "$LOG"
  Rscript v2/R/24_rel_variants.R "$B" "$OUT/dumps/long_${T}_bon_expdef.rds" --variant=expdef --anchor=onset --layers="$LAYERS" 2>&1 | grep -E "expdef:|Error" | tee -a "$LOG"
  Rscript v2/R/24_rel_variants.R "$B" "$OUT/dumps/long_${T}_bon_expdefentry.rds" --variant=expdef --anchor=entry --layers="$LAYERS" 2>&1 | grep -E "expdef:|Error" | tee -a "$LOG"
  if [ "$T" = "bcd" ] || [ "$T" = "bcjs" ]; then
    for L in hard reviewed; do
      Rscript v2/R/24_rel_variants.R "$B" "$OUT/dumps/long_${T}_bon_ds${L}.rds" --variant=dropside --level=$L 2>&1 | grep -E "dropside|Error" | tee -a "$LOG"
    done
  fi
done

## 3. sweeps
sw() { Rscript v2/R/22_rel_sweep.R "$1" "$POS" "$OUT/sweep" --bilateral=onset --cores="$CORES" "${@:2}" 2>&1 | grep -E "CENSUS|ERROR|Error|dropped|restricted" | tee -a "$LOG"; }
for T in $SCHEMES; do
  B="$OUT/dumps/long_${T}_bon_relyear_fmid.rds"
  sw "$B"
  sw "$OUT/dumps/long_${T}_bon_aggr.rds"
  sw "$OUT/dumps/long_${T}_bon_expdef.rds"
  sw "$OUT/dumps/long_${T}_bon_expdefentry.rds"
  sw "$B" --sample_lag=5
  sw "$B" --pos_lag=5
  sw "$B" --sample_lag=10
  sw "$B" --pos_lag=10
  sw "$B" --decomp=10
  if [ "$T" = "bcd" ] || [ "$T" = "bcjs" ]; then
    sw "$OUT/dumps/long_${T}_bon_dshard.rds"
    sw "$OUT/dumps/long_${T}_bon_dsreviewed.rds"
  fi
done
echo "FIX_SWEEP_DONE $(date)" | tee -a "$LOG"
