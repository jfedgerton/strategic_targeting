#!/usr/bin/env bash
## ============================================================================
## run_nofuture_mac.sh -- post-audit rerun on the laptop (PI 2026-11-19): diplomacy layer WITHOUT future waves, then the Phase A
## measures (pick + 200, same ids) rebuilt and swept for bc / bcd / bcjs / s22 with every variant (run_fix_sweep.sh).
## Run from the repo root:  bash v2/R/run_nofuture_mac.sh <netdata_dir> <old_run_dir> <phaseA_specs.txt> <cores>
##   netdata_dir  : folder with dipl_dyad.csv, destaRaw.rda, dca_dyad.csv (Dropbox state_targeting/relsweep_data)
##   old_run_dir  : the 2026-11-18 sweep run (core-arm positions are reused; they contain no diplomacy layer)
## ============================================================================
set -euo pipefail
NET="$1"; OLD="$2"; IDS="$3"; CORES="${4:-4}"
RUN=v2/output/rel_sweep/nofut_$(date +%Y%m%d_%H%M%S); mkdir -p "$RUN/positions" "$RUN/phaseA_src"
LOG="$RUN/run.log"
echo "commit $(git rev-parse HEAD)$(git diff --quiet HEAD -- v2/R || echo '-dirty') | netdata $NET | old run $OLD | cores $CORES | $(date)" | tee "$LOG"

## 1. layers without future diplomacy waves
Rscript v2/R/20_build_layers.R "$NET" "$RUN/layers_dy.rds" 2>&1 | tee -a "$LOG"

## 2. diplomacy-arm positions (W1-W4, pta = all)
Rscript v2/R/21_rel_measures.R "$RUN/layers_dy.rds" "$RUN/positions" --arm=dipl --pta=all --cores="$CORES" 2>&1 | tee -a "$LOG"

## 3. Phase A positions: core files from the old run (unchanged), diplomacy files from this run; same 201 ids
for F in "$OLD"/positions/positions_core_*.rds; do ln -s "$(cd "$(dirname "$F")" && pwd)/$(basename "$F")" "$RUN/phaseA_src/"; done
for F in "$RUN"/positions/positions_dipl_*.rds; do ln -s "$(cd "$(dirname "$F")" && pwd)/$(basename "$F")" "$RUN/phaseA_src/"; done
Rscript -e 'ids <- readLines(commandArgs(TRUE)[1]); saveRDS(list(P = data.frame(spec_id = ids)), commandArgs(TRUE)[2])' "$IDS" "$RUN/phaseA_ids.rds"
Rscript v2/R/26_rel_subset_positions.R "$RUN/phaseA_src" "$RUN/phaseA_ids.rds" "$RUN/phaseA_positions.rds" --set=ids --ids="$IDS" 2>&1 | tee -a "$LOG"

## 4. plausibility of the rebuilt Phase A measures (same rules as the 2026-11-18 filter: US and USSR above the median 1950-89, China
##    rises 1950-75 -> 1990-2014, UK/France/Germany mean above the median 1816-1913, North Korea below the 90th percentile after 1991)
Rscript -e '
P <- readRDS(commandArgs(TRUE)[1]); key <- P$key
anch <- function(R) { pct <- ave(R, key$year, FUN = function(z) rank(z) / length(z))
  m <- function(cc, y0, y1) { s <- key$ccode == cc & key$year >= y0 & key$year <= y1; mean(pct[s]) }
  c(USA_cw = m(2, 1950, 1989), USSR_cw = m(365, 1950, 1989), CHN_rise = m(710, 1990, 2014) - m(710, 1950, 1975),
    WEU = mean(c(m(200, 1816, 1913), m(220, 1816, 1913), m(255, 1816, 1913))), PRK_post = m(731, 1991, 2014)) }
A <- as.data.frame(t(apply(P$R, 2, anch))); A$spec_id <- colnames(P$R)
A$plausible <- A$USA_cw >= 0.5 & A$USSR_cw >= 0.5 & A$CHN_rise > 0 & A$WEU >= 0.5 & A$PRK_post < 0.9
A$dipl <- grepl("dipl", A$spec_id)
write.csv(A, commandArgs(TRUE)[2], row.names = FALSE)
cat(sprintf("Phase A plausibility after rebuild: %d of %d plausible; diplomacy measures %d of %d plausible\n", sum(A$plausible), nrow(A), sum(A$plausible & A$dipl), sum(A$dipl)))' \
  "$RUN/phaseA_positions.rds" "$RUN/phaseA_plausibility.csv" 2>&1 | tee -a "$LOG"

## 5. sweeps: every scheme x every variant (dumps rebuilt from this commit)
bash v2/R/run_fix_sweep.sh "$RUN/phaseA_positions.rds" "$RUN/layers_dy.rds" "$RUN/fixsweep" "$CORES" "bc bcd bcjs s22" 2>&1 | tee -a "$LOG"
echo "NOFUT_DONE $(date)" | tee -a "$LOG"
