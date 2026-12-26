## status/mv_status.R -- interim significance summary of the running Roar multiverse (fatal MIDs). Read-only: touches no task or output file.
## Scored statistics and predicted signs: docs/consistency_directions.md (frozen Dec 19), plus the int rows (sign shown, not scored).
## Shares per statistic: predicted sign; one-sided significant in the predicted direction (z beyond 1.645, the main spec since Dec 25);
## two-sided significant in the predicted direction (|z| > 1.96). SEs: the cells' clustered SEs (three-way stage 1, two-way stage 2).
## Usage (repo root): Rscript status/mv_status.R [MV=output_full/multiverse_roar] > roar_logs/status_<stamp>.txt
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); MV <- if (length(a)) a[1] else "output_full/multiverse_roar"
DIRS <- fread(text = "stage,alt,axis,gap,pred,id
S1,bil,M,1,-1,H1 solo avoids weaker
S1,coal,M,-1,1,H2a coal favours stronger
S1,coal,M,1,-1,H2b coal avoids weaker
S1,coal,R,-1,-1,H3a coal avoids more central
S1,coal,R,1,1,H3b coal favours less central
S1,coal-bil,M,-1,1,coal-bil stronger
S1,coal-bil,R,-1,-1,H3c coal-bil more central
S1,coal-bil,R,1,1,coal-bil less central
S1,coal,MR,1,1,H3d coal diagonal
S1,coal-bil,MR,1,1,H3e coal-bil diagonal
S1,bil,int,NA,0,solo interaction (sign only)
S1,coal-bil,int,NA,0,coal-bil interaction (sign only)
S2,A,M,-1,-1,H6a A avoids side facing stronger
S2,B,M,-1,-1,H6b B avoids side facing stronger
S2,B,tie_opp,NA,-1,H4 B deterred by ties to attacker
S2,O,tie_sum,NA,1,H5 O recruited by ties
S2,A,theta,NA,-1,H7a A theta
S2,B,theta,NA,-1,H7b B theta")
score <- function(X) { X <- merge(X, DIRS, by = c("stage", "alt", "axis", "gap"))[is.finite(est) & is.finite(se) & se > 0]
  X[, z := est / se]
  X[, .(n = .N, right_sign = ifelse(pred[1] == 0, mean(est > 0), mean(sign(est) == pred)),
        one_sided = ifelse(pred[1] == 0, mean(z > 1.645), mean(pred * z > 1.645)),
        two_sided = ifelse(pred[1] == 0, mean(abs(z) > 1.96 & est > 0), mean(pred * z > 1.96))), by = .(id, stage, alt, axis, gap)] }
pr <- function(T, title) { cat("\n==", title, "==\n"); if (!nrow(T)) { cat("(no cells yet)\n"); return(invisible()) }
  print(T[, .(id, n, right_sign = round(right_sign, 3), one_sided = round(one_sided, 3), two_sided = round(two_sided, 3))], row.names = FALSE) }

## ---- staying-out cells (main stage 1): one s1_stayout_f45.csv per measure and configuration ----
sf <- list.files(file.path(MV, "stayout"), pattern = "^s1_stayout_f45\\.csv$", recursive = TRUE, full.names = TRUE)
SO <- rbindlist(lapply(sf, function(f) { x <- fread(f, select = c("stage", "alt", "axis", "gap", "est", "se")); x[, file := f] }), fill = TRUE)
SO[, stage := "S1"][, cfg := sub("^.*/stayout/[^/]+/([^/]+)/.*$", "\\1", file)][, win := sub("^.*/stayout/([^/]+)/.*$", "\\1", file)]
MAINCFG <- "t-each_w-unit_d-none_c-full_r0.25_g-raw_v-1_k-all"
cat(sprintf("staying-out: %d cell files (%d configurations, windows %s)\n", length(sf), uniqueN(SO$cfg), paste(sort(unique(SO$win)), collapse = " ")))
pr(score(SO[cfg == MAINCFG]), sprintf("STAYING-OUT main configuration (%s): %d measure x window cells", MAINCFG, uniqueN(SO[cfg == MAINCFG]$file)))
pr(score(SO), "STAYING-OUT all configurations")

## ---- sweep cells (between-target stage 1 = S1NF, stage 2 = S2), by model ----
cf <- list.files(file.path(MV, "sweep"), pattern = "^cells_.*\\.csv$", recursive = TRUE, full.names = TRUE)
SW <- rbindlist(lapply(cf, function(f) { x <- fread(f, select = c("stage", "alt", "axis", "gap", "est", "se", "status")); x[, model := sub("^.*/sweep/([^/]+)/.*$", "\\1", f)] }), fill = TRUE)
SW <- SW[stage %in% c("S1NF", "S2") & (is.na(status) | status == "ok")][stage == "S1NF", stage := "S1"]
cat(sprintf("\nsweep: %d cell files; files by model: %s\n", length(cf), paste(names(table(sub("^.*/sweep/([^/]+)/.*$", "\\1", cf))), table(sub("^.*/sweep/([^/]+)/.*$", "\\1", cf)), collapse = ", ")))
for (m in sort(unique(SW$model))) pr(score(SW[model == m]), sprintf("SWEEP model %s", m))
cat("\nMV_STATUS_DONE\n")
