## status/mv_bywindow.R -- staying-out multiverse cells by originator window (PI 2026-12-26: do the results converge as the window grows?). Read-only.
## For each scored statistic and window: cells, median estimate, median SE, predicted-sign share, one-sided significant share (z beyond 1.645 in the
## predicted direction). All measures, and the subset with IGO in the measure (the layer that drives the relational results, Dec 25 breakdown).
## Directions: docs/consistency_directions.md (frozen Dec 19). Usage (repo root): Rscript status/mv_bywindow.R [MV] [CFG]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); MV <- if (length(a) >= 1) a[1] else "output_full/multiverse_roar"
CFG <- if (length(a) >= 2) a[2] else "t-each_w-unit_d-none_c-full_r0.25_g-raw_v-1_k-all"
DIRS <- fread(text = "alt,axis,gap,pred,id
coal-bil,M,-1,1,1 coal-bil stronger
coal-bil,R,1,1,2 coal-bil less central
coal-bil,R,-1,-1,3 coal-bil more central
coal-bil,MR,1,1,4 coal-bil diagonal
coal,M,-1,1,5 coal stronger
coal,R,1,1,6 coal less central
coal,MR,1,1,7 coal diagonal
bil,int,NA,1,8 solo interaction")
sf <- list.files(file.path(MV, "stayout"), pattern = "^s1_stayout_f45\\.csv$", recursive = TRUE, full.names = TRUE)
sf <- sf[grepl(paste0("/", CFG, "/"), sf, fixed = TRUE)]
SO <- rbindlist(lapply(sf, function(f) { x <- fread(f, select = c("stage", "alt", "axis", "gap", "est", "se"))[stage == "S1"]
  sp <- file.path(dirname(f), "spec.txt"); x[, spec := if (file.exists(sp)) readLines(sp, n = 1L) else NA_character_]
  x[, win := as.integer(sub("^.*/stayout/w([0-9]+)_[^/]+/.*$", "\\1", f))]; x }))
stopifnot(!anyNA(SO$win))
SO <- merge(SO, DIRS, by = c("alt", "axis", "gap"))[is.finite(est) & is.finite(se) & se > 0][, z := est / se]
SO[, igo := grepl("(^|[|+])igo([+|]|$)", spec)]
tab <- function(X) X[, .(cells = .N, med_est = round(median(est), 2), med_se = round(median(se), 2), sign = round(mean(sign(est) == pred), 2),
                         sig1 = round(mean(pred * z > 1.645), 2)), keyby = .(id, win)]
cat(sprintf("config %s: %d cell files; windows %s\n", CFG, length(sf), paste(sort(unique(SO$win)), collapse = " ")))
cat("\n== ALL MEASURES: by statistic x window (median estimate, median SE, sign share, one-sided significant share) ==\n"); print(tab(SO), row.names = FALSE)
cat("\n== IGO IN THE MEASURE ==\n"); print(tab(SO[igo == TRUE]), row.names = FALSE)
cat("\n== MAIN MEASURE BOOKraw 5-layer, by window ==\n")
print(SO[spec == "BOOKraw_ptadesta|igo+def+off+pta+dca|pr", .(id, win, est = round(est, 2), se = round(se, 2), z = round(z, 2))][order(id, win)], row.names = FALSE)
cat("\nMV_BYWINDOW_DONE\n")
