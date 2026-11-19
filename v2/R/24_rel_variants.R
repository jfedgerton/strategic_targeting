## ============================================================================
## 24_rel_variants.R  --  dump variants for the punishment-vs-selection checks (PI request 2026-11-18)
## Reads a long frame from 10_clogit_roles.R --dump_long=TRUE and writes a modified copy that 22_rel_sweep.R runs unchanged.
##   --variant=aggr    adds tgt_aggr = log(1 + number of distinct MIDs the ALTERNATIVE TARGET originated on side A in years t-5..t-1)
##                     (GML participant table, peacesciencer gml_part: sidea == 1 & orig == 1) to Z. Rival story: isolation proxies a
##                     target's own aggressive behavior. The current dispute is excluded explicitly (by dispnum), since a dispute that
##                     started before its escalation year t would otherwise fall inside t-5..t-1.
##   --variant=expdef  adds each ALTERNATIVE target's pre-dispute defensibility (ATOP defense partners at t-1, initiator excluded; layers
##                     panel from 20_build_layers.R) as type-specific terms def_<role>. Ex-ante replacement for the realized-defender
##                     coding of s22: do choosers avoid defensible targets, and does the relational effect survive it?
##   --variant=drop    drops the strata of the listed disputes (--disputes=4137,4283) for leave-disputes-out checks.
## Usage: Rscript v2/R/24_rel_variants.R <long_dump.rds> <out.rds> --variant=aggr|expdef|drop [--layers=<layers_dy.rds>] [--disputes=...]
## ============================================================================
suppressMessages({ library(data.table); library(peacesciencer) })
set.seed(123)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3)
IN <- args[1]; OUT <- args[2]
opt <- function(name, default) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
VAR <- opt("variant", ""); stopifnot(VAR %in% c("aggr", "expdef", "drop"))
logf <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
d <- readRDS(IN); D <- as.data.table(d$D)
stopifnot(all(c("ev_id", "chosen", "type", "c1", "c2", "yr", "disp") %in% names(D)))
n0 <- nrow(D); s0 <- uniqueN(D$ev_id)

if (VAR == "aggr") {
  gp <- as.data.table(peacesciencer::gml_part)[sidea == 1 & orig == 1, .(dispnum = as.integer(dispnum), ccode = as.integer(ccode), styear = as.integer(styear))]
  gp <- unique(gp)
  ## per (target, event year, current dispute): distinct disputes originated in t-5..t-1, excluding the current dispute
  K <- unique(D[, .(c2, yr, disp)])
  K[, tgt_aggr_n := mapply(function(c, y, dd) gp[ccode == c & styear >= y - 5L & styear <= y - 1L & dispnum != dd, uniqueN(dispnum)], c2, yr, as.integer(disp))]
  D <- merge(D, K, by = c("c2", "yr", "disp"), all.x = TRUE, sort = FALSE)
  stopifnot(!anyNA(D$tgt_aggr_n), nrow(D) == n0)
  D[, tgt_aggr := log1p(tgt_aggr_n)]
  logf("tgt_aggr: alternatives with >= 1 originated MID in t-5..t-1: %.3f; chosen targets: %.3f (mean count chosen %.2f vs alternatives %.2f)",
       mean(D$tgt_aggr_n > 0), mean(D[chosen == 1, tgt_aggr_n] > 0), mean(D[chosen == 1, tgt_aggr_n]), mean(D[chosen == 0, tgt_aggr_n]))
  d$Z_cols <- c(d$Z_cols, "tgt_aggr")
  d$types <- paste0(d$types, "_aggr")
}

if (VAR == "expdef") {
  ## Pre-dispute defensibility of EVERY alternative target (never of the chosen one only: splitting events by the chosen target's
  ## attribute would define the type from the outcome). n_def = ATOP defense partners of the alternative at t-1, initiator excluded.
  ## Enters as type-specific terms def_<role> = log(1 + n_def) x 1[type == role], so each type has its own response to defensibility.
  L <- as.data.table(readRDS(opt("layers", "")))[def == 1L, .(ccode1, ccode2, year)]
  L2 <- rbind(L[, .(a = ccode1, b = ccode2, year)], L[, .(a = ccode2, b = ccode1, year)])
  cnt <- L2[, .(n_all = uniqueN(b)), by = .(a, year)]
  D[, yr_m1 := yr - 1L]
  D <- merge(D, cnt, by.x = c("c2", "yr_m1"), by.y = c("a", "year"), all.x = TRUE, sort = FALSE)
  D[is.na(n_all), n_all := 0L]
  ## exclude the initiator if it is itself a defense partner of the alternative
  pair <- unique(L2[, .(a, b, year, ally_init = 1L)])
  D <- merge(D, pair, by.x = c("c2", "c1", "yr_m1"), by.y = c("a", "b", "year"), all.x = TRUE, sort = FALSE)
  D[is.na(ally_init), ally_init := 0L]
  D[, n_def := n_all - ally_init]; stopifnot(all(D$n_def >= 0), nrow(D) == n0)
  for (g in seq_along(d$roles)) D[, (paste0("def_", d$roles[g])) := log1p(n_def) * (type == g - 1L)]
  logf("expdef: alternatives with >= 1 defense partner at t-1 %.3f; chosen targets %.3f; mean n_def chosen %.2f vs alternatives %.2f",
       mean(D$n_def > 0), mean(D[chosen == 1, n_def] > 0), mean(D[chosen == 1, n_def]), mean(D[chosen == 0, n_def]))
  D[, c("yr_m1", "n_all", "ally_init") := NULL]
  d$Z_cols <- c(d$Z_cols, paste0("def_", d$roles))
  d$types <- paste0(d$types, "_expdef")
}

if (VAR == "drop") {
  dd <- strsplit(opt("disputes", ""), ",")[[1]]; stopifnot(length(dd) > 0)
  D <- D[!(as.character(disp) %in% dd)]
  logf("drop: removed disputes %s (%d strata)", paste(dd, collapse = ","), s0 - uniqueN(D$ev_id))
  d$types <- paste0(d$types, "_drop", length(dd))
}

stopifnot(all(D[, sum(chosen), by = ev_id]$V1 == 1L))
setorder(D, ev_id, -chosen)
d$D <- as.data.frame(D); d$variant <- VAR
saveRDS(d, OUT)
logf("wrote %s: %d rows, %d strata (was %d / %d); types %s; Z %s", OUT, nrow(D), uniqueN(D$ev_id), n0, s0, paste(d$roles, collapse = "/"), paste(d$Z_cols, collapse = ","))
