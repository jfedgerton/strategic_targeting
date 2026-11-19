## ============================================================================
## 24_rel_variants.R  --  dump variants for the punishment-vs-selection checks (PI request 2026-11-18)
## Reads a long frame from 10_clogit_roles.R --dump_long=TRUE and writes a modified copy that 22_rel_sweep.R runs unchanged.
##   --variant=aggr    adds aggr_<role> = log(1 + number of distinct MIDs the ALTERNATIVE TARGET originated on side A in the five years before the dispute start)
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
  ## review P1-1 (2026-11-18): the window is anchored on the DISPUTE START year (st-5..st-1), not the event year, so it never overlaps the
  ## ongoing war; dispute start = the earliest event-month bound in events.rds (the build's own), else GML styear; GML ends in 2010 (later windows truncated, logged).
  ## Entered type-specific (aggr_<role>), since defenders' targets are by construction recent originators.
  gp <- as.data.table(peacesciencer::gml_part)[sidea == 1 & orig == 1, .(dispnum = as.integer(dispnum), ccode = as.integer(ccode), styear = as.integer(styear))]
  gp <- unique(gp)
  st <- as.data.table(peacesciencer::gml_mid_disps)[, .(disp = as.integer(dispnum), st = as.integer(styear))]
  ev <- as.data.table(readRDS(file.path(d$data_dir, "events.rds")))[, .(disp = as.integer(dispnum), st_ev = as.integer(floor(ev_start_lo / 12)))][, .(st_ev = min(st_ev)), by = disp]
  K <- unique(D[, .(c2, disp = as.integer(disp), yr)])
  K <- merge(K, st, by = "disp", all.x = TRUE); K <- merge(K, ev, by = "disp", all.x = TRUE)
  ## the build's own dispute start (events.rds, COW-based month bounds) is primary; GML styear only where the build has none
  logf("aggr: dispute start from events.rds for %.3f of event rows; GML styear otherwise; build and GML start years disagree on %d rows",
       mean(!is.na(K$st_ev)), sum(!is.na(K$st) & !is.na(K$st_ev) & K$st != K$st_ev))
  K[, st := fifelse(!is.na(st_ev), st_ev, st)]; K[is.na(st), st := yr]
  logf("aggr: event rows whose dispute start is after the event year %d (start set to the event year)", sum(K$st > K$yr)); K[st > yr, st := yr]
  K[, tgt_aggr_n := mapply(function(c, s0, dd) gp[ccode == c & styear >= s0 - 5L & styear <= s0 - 1L & dispnum != dd, uniqueN(dispnum)], c2, st, disp)]
  logf("aggr: event rows whose window passes the end of GML (2010) %d", sum(K$st - 1L > 2010L))
  D[, disp_i := as.integer(disp)]
  D <- merge(D, K[, .(c2, disp_i = disp, yr, tgt_aggr_n)], by = c("c2", "disp_i", "yr"), all.x = TRUE, sort = FALSE)
  stopifnot(!anyNA(D$tgt_aggr_n), nrow(D) == n0); D[, disp_i := NULL]
  for (g in seq_along(d$roles)) D[, (paste0("aggr_", d$roles[g])) := log1p(tgt_aggr_n) * (type == g - 1L)]
  for (g in seq_along(d$roles)) logf("aggr: type %s, mean originated MIDs chosen %.2f vs alternatives %.2f", d$roles[g],
                                     mean(D[type == g - 1L & chosen == 1, tgt_aggr_n]), mean(D[type == g - 1L & chosen == 0, tgt_aggr_n]))
  d$Z_cols <- c(d$Z_cols, paste0("aggr_", d$roles))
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
  d$types <- paste0(d$types, "_drop", paste(dd, collapse = "-"))   # review P3-11: tag names the disputes
}

stopifnot(all(D[, sum(chosen), by = ev_id]$V1 == 1L))
setorder(D, ev_id, -chosen)
d$D <- as.data.frame(D); d$variant <- VAR
saveRDS(d, OUT)
logf("wrote %s: %d rows, %d strata (was %d / %d); types %s; Z %s", OUT, nrow(D), uniqueN(D$ev_id), n0, s0, paste(d$roles, collapse = "/"), paste(d$Z_cols, collapse = ","))
