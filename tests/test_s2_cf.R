## tests/test_s2_cf.R -- the counterfactual onset design (R/lib/s2_cf.R) must reproduce the main model's month-0 rows exactly for the real
## disputes whose month-0 sides are one state each (A = {i}, B = {j}): every design term, likely and the availability masks (PI 2026-12-23).
## Usage (repo root): Rscript tests/test_s2_cf.R <OUT> [window] [sample]     e.g. Rscript tests/test_s2_cf.R output_test5 1 fmid
## On output_test5 w1 fmid: 525 disputes, 59,770 rows, 38 terms, max |diff| 1.8e-15 (PASS).
suppressPackageStartupMessages({ library(data.table); library(survival) })
a <- commandArgs(trailingOnly = TRUE); O <- a[1]; Wn <- if (length(a) >= 2) as.integer(a[2]) else 1L; SMp <- if (length(a) >= 3) a[3] else "fmid"
stopifnot(!is.na(O), dir.exists(O), file.exists("R/lib/s2_cf.R"))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R", "s2_cf.R")) source(file.path("R/lib", f))
SPEC <- "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"
BUILD <- Sys.glob(file.path(O, c("paper/builds", "stage2/builds"), sprintf("w%d_%s", Wn, SMp)))[1]; stopifnot(!is.na(BUILD))
B <- s2_base(BUILD); W_REF <- B$window
pz <- readRDS(file.path(O, "positions/positions_core_BOOKraw_ptadesta.rds")); key <- as.data.table(pz$key); R <- pz$R[, SPEC]
E <- s2_spec_edges("core", SPEC, file.path(O, "stage2/edges")); X <- s2_prepare(B, key, R, E)
I <- cf_inputs(B, key, R, E, readRDS(file.path(O, "layers_dy.rds")))
ROS <- as.data.table(readRDS(file.path(BUILD, "s2_rosters_carry.rds"))); DT <- as.data.table(readRDS(file.path(BUILD, "s2_disputes.rds")))
MON <- as.data.table(readRDS(file.path(BUILD, sprintf("s2_monthly_w%d.rds", W_REF))))
drop_v <- c("tie_sum_A", "tie_sum_B", "share_A", "share_B", "n_side_A", "n_side_B"); onset_vars <- setdiff(unique(unlist(S2_REF_DESIGN)), drop_v)
M0 <- merge(MON[tie_nocov == 0 & m == 0, .(dispnum, ccode, avail_A, avail_B, avail_orig, tie_sum_A, tie_sum_B)], X[, c("dispnum", "ccode", onset_vars), with = FALSE], by = c("dispnum", "ccode"))
PVc <- as.data.table(B$SI$PV)[, .(ccode, year, cs = exp(M))]
RM <- merge(ROS[m == 0, .(dispnum, ccode, side_rel)], DT[, .(dispnum, onset_lo)], by = "dispnum")[, year := s2_mk_year(onset_lo) - 1L]
RM <- merge(RM, PVc, by = c("ccode", "year"), all.x = TRUE)
SA <- dcast(RM[, .(n = .N, S = sum(cs, na.rm = TRUE)), by = .(dispnum, side_rel)], dispnum ~ side_rel, value.var = c("n", "S"), fill = 0)
M0 <- merge(M0, SA, by = "dispnum")[S_A > 0 & S_B > 0]
M0[, `:=`(share_A_m = S_A / (S_A + S_B), share_B_m = S_B / (S_A + S_B), mean_tie_A = tie_sum_A / n_A, mean_tie_B = tie_sum_B / n_B)]
SG <- unique(RM[, .N, by = .(dispnum, side_rel)][, if (.N == 2 && all(N == 1)) .SD, by = dispnum]$dispnum)
PR <- dcast(RM[dispnum %in% SG, .(dispnum, ccode, side_rel)], dispnum ~ side_rel, value.var = "ccode")[, .(dispnum, i = A, j = B)]
P <- merge(PR, DT[, .(dispnum, onset_year, onset_lo)], by = "dispnum")[, `:=`(id = dispnum, dref = dispnum)]
CF <- cf_build(P[, .(id, dref, i, j, onset_year, onset_lo)], M0[dispnum %in% SG, .(id = dispnum, ccode)], I, W_REF)
terms <- intersect(c(setdiff(onset_vars, c("dM_kA", "dR_kA", "dM_kB", "dR_kB")), "mean_tie_A", "mean_tie_B", "share_A_m", "share_B_m", "avail_A", "avail_B", "avail_orig"), names(CF))
Z <- merge(M0[dispnum %in% SG, c("dispnum", "ccode", terms), with = FALSE], CF[, c("id", "ccode", terms), with = FALSE], by.x = c("dispnum", "ccode"), by.y = c("id", "ccode"), suffixes = c(".b", ".cf"))
CHK <- rbindlist(lapply(terms, function(v) { x <- as.numeric(Z[[paste0(v, ".b")]]); y <- as.numeric(Z[[paste0(v, ".cf")]]); ok <- !is.na(x) & !is.na(y)
  data.table(term = v, rows = sum(ok), na_cf = sum(!is.na(x) & is.na(y)), max_abs_diff = if (any(ok)) max(abs(x[ok] - y[ok])) else NA_real_, n_differ = sum(ok & abs(x - y) > 1e-6)) }))
print(CHK[order(-n_differ)], nrows = 100)
cat(sprintf("singleton disputes %d | rows %d | terms %d\n", length(SG), nrow(Z), length(terms)))
if (!all(CHK$n_differ == 0 & CHK$na_cf == 0) || nrow(Z) < 0.99 * M0[dispnum %in% SG, .N]) stop("FAIL: the counterfactual onset design does not reproduce the build")
cat("PASS\n")
