## tests/test_tie_avg.R -- GPT G-051: the "avg" tie rule averages capability and PageRank over distinct co-starters, not over target decisions.
## Usage: Rscript tests/test_tie_avg.R <lead1n dump (--targets=all)> <positions rds> <spec> <build folder>
suppressPackageStartupMessages(library(data.table))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) == 4L)
ok <- function(cond, msg) { if (!isTRUE(cond)) stop("FAIL: ", msg); cat("ok:", msg, "\n") }
dump <- readRDS(a[1]); pz <- readRDS(a[2]); key <- as.data.table(pz$key); R <- pz$R[, a[3]]; B <- s2_base(a[4]); PV <- as.data.table(B$SI$PV)[, .(ccode, year, M)]
D <- s1_prepare(dump, key, R); Da <- s1_tie_rule(D, "avg", key, R, PV, dump$roles)
ch <- unique(D[chosen == 1L & n_start > 1L, .(disp, c1, yr, n_tgt)]); kk <- paste(key$ccode, key$year); pk <- paste(PV$ccode, PV$year)
ch[, `:=`(Mi = PV$M[match(paste(c1, yr - 1L), pk)])]
ex <- ch[, .(uneq = uniqueN(n_tgt) > 1L, mcs = mean(exp(unique(.SD)$Mi))), by = disp, .SDcols = c("c1", "Mi")]
cat("tied disputes:", nrow(ex), "| with co-starters of unequal target counts:", ex[uneq == TRUE, .N], "\n")
if (ex[uneq == TRUE, .N] == 0L) cat("note: no tied dispute here has co-starters with different target counts, so G-051 did not change this frame's avg cells\n")
Dk <- Da[chosen == 1L & disp %in% ex$disp]; Dk[, Mj := PV$M[match(paste(c2, yr - 1L), pk)]]
S_M <- B$SI$sM; Dk <- merge(Dk, ex[, .(disp, mcs)], by = "disp")
ok(max(abs(Dk$dM - (log(Dk$mcs) - Dk$Mj) / S_M)) < 1e-8, "avg gap uses the mean capability over distinct co-starters")
cat("TIE AVG TEST PASSED\n")
