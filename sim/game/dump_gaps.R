## sim/game/dump_gaps.R -- Dec 29 2026: choice-set gaps of the main 1/n stage-1 frame, for the targeting-game simulation.
## Writes sim/game/data/s1_gaps.csv.gz: one row per (stratum, candidate target), with the attacker - target gaps dM and dR (SD units, as in
## the fits). No identifiers beyond a renumbered stratum id; the war / no-war label is kept only to report the real shares beside the simulation.
suppressMessages(library(data.table))
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X)
stopifnot(identical(e$spec, "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"), e$K == 20L)
B <- X[alt == 1L, .(sid, dM = dM_bil, dR = dR_bil)]; C <- X[alt == 2L, .(sid, dMc = dM_coal, dRc = dR_coal)]
stopifnot(nrow(B) == nrow(C), identical(B$sid, C$sid), max(abs(B$dM - C$dMc)) < 1e-12, max(abs(B$dR - C$dRc)) < 1e-12)   # same targets, same order in both modes
war <- X[chosen == 1L & alt %in% 1:2, .(war = 1L), by = sid]; st <- unique(X[, .(sid)])[war, war := i.war, on = "sid"][is.na(war), war := 0L]
B[, s := match(sid, st$sid)]; B <- merge(B, st[, .(sid, war)], by = "sid", sort = FALSE)
stopifnot(B[, .N, by = s][, all(N == 20L)], !anyNA(B$dM), !anyNA(B$dR))
dir.create("sim/game/data", showWarnings = FALSE)
fwrite(B[order(s), .(s, dM = round(dM, 6), dR = round(dR, 6), war)], "sim/game/data/s1_gaps.csv.gz")
cat(sprintf("strata %d (war %d) | rows %d | dM mean %.3f sd %.3f | dR mean %.3f sd %.3f\n", uniqueN(B$s), st[, sum(war)], nrow(B), mean(B$dM), sd(B$dM), mean(B$dR), sd(B$dR)))
