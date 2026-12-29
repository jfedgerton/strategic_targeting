## sim/game/dump_gaps.R -- Dec 29 2026: choice-set gaps of the main 1/n stage-1 frame, for the targeting-game simulation.
## Writes sim/game/data/s1_gaps.csv.gz: one row per (stratum, candidate target), with the attacker - target gaps dM and dR (SD units, as in
## the fits). No identifiers beyond a renumbered stratum id; the war / no-war label is kept only to report the real shares beside the simulation.
suppressMessages(library(data.table))
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X)
stopifnot(identical(e$spec, "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"), e$K == 20L)
## each mode samples its own 20 candidate targets (sim/game/check_modes.R: 7% share a slot); a target in both modes has identical gaps
B <- X[alt %in% 1:2, .(sid, c2, mode = alt, dM = fifelse(alt == 1L, dM_bil, dM_coal), dR = fifelse(alt == 1L, dR_bil, dR_coal))]
both <- merge(B[mode == 1L], B[mode == 2L], by = c("sid", "c2")); stopifnot(nrow(both) > 0, max(abs(both$dM.x - both$dM.y)) < 1e-12, max(abs(both$dR.x - both$dR.y)) < 1e-12)
war <- X[chosen == 1L & alt %in% 1:2, .(war = alt[1]), by = sid]; st <- unique(X[, .(sid)])[war, war := i.war, on = "sid"][is.na(war), war := 0L]
B[, s := match(sid, st$sid)]; B <- merge(B, st[, .(sid, war)], by = "sid", sort = FALSE)
stopifnot(B[, .N, by = .(s, mode)][, all(N == 20L)], uniqueN(B$s) == 4232L, !anyNA(B$dM), !anyNA(B$dR))
dir.create("sim/game/data", showWarnings = FALSE)
fwrite(B[order(s, mode), .(s, mode, dM = round(dM, 6), dR = round(dR, 6), war)], "sim/game/data/s1_gaps.csv.gz")   # war: 0 none, 1 solo, 2 coalition (stratum label)
cat(sprintf("strata %d (war strata %d) | rows %d | dM mean %.3f sd %.3f | dR mean %.3f sd %.3f\n", uniqueN(B$s), st[, sum(war > 0)], nrow(B), mean(B$dM), sd(B$dM), mean(B$dR), sd(B$dR)))
