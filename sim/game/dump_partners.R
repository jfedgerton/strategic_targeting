## sim/game/dump_partners.R -- Dec 30 2026 (Jared approved step 0 / R1): each stratum's real potential partners for the targeting game.
## Network = main build edges (s2_main_edges.rds: BOOKraw_ptadesta|igo+def+off+pta+dca|pr; undirected a < b, weight w in (0, 1]) at year - 1,
## the same lag as capability. Capability M and centrality R from s2_surface_inputs PV at year - 1 (M on the export's log scale).
## Strata and coalition-slot order match sim/game/dump_gaps.R exactly (s = first appearance of sid; j = export row order within the stratum).
## Writes (no country codes):
##   s1_partner.csv.gz        s, rho_log (closest-tied partner's log capability minus the initiator's), w_ip, R_gap, has_partner
##   s1_partner_ties.csv.gz   s, j, tau: that partner's tie to each of the 20 coalition-mode candidate targets, as a percentile in [0, 1]
##                            (1 if the partner is the candidate target itself)
##   s1_partner_top5.csv.gz   s, rank, rho_log, w_ip, R_gap for the five most strongly tied states (later steps)
suppressMessages(library(data.table)); set.seed(123)
BD <- "output_full/stage2/builds/w1_fmid"
E <- as.data.table(readRDS(file.path(BD, "s2_main_edges.rds"))); stopifnot(all(c("a", "b", "year", "w") %in% names(E)), all(E$w > 0))
E2 <- rbind(E[, .(i = a, k = b, year, w)], E[, .(i = b, k = a, year, w)]); setkey(E2, i, year)
PV <- as.data.table(readRDS(file.path(BD, "s2_surface_inputs.rds"))$PV); setkey(PV, ccode, year)
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X)
stopifnot(identical(e$spec, "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"), e$K == 20L)
st <- unique(X[, .(sid)]); ST <- unique(X[, .(sid, c1, yr)]); stopifnot(nrow(ST) == nrow(st), uniqueN(st$sid) == 4232L)
ST[, s := match(sid, st$sid)]; setorder(ST, s)
ST[, `:=`(M0 = PV[.(c1, yr - 1L), M], R0 = PV[.(c1, yr - 1L), R])]; stopifnot(!anyNA(ST$M0))
## top five tied states of each initiator at year - 1
T5 <- E2[ST[, .(s, i = c1, year = yr - 1L)], on = .(i, year), nomatch = 0L][order(s, -w)][, head(.SD, 5L), by = s]
T5[, rank := seq_len(.N), by = s]
T5 <- merge(T5, PV[, .(k = ccode, year, Mp = M, Rp = R)], by = c("k", "year"), all.x = TRUE)   # explicit join (PV has its own year column)
T5 <- merge(T5, ST[, .(s, M0, R0)], by = "s"); T5 <- T5[is.finite(Mp)][order(s, -w)]; T5[, rank := seq_len(.N), by = s]
cat(sprintf("strata %d | with at least one tie %d | median ties kept %d | partner capability missing dropped %d\n",
            nrow(ST), uniqueN(T5$s), as.integer(median(T5[, .N, by = s]$N)), nrow(E2[ST[, .(s, i = c1, year = yr - 1L)], on = .(i, year), nomatch = 0L][order(s, -w)][, head(.SD, 5L), by = s]) - nrow(T5)))
top <- T5[rank == 1L, .(s, k, rho_log = Mp - M0, w_ip = w, R_gap = Rp - R0)]
P1 <- merge(ST[, .(s, c1, yr)], top, by = "s", all.x = TRUE)
P1[, has_partner := !is.na(k)]; P1[is.na(rho_log), `:=`(rho_log = -20, w_ip = 0, R_gap = 0)]   # no tie: partner worth nothing (coalition never pays)
## partner-target ties for the coalition-mode slots, in export row order
C2 <- X[alt == 2L, .(sid, c2)]; C2[, s := match(sid, st$sid)]; C2[, j := seq_len(.N), by = s]; stopifnot(C2[, .N, by = s][, all(N == 20L)])
C2 <- merge(C2, P1[, .(s, k, yr)], by = "s"); C2[, year := yr - 1L]
C2 <- merge(C2, unique(E2[, .(k = i, c2 = k, year, wpt = w)], by = c("k", "c2", "year")), by = c("k", "c2", "year"), all.x = TRUE)
C2[is.na(wpt), wpt := 0]; setorder(C2, s, j); stopifnot(nrow(C2) == 4232L * 20L)
C2[, tau := frank(wpt, ties.method = "average") / .N]; C2[!is.na(k) & k == c2, tau := 1]; C2[is.na(k), tau := 0.5]
stopifnot(nrow(C2) == 4232L * 20L, C2[, all(tau > 0 & tau <= 1)])
dir.create("sim/game/data", showWarnings = FALSE)
fwrite(P1[order(s), .(s, rho_log = round(rho_log, 6), w_ip = round(w_ip, 6), R_gap = round(R_gap, 6), has_partner)], "sim/game/data/s1_partner.csv.gz")
fwrite(C2[order(s, j), .(s, j, tau = round(tau, 6))], "sim/game/data/s1_partner_ties.csv.gz")
fwrite(T5[order(s, rank), .(s, rank, rho_log = round(Mp - M0, 6), w_ip = round(w, 6), R_gap = round(Rp - R0, 6))], "sim/game/data/s1_partner_top5.csv.gz")
r <- P1[has_partner == TRUE]
cat(sprintf("closest partner: capability ratio median %.2f (q10 %.2f, q90 %.2f) | share stronger than initiator %.2f | tie w median %.3f | partner tied to target (w>0) %.2f\n",
            median(exp(r$rho_log)), quantile(exp(r$rho_log), 0.1), quantile(exp(r$rho_log), 0.9), mean(r$rho_log > 0), median(r$w_ip), mean(C2$wpt > 0)))
## real joiners in the top five? (coalition-war strata: attack-side stage-2 joiners)
ONE <- as.data.table(readRDS(file.path(BD, "s2_oneshot_w1.rds")))
W <- X[alt == 2L & chosen == 1L, .(sid, clus = as.integer(clus))]; W[, s := match(sid, st$sid)]
J <- merge(W, ONE[y == "A", .(clus = dispnum, k = ccode)], by = "clus", allow.cartesian = TRUE)
J[, in_top5 := paste(s, k) %in% T5[, paste(s, k)]]; J[, is_top1 := paste(s, k) %in% top[, paste(s, k)]]
cat(sprintf("real attack-side joiners in coalition-war strata: %d | in initiator's top 5 %.2f | closest tie %.2f\n", nrow(J), mean(J$in_top5), mean(J$is_top1)))
cat("DUMP_PARTNERS_DONE\n")
