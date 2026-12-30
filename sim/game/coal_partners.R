## sim/game/coal_partners.R -- Dec 29 2026 (Jared): who joins a coalition attacker's side, and are partners stronger than the attacker?
## Main 1/n frame (fatal MIDs, w1, BOOKraw). Coalition strata from the Bayes export (clus = dispnum, checked). Partners = stage-2 joiners of the
## attacker's side (s2_oneshot_w1 y == A; side A is the initiator side by construction, R/lib/s2.R side_rel); co-originators (y == orig) are counted separately because
## their side is not recorded there. Capability M and centrality R from s2_surface_inputs PV at year - 1 (the same lag as Mi in the export).
suppressMessages(library(data.table)); set.seed(123); S_M <- 3.2682
BD <- "output_full/stage2/builds/w1_fmid"
ONE <- as.data.table(readRDS(file.path(BD, "s2_oneshot_w1.rds"))); D <- as.data.table(readRDS(file.path(BD, "s2_disputes.rds")))
PV <- as.data.table(readRDS(file.path(BD, "s2_surface_inputs.rds"))$PV); setkey(PV, ccode, year)
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X); W <- X[alt == 2L & chosen == 1L]
stopifnot(all(W$clus %in% D$dispnum))
W[, n := .N, by = clus]; W[, top := Mi_coal == max(Mi_coal), by = clus]
W[, g := fifelse(n == 1L, "single starter", fifelse(top, "strongest of several", "weaker co-starter"))]
W[, `:=`(M0 = PV[.(c1, yr - 1L), M], R0 = PV[.(c1, yr - 1L), R], Mt = PV[.(c2, yr - 1L), M])]
cat(sprintf("check: export Mi vs PV M (max abs diff) %.2e | missing %d\n", max(abs(W$Mi_coal - W$M0), na.rm = TRUE), sum(is.na(W$M0))))
## same-side co-originators from the participant spells (side 0/1, init_side 0/1; same side as the initiator = side A, R/lib/s2.R)
PS <- as.data.table(readRDS(file.path(BD, "s2_participant_spells.rds"))); cat("spell cols:", paste(names(PS), collapse = " "), "\n")
stopifnot(all(c("dispnum", "ccode", "side", "orig") %in% names(PS)))
PS <- merge(PS, D[, .(dispnum, init_side)], by = "dispnum"); PS[, sideA := side == init_side]
rows <- list()
for (i in seq_len(nrow(W))) {
  w <- W[i]; P <- ONE[dispnum == w$clus & ccode != w$c1 & ccode != w$c2]
  J <- P[y == "A"]; O <- unique(PS[dispnum == w$clus & orig == 1L & sideA & ccode != w$c1 & !ccode %in% W[clus == w$clus, c1], .(ccode)])
  om <- PV[.(O$ccode, w$yr - 1L), M]
  pm <- PV[.(J$ccode, w$yr - 1L), M]; pr <- PV[.(J$ccode, w$yr - 1L), R]
  rows[[i]] <- data.table(sid = w$sid, g = w$g, wt = w$wt, n_join = nrow(J), n_orig_other = nrow(O),
    first_month = if (nrow(J)) min(J$m_event) else NA_real_,
    best_partner_minus_init = if (nrow(J)) (max(pm, na.rm = TRUE) - w$M0) / S_M else NA_real_,
    best_partner_minus_target = if (nrow(J)) (max(pm, na.rm = TRUE) - w$Mt) / S_M else NA_real_,
    first_partner_minus_init = if (nrow(J)) (pm[which.min(J$m_event)] - w$M0) / S_M else NA_real_,
    best_partner_R_minus_init = if (nrow(J)) (max(pr, na.rm = TRUE) - w$R0) else NA_real_,
    best_coorig_minus_init = if (nrow(O) && any(is.finite(om))) (max(om, na.rm = TRUE) - w$M0) / S_M else NA_real_,
    init_minus_target = (w$M0 - w$Mt) / S_M)
}
Rr <- rbindlist(rows); fwrite(Rr, "sim/game/data/coal_partners.csv")
f <- function(x, w) { ok <- is.finite(x); if (!any(ok)) NA_real_ else round(weighted.mean(x[ok], w[ok]), 2) }
S <- Rr[, .(strata = .N, with_joiner = sum(n_join > 0), with_sameside_coorig = sum(n_orig_other > 0),
            first_month_med = median(first_month, na.rm = TRUE),
            best_partner_vs_init_SD = f(best_partner_minus_init, wt), share_partner_stronger = f(as.numeric(best_partner_minus_init > 0), wt),
            first_partner_vs_init_SD = f(first_partner_minus_init, wt), best_partner_vs_target_SD = f(best_partner_minus_target, wt),
            coorig_vs_init_SD = f(best_coorig_minus_init, wt), share_coorig_stronger = f(as.numeric(best_coorig_minus_init > 0), wt),
            init_vs_target_SD = f(init_minus_target, wt)), by = g]
print(S)
