## bayes/realized/power_checks.R -- Dec 29 2026 (PI: "Let's see those checks"). Does initiator power drive the coalition - solo targeting contrast?
## Data: the main 1/n staying-out export (bayes/out_fp_fmid/s1_export.rds: lead1n, tie each, window 1, fmid, BOOKraw, rivalry on; 20 sampled
## targets per mode with the log(J/K) offset). Base model = the export's own fit (surface + dyadic controls + initiator terms, weights wt).
##   Check 1: add each surface term x the initiator's capability (Mi, centred at the war-decision median), by mode. Contrasts coal - solo are then
##            read at the SAME initiator capability: the median solo initiator, the median coalition initiator, and the median war decision.
##   Check 2: support, the share of each mode's candidate targets that are stronger than the initiator.
## SEs: three-way clustered (initiator, dispute, target), as the main fit. Tests one-sided in the predicted direction (contrast > 0), as settled.
suppressPackageStartupMessages({ library(data.table); library(survival) })
source("config/settled.R")
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X)
stopifnot(identical(e$spec, SETTLED$spec), identical(e$opts$costart_weight, SETTLED$costart_weight), identical(e$opts$tie, SETTLED$tie))
cat(sprintf("export %s | %d rows, %d strata | weights %s\n", e$dump, nrow(X), uniqueN(X$sid), paste(names(table(round(X$wt, 3))), collapse = " ")))
X[, tt := 1]
vc3 <- function(m, dd) { cl <- function(g) { Dd <- rowsum(residuals(m, type = "dfbeta", weighted = TRUE), g, reorder = FALSE); crossprod(Dd) }
  V <- cl(dd$init) + cl(dd$disp) + cl(dd$c2) - cl(paste(dd$init, dd$disp)) - cl(paste(dd$init, dd$c2)) - cl(paste(dd$disp, dd$c2)) + cl(paste(dd$init, dd$disp, dd$c2))
  ev <- eigen(V, symmetric = TRUE); if (any(ev$values < 0)) V <- ev$vectors %*% diag(pmax(ev$values, 0)) %*% t(ev$vectors)
  dimnames(V) <- list(names(coef(m)), names(coef(m))); V }
fitx <- function(dat, terms) { f <- as.formula(paste("Surv(tt, chosen) ~", paste(terms, collapse = " + "), "+ offset(samp_off) + strata(sid)"))
  w_ <- character(0)
  m <- withCallingHandlers(coxph(f, data = dat, weights = wt, method = "breslow", control = coxph.control(iter.max = 300)),
                           warning = function(w) { w_ <<- c(w_, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (length(w_) || !all(is.finite(coef(m)))) cat("  WARNING:", paste(unique(w_), collapse = " | "), "\n")
  list(m = m, V = vc3(m, dat[, .(init = c1, disp = clus, c2 = c2)]), warn = length(w_) > 0) }
SURFN <- c("dM", "dM2", "dR", "dR2", "dMR")
PT <- list(stronger = c(-1, 1, 0, 0, 0), weaker = c(1, 1, 0, 0, 0), less_emb = c(0, 0, 1, 1, 0), more_emb = c(0, 0, -1, 1, 0),
           diag = c(-1, 1, 1, 1, -1))                                                    # (dM, dM^2, dR, dR^2, dM*dR) at each gap point
con <- function(b, V, a) { est <- sum(a * b[names(a)]); se <- sqrt(max(drop(t(a) %*% V[names(a), names(a)] %*% a), 0)); z <- est / se
  data.table(est = est, se = se, z = z, p_one = pnorm(-z)) }
contr <- function(b, V, suffix = "", at = NULL) rbindlist(lapply(names(PT), function(p) {
  a <- c(setNames(PT[[p]], paste0(SURFN, "_coal")), setNames(-PT[[p]], paste0(SURFN, "_bil")))
  if (!is.null(at)) a <- c(a, setNames(at * PT[[p]], paste0(SURFN, "_coal_xMi")), setNames(-at * PT[[p]], paste0(SURFN, "_bil_xMi")))
  cbind(data.table(point = p), con(b, V, a)) }))

## ---- initiator capability per stratum (Mi is constant within a stratum; 0 on the stay-out row) ----------------------------------------------
ST <- X[alt > 0L, .(Mi = max(fifelse(alt == 1L, Mi_bil, Mi_coal)), maj = max(fifelse(alt == 1L, maj_i_bil, maj_i_coal)),
                     mode = { ch <- alt[chosen == 1L]; if (length(ch)) ch[1] else 0L }), by = sid]
stopifnot(X[alt == 1L, uniqueN(Mi_bil), by = sid][, all(V1 == 1L)], X[alt == 2L, uniqueN(Mi_coal), by = sid][, all(V1 == 1L)])
mid <- ST[mode > 0L, median(Mi)]; mS <- ST[mode == 1L, median(Mi)] - mid; mC <- ST[mode == 2L, median(Mi)] - mid
cat(sprintf("initiator capability (Mi) medians: solo wars %.2f, coalition wars %.2f, all wars %.2f | major powers: solo %.0f%%, coalition %.0f%%\n",
            mS + mid, mC + mid, mid, 100 * ST[mode == 1L, mean(maj)], 100 * ST[mode == 2L, mean(maj)]))

BASE <- c(e$SURF, e$ZC, e$INIT)
## ---- base model (must match the export's own sampled-design fit) ---------------------------------------------------------------------------
F0 <- fitx(X, BASE); stopifnot(max(abs(coef(F0$m)[names(e$b_sampled)] - e$b_sampled)) < 1e-6)
R0 <- contr(coef(F0$m), F0$V)[, model := "Base (main 1/n)"]

## Dec 29 2026 (PI): no major/minor-power split.
## ---- check 1: surface x initiator capability ---------------------------------------------------------------------------------------------
X <- merge(X, ST[, .(sid, Mic = Mi - mid)], by = "sid", sort = FALSE)
for (g in c("bil", "coal")) for (v in SURFN) X[, paste0(v, "_", g, "_xMi") := get(paste0(v, "_", g)) * Mic]
INTX <- as.vector(outer(SURFN, c("bil", "coal"), function(v, g) paste0(v, "_", g, "_xMi")))
F1 <- fitx(X, c(BASE, INTX))
b1 <- coef(F1$m); W <- INTX; wald <- drop(t(b1[W]) %*% solve(F1$V[W, W]) %*% b1[W])
cat(sprintf("check 1: joint Wald test of the 10 surface x capability terms = %.1f on 10 df, p = %.3g\n", wald, pchisq(wald, 10, lower.tail = FALSE)))
R1 <- rbind(contr(b1, F1$V, at = mS)[, model := sprintf("Same capability: median solo initiator (Mi %.2f)", mS + mid)],
            contr(b1, F1$V, at = 0)[, model := sprintf("Same capability: median war decision (Mi %.2f)", mid)],
            contr(b1, F1$V, at = mC)[, model := sprintf("Same capability: median coalition initiator (Mi %.2f)", mC + mid)])
SL <- rbindlist(lapply(c("bil", "coal"), function(g) rbindlist(lapply(SURFN, function(v) { nm <- paste0(v, "_", g, "_xMi")
  data.table(mode = g, term = v, est = b1[nm], se = sqrt(F1$V[nm, nm])) }))))

## ---- check 3 (PI Dec 29): reach, the initiator's capability x distance and x contiguity (power changes what distance costs) -------------------
stopifnot(all(c("lcap", "contig") %in% e$ZC))
X[, `:=`(lcap_xMi = lcap * Mic, contig_xMi = contig * Mic)]                        # 0 on stay-out rows (lcap, contig are 0 there)
F3 <- fitx(X, c(BASE, "lcap_xMi", "contig_xMi")); b3 <- coef(F3$m)
RCH <- data.table(term = c("lcap", "lcap_xMi", "contig", "contig_xMi"), est = b3[c("lcap", "lcap_xMi", "contig", "contig_xMi")],
                  se = sqrt(diag(F3$V)[c("lcap", "lcap_xMi", "contig", "contig_xMi")]))
R3 <- contr(b3, F3$V)[, model := "Reach: + capability x distance, x contiguity"]
F4 <- fitx(X, c(BASE, "lcap_xMi", "contig_xMi", INTX)); b4 <- coef(F4$m)
R4 <- rbind(contr(b4, F4$V, at = mS)[, model := "Reach + surface x capability, at median solo initiator"],
            contr(b4, F4$V, at = mC)[, model := "Reach + surface x capability, at median coalition initiator"])

## ---- check 2: support ------------------------------------------------------------------------------------------------------------------------
SUP <- rbind(X[alt == 1L, .(mode = "solo", share_stronger = mean(dM_bil < 0), share_1sd_stronger = mean(dM_bil <= -1), rows = .N)],
             X[alt == 2L, .(mode = "coalition", share_stronger = mean(dM_coal < 0), share_1sd_stronger = mean(dM_coal <= -1), rows = .N)],
             X[alt == 1L & sid %in% ST[mode == 2L, sid], .(mode = "solo rows of coalition initiators", share_stronger = mean(dM_bil < 0), share_1sd_stronger = mean(dM_bil <= -1), rows = .N)],
             X[alt == 2L & sid %in% ST[mode == 2L, sid], .(mode = "coalition rows of coalition initiators", share_stronger = mean(dM_coal < 0), share_1sd_stronger = mean(dM_coal <= -1), rows = .N)])

OUT <- rbind(R0, R1, R3, R4)[, .(model, point, est = round(est, 3), se = round(se, 3), z = round(z, 2), p_one = signif(p_one, 3))]
dir.create("bayes/realized/out", showWarnings = FALSE)
fwrite(OUT, "bayes/realized/out/power_checks_contrasts.csv"); fwrite(SL, "bayes/realized/out/power_checks_slopes.csv"); fwrite(SUP, "bayes/realized/out/power_checks_support.csv")
options(width = 200); print(OUT[point %in% c("stronger", "less_emb", "diag")], row.names = FALSE); cat("\n"); print(SUP, row.names = FALSE); cat("\n")
print(SL[, .(mode, term, est = round(est, 3), se = round(se, 3))], row.names = FALSE)
print(RCH[, .(term, est = round(est, 3), se = round(se, 3), z = round(est / se, 2))], row.names = FALSE); fwrite(RCH, "bayes/realized/out/power_checks_reach.csv")
cat("POWER_CHECKS_DONE\n")
