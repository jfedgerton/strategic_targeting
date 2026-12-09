## review/tests/test_N007_boot_refits.R -- finding N-007 (decision: option 1, user 2026-12-09; also resolves N-005). In --mode=boot of
## R/loo_theta.R an invalid leave-out stage-1 refit is retried once (iter.max 100, warm start from the draw's full stage-1 coefficients);
## if still invalid, that dispute is dropped from the full AND loo columns of that draw (paired); a draw fails only if its full stage-1 fit fails.
## Run from the repo root: Rscript review/tests/test_N007_boot_refits.R
## (a) a refit the retry fixes keeps the dispute; (b) one it cannot fix drops the dispute from all four columns, counted in the draw row;
## (c) a failed full fit still fails the draw (no refits run, all columns NA); (d) the retry fit with iter.max = 50 and no init returns exactly
## the coefficients of R/lib/s2_cell.R s1_fit_fe (synthetic case, and the real w1 fmid stage-1 data, which must be present: no silent skip);
## plus the warm-start vector rule, the iteration-limit rule at the new limit, and the drop summary. Expected values are written out by hand.
suppressPackageStartupMessages({ library(data.table); library(survival) })
source("review/tests/p001_load.R")
H <- p001_helpers(c("parse_dn", "refit_of", "align_of", "anchor_shift", "fixanch_b", "reb3b_b",
                    "warm_init", "s1_fit_fe_iter", "boot_refit", "boot_pair", "boot_draw", "boot_row", "boot_drop_summary"))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))   # s1_fit_fe, s1_terms (s1_fit_fe_iter uses s1_terms)
ok <- TRUE; chk <- function(cond, msg) if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); ok <<- FALSE }

## ---------------- (a), (b): stubbed stage-1 fits, real refit_of / align_of ----------------
## chosen events (as test_P001_fixanch): a 4 (ev 1-4), b 2 (5-6), c 3 (7-9), x 5 (10-14), z 3 (15-17); disputes 10 (ev 1), 20 (ev 7), 30 (ev 10)
CH <- data.table(ev_id = 1:17, c2 = c(rep("a", 4), rep("b", 2), rep("c", 3), rep("x", 5), rep("z", 3)),
                 dispnums = c("10", "11", "12", "13", "14", "15", "20", "16", "17", "30", rep("18", 4), rep("19", 3)))
CH[, dl := H$parse_dn(dispnums)]; D <- copy(CH)[, chosen := 1L]
REP <- c("a", "b", "c", "x", "z"); lf <- log(c(a = 4, b = 2, c = 3, x = 5, z = 3)); bstar <- lf - mean(lf)
TSl <- list("10" = "a", "20" = "c", "30" = "x"); drops <- list("10" = 1L, "20" = 7L, "30" = 10L); REFD <- c(10L, 20L, 30L); INF <- c(10L, 20L, 30L)
e_stub <- function(Dx) { n <- table(Dx[chosen == 1L, c2]); setNames(log(as.numeric(n)), names(n)) }
## first attempt: invalid whenever dispute 10's or 20's event is missing (i.e. in their leave-out refits)
fit1 <- function(Dx) { if (!1L %in% Dx$ev_id || !7L %in% Dx$ev_id) stop("stage-1 fit invalid: Loglik converged before variable 3"); e_stub(Dx) }
C0 <- c(dM_bil = 0.3, tfeb = -0.2)                                   # the draw's full stage-1 coefficients (stub)
seen_c0 <- list()
fit2_of <- function(c0) function(Dx) { seen_c0[[length(seen_c0) + 1L]] <<- c0
  if (!7L %in% Dx$ev_id) stop("stage-1 fit invalid: Ran out of iterations and did not converge; iteration limit"); e_stub(Dx) }   # rescues 10, not 20
r10 <- H$boot_refit(drops[["10"]], TSl[["10"]], D, bstar, fit1, fit2_of(C0), CH, REP)
r20 <- H$boot_refit(drops[["20"]], TSl[["20"]], D, bstar, fit1, fit2_of(C0), CH, REP)
r30 <- H$boot_refit(drops[["30"]], TSl[["30"]], D, bstar, fit1, fit2_of(C0), CH, REP)
chk(identical(r10$status, "retried_ok") && is.finite(r10$bbar), "(a) dispute 10: invalid first refit fixed by the retry must be kept (status retried_ok, finite bbar)")
## hand value for d = 10 (target a, 3 choices left; anchor set {b, x, z}): b(a) = log 3 - mean(log(2, 5, 3)) + mean(b*[b, x, z])
exp10 <- log(3) - mean(log(c(2, 5, 3))) + mean(bstar[c("b", "x", "z")])
chk(isTRUE(all.equal(r10$bbar, exp10, tolerance = 1e-12)), sprintf("(a) retried bbar of 10 = %.6f, expected %.6f", r10$bbar, exp10))
chk(identical(r20$status, "dropped") && is.na(r20$bbar) && grepl("iteration limit", r20$err2) && grepl("Loglik converged", r20$err1), "(b) dispute 20: retry still invalid -> status dropped with both errors recorded")
chk(identical(r30$status, "ok") && is.na(r30$err1), "a refit valid at the first attempt is not retried")
chk(length(seen_c0) == 2L && all(vapply(seen_c0, identical, TRUE, C0)), "the retry is called exactly for the two invalid refits and receives the draw's full coefficients")
## a failure that is not a stage-1 fit failure (alignment) is not retried and drops the dispute
fit_ok <- function(Dx) e_stub(Dx)
rA <- H$boot_refit(drops[["30"]], c("x", "q"), D, bstar, fit_ok, function(Dx) stop("retry must not be called"), CH, c(REP, "q"))
chk(identical(rA$status, "dropped") && grepl("no retry", rA$err2), "an alignment error is not retried; the dispute is dropped")

## the whole draw through boot_draw / boot_row with these refits
DISPd <- c(10L, 20L, 30L, 40L)                                       # 40: a dispute without a leave-out refit (no stage-1 events)
bbar_full_of <- function(e0) data.table(dispnum = DISPd, bbar = c(0.1, 0.2, 0.3, 0.4))
fq_seen <- list(); fq <- function(bt) { fq_seen[[length(fq_seen) + 1L]] <<- sort(bt$dispnum); c(sum(bt$bbar), nrow(bt), 0) }
run_refits <- function(e0) lapply(REFD, function(d) c(list(d = d), H$boot_refit(drops[[as.character(d)]], TSl[[as.character(d)]], D, bstar, fit1, fit2_of(e0$coef), CH, REP)))
seen_c0 <- list()
res <- H$boot_draw(D, function(Dx) list(e = e_stub(Dx), coef = C0), run_refits, bbar_full_of, INF, fq)
COLS <- c("full511", "loo511", "full457", "loo457"); QL3 <- c("A:theta", "B:theta", "O:theta")
row <- H$boot_row(7L, res, 1.5, NA_real_, COLS, QL3)
chk(isTRUE(row$full_fit_ok), "draw with refit failures but a valid full fit is not a failed draw")
chk(identical(row$n_refit_fail_first, 2L) && identical(row$n_retry_ok, 1L) && identical(row$n_dropped, 1L) && identical(row$dropped_disp, "20"),
    sprintf("(b) counts: first-attempt failures %s (2), retried ok %s (1), dropped %s (1), ids '%s' ('20')", row$n_refit_fail_first, row$n_retry_ok, row$n_dropped, row$dropped_disp))
for (cc in COLS) chk(identical(res$P$cols[[cc]][, sort(dispnum)], c(10L, 30L, if (!grepl("457", cc)) 40L)), paste("(b) column", cc, "must hold every dispute except the dropped 20 (457: also not 40)"))
chk(length(fq_seen) == 4L && !any(vapply(fq_seen, function(v) 20L %in% v, TRUE)), "(b) no stage-2 fit of the draw sees the dropped dispute")
chk(identical(c(row$n_disp_full511, row$n_disp_loo511, row$n_disp_full457, row$n_disp_loo457), c(3L, 3L, 2L, 2L)), "(b) n_disputes per column 3 / 3 / 2 / 2")
## full column keeps the full bbar, loo column the leave-out bbar (10 retried, 30 first attempt, 40 unchanged)
exp30 <- log(4) - mean(log(c(4, 2, 3, 3))) + mean(bstar[c("a", "b", "c", "z")])
chk(isTRUE(all.equal(res$P$cols$loo511[order(dispnum), bbar], c(exp10, exp30, 0.4), tolerance = 1e-12)), "loo511 bbar: 10 retried, 30 first attempt, 40 = full")
chk(identical(res$P$cols$full511[order(dispnum), bbar], c(0.1, 0.3, 0.4)), "full511 bbar: the full-fit values of 10, 30, 40")
chk(isTRUE(all.equal(row[["full511:A:theta"]], 0.8)) && isTRUE(all.equal(row[["loo511:B:theta"]], 3)), "theta columns come from the paired fits")
## N-005: the full and loo columns rest on the same disputes even if a full bbar is not finite (unpaired disputes are left out of both, counted)
bf2 <- function(e0) data.table(dispnum = DISPd, bbar = c(0.1, 0.2, NA, 0.4))   # 30: full bbar not finite, loo bbar finite
res2 <- H$boot_draw(D, function(Dx) list(e = e_stub(Dx), coef = C0), run_refits, bf2, INF, fq); row2 <- H$boot_row(8L, res2, 1, NA_real_, COLS, QL3)
chk(identical(res2$P$cols$full511$dispnum, res2$P$cols$loo511$dispnum) && identical(res2$P$cols$full457$dispnum, res2$P$cols$loo457$dispnum), "N-005: full and loo dispute sets identical")
chk(identical(row2$n_unpaired, 1L) && identical(row2$n_disp_full511, 2L), "N-005: a dispute finite in only one column is counted as unpaired and left out of both")

## ---------------- (c) a failed full fit still fails the draw ----------------
called <- FALSE
res3 <- H$boot_draw(D, function(Dx) stop("stage-1 fit invalid: iteration limit"), function(e0) { called <<- TRUE; list() }, bbar_full_of, INF, fq)
row3 <- H$boot_row(9L, res3, 1, NA_real_, COLS, QL3)
chk(identical(row3$full_fit_ok, FALSE) && !called, "(c) a failed full fit fails the draw and runs no leave-out refits")
chk(all(is.na(unlist(row3[as.vector(outer(COLS, QL3, paste, sep = ":"))]))), "(c) every theta column of a failed draw is NA")
chk(is.na(row3$n_dropped) && is.na(row3$dropped_disp), "(c) a failed draw records no refit counts")
## rows bind into the checkpoint table
DRt <- rbindlist(list(as.data.table(row), as.data.table(row2), as.data.table(row3)), fill = TRUE)
chk(is.character(DRt$dropped_disp), "dropped_disp is character")

## ---------------- drop summary over draws ----------------
DRs <- data.table(draw = 1:5, full_fit_ok = c(TRUE, TRUE, TRUE, FALSE, TRUE), n_refit_fail_first = c(1L, 0L, 3L, NA, 2L), n_retry_ok = c(0L, 0L, 1L, NA, 1L),
                  n_dropped = c(1L, 0L, 2L, NA, 1L), dropped_disp = c("1269", "", "1074;1269", NA, "4054"))
S <- H$boot_drop_summary(DRs)
chk(S$n_first_fail == 6L && S$n_retry_ok == 2L && S$n_dropped == 4L && S$n_draws_drop == 3L && S$max_drop == 2L && S$n_full_fail == 1L,
    sprintf("summary totals: first %s (6), rescued %s (2), dropped %s (4), draws with a drop %s (3), max %s (2), full-fit failures %s (1)",
            S$n_first_fail, S$n_retry_ok, S$n_dropped, S$n_draws_drop, S$max_drop, S$n_full_fail))
chk(identical(S$top, "1269 (2); 1074 (1); 4054 (1)"), paste("most-dropped disputes:", S$top))

## ---------------- (d) retry fit equals s1_fit_fe at iter.max 50 without init; warm start; iteration limit ----------------
chk(identical(H$warm_init(c("dM_bil", "tfeb", "tfeq", "z1"), c(tfeb = -0.2, dM_bil = 0.3, tfegone = 9)), c(dM_bil = 0.3, tfeb = -0.2, tfeq = 0, z1 = 0)),
    "warm_init: matched by name, coefficients absent from the full fit 0, full-fit levels absent from the leave-out fit dropped")
set.seed(123)
dump_s <- list(roles = c("bil", "coal"), Z_cols = c("z1", "z2"))
nev <- 400L; tg <- as.character(101:115); fe <- setNames(seq(-1, 1, length.out = length(tg)), tg)
Ds <- rbindlist(lapply(seq_len(nev), function(i) { k <- sample(4:7, 1); cand <- sample(tg, k); ty <- rbinom(1, 1, 0.4)
  x <- matrix(rnorm(k * 5), k); z <- matrix(rnorm(k * 2), k); eta <- fe[cand] + 0.5 * x[, 1] - 0.3 * x[, 3] + 0.4 * z[, 1]
  ch <- sample.int(k, 1, prob = exp(eta)); dt <- data.table(ev_id = i, c2 = as.integer(cand), chosen = as.integer(seq_len(k) == ch), w = rexp(1), type = ty, z1 = z[, 1], z2 = z[, 2])
  for (j in 1:5) for (g in 0:1) dt[, paste0(c("dM", "dM2", "dR", "dR2", "dMR")[j], "_", dump_s$roles[g + 1]) := x[, j] * (ty == g)]
  dt }))
ref_s <- names(sort(table(as.character(Ds[chosen == 1L, c2])), decreasing = TRUE))
a0 <- s1_fit_fe(Ds, dump_s, ref_s); a1 <- H$s1_fit_fe_iter(Ds, dump_s, ref_s, iter_max = 50L, init = NULL)
chk(identical(coef(a0$m), coef(a1$m)) && identical(a0$m$iter, a1$m$iter) && identical(a0$m$loglik, a1$m$loglik), "(d) synthetic: iter.max 50, no init: coefficients identical to s1_fit_fe")
chk(identical(levels(a0$dd$tfe), levels(a1$dd$tfe)) && identical(nrow(a0$dd), nrow(a1$dd)), "(d) synthetic: same fit rows and FE levels")
## warm start from the converged fit converges to the same estimate within tolerance, in fewer iterations
a2 <- H$s1_fit_fe_iter(Ds, dump_s, ref_s, iter_max = 100L, init = coef(a0$m))
chk(isTRUE(all.equal(coef(a2$m), coef(a0$m), tolerance = 1e-6)) && a2$m$iter <= a0$m$iter, "warm start from the solution returns the same solution")
## a leave-out sample whose reference level differs: init built by name, still the cold-start solution
Dl <- Ds[!c2 %in% as.integer(ref_s[1])]; Dl <- Dl[Dl[, .(k = .N, s = sum(chosen)), by = ev_id][k > 1L & s == 1L], on = "ev_id"]
l0 <- s1_fit_fe(Dl, dump_s, ref_s); l2 <- H$s1_fit_fe_iter(Dl, dump_s, ref_s, iter_max = 100L, init = coef(a0$m))
chk(isTRUE(all.equal(coef(l2$m), coef(l0$m), tolerance = 1e-6)), "warm start with a changed reference level converges to the cold-start leave-out solution")
## iteration limit is enforced at the limit given (validity policy unchanged)
e3 <- tryCatch(H$s1_fit_fe_iter(Ds, dump_s, ref_s, iter_max = 2L), error = function(e) conditionMessage(e))
chk(is.character(e3) && grepl("^stage-1 fit invalid", e3) && grepl("iteration limit", e3), paste("iteration limit at iter_max = 2 must make the fit invalid:", e3))
## real data (must be present)
dumpf <- "output_init/dumps/long_init_bon_w1d_relyear_fmid.rds"; posf <- "output_init/positions/positions_core_BOOKraw_ptadesta.rds"; spec <- "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"
if (!file.exists(dumpf) || !file.exists(posf)) stop("FAIL: real-data inputs missing (", dumpf, ", ", posf, "); this check must not be skipped silently")
dump <- readRDS(dumpf); pz <- readRDS(posf); key <- as.data.table(pz$key); Dr <- s1_prepare(dump, key, pz$R[, spec])
ref_r <- names(sort(table(as.character(Dr[chosen == 1L, c2])), decreasing = TRUE))
set.seed(123); Dr[, w := w * rexp(1), by = disp]                     # a reweighted (bootstrap-like) sample
r0 <- s1_fit_fe(Dr, dump, ref_r); r1 <- H$s1_fit_fe_iter(Dr, dump, ref_r, iter_max = 50L, init = NULL)
chk(identical(coef(r0$m), coef(r1$m)) && identical(r0$m$iter, r1$m$iter), "(d) real w1 fmid data: iter.max 50, no init: coefficients identical to s1_fit_fe")
cat(sprintf("real-data equivalence: %d coefficients, %d iterations, max |diff| %.1e\n", length(coef(r0$m)), r0$m$iter, max(abs(coef(r0$m) - coef(r1$m)))))
if (!ok) stop("test_N007_boot_refits: FAILED")
cat("test_N007_boot_refits: PASS\n")
