## tests/test_pairwise.R -- synthetic checks for R/lib/s2_pairwise.R (PI 2026-12-24 plan step 7):
##   (1) shape normalisation: b and c b (c > 0) have the same shape, -b does not; sigma is the grid sd of u; Jacobian matches numeric
##   (2) pair_map: a zero difference is never significant; simultaneous critical value >= 1.96; map est = X d
##   (3) within-model pair Wald: equals the hand-computed statistic
##   (4) stacked dispute covariance: two models with INDEPENDENT dispute shocks give near-zero cross-covariance; a SHARED dispute shock gives a
##       positive cross-covariance of the two slopes; both agree with a dispute bootstrap; V11, V22 equal the fits' own dispute-clustered V
##   (5) cap helpers: s1_cap_gaps caps at the 1 / 99 percentiles and rebuilds squares, products and role columns
## Run: Rscript tests/test_pairwise.R   (from the repo root)
suppressPackageStartupMessages({ library(data.table); library(survival) })
source("R/lib/s2.R"); source("R/lib/s2_fit.R"); source("R/lib/sry.R"); source("R/lib/s2_cell.R"); source("R/lib/s2_pairwise.R")
set.seed(123); W_REF <- 1L
ok <- function(cond, msg) { if (!isTRUE(cond)) stop("FAIL: ", msg); cat("ok:", msg, "\n") }

## 1. shapes
G <- PAIR_GRID(); Q <- pair_Q(G); b <- c(0.5, -0.2, 1, 0.1, -0.4)
s <- shape_of(b, Q); u <- drop(pair_X(G) %*% b); ok(abs(s$sigma - sqrt(mean((u - mean(u))^2))) < 1e-12, "sigma = population sd of u over the grid")
ok(max(abs(shape_of(3 * b, Q)$h - s$h)) < 1e-12, "b and 3b have the same shape")
ok(max(abs(shape_of(-b, Q)$h + s$h)) < 1e-12, "-b has the opposite shape")
Jn <- sapply(1:5, function(k) { e <- replace(numeric(5), k, 1e-6); (shape_of(b + e, Q)$h - shape_of(b - e, Q)$h) / 2e-6 })
ok(max(abs(Jn - s$J)) < 1e-6, "shape Jacobian equals the numeric derivative")
x <- pair_cross(b, 2 * b, diag(10) * 0.01, "t"); ok(x$tests[axis == "shape", est] < 1e-6 & x$tests[axis == "shape", se] == 4, "proportional surfaces: shape statistic 0 on 4 df")
ok(abs(x$tests[axis == "c_hat", est] - 0.5) < 1e-4, "c_hat recovers the scale (b1 = 0.5 b2)")
x <- pair_cross(b, -b, diag(10) * 0.01, "t"); ok(x$tests[axis == "shape", est] > 10 & x$tests[axis == "c_neg_better", est] == 1, "opposite shapes: large statistic, negative c fits better")
## size under H0 with a precise b1 and a noisy b2 (the main model's situation): rejection rate near 5%
set.seed(123); V0 <- diag(c(rep(0.01, 5), rep(0.5, 5))); rej <- mean(replicate(400, { e <- MASS::mvrnorm(1, rep(0, 10), V0); pair_cross(b + e[1:5], 2 * b + e[6:10], V0, "t")$tests[axis == "shape", pchisq(est, 4, lower.tail = FALSE)] < 0.05 }))
ok(abs(rej - 0.05) < 0.035, sprintf("shape test size %.3f near 0.05 under H0 (precise b1, noisy b2)", rej))

## 2. maps
S <- diag(5) * 0.04; m0 <- pair_map(rep(0, 5), S); ok(!any(m0$sig_point | m0$sig_simul), "zero difference: no grid point significant")
ok(m0$crit_simul[1] >= qnorm(0.975), sprintf("simultaneous critical value %.2f >= 1.96", m0$crit_simul[1]))
m1 <- pair_map(b, S); ok(max(abs(m1$est - drop(pair_X(G) %*% b))) < 1e-12, "map estimate = X d")
ok(all(m1[sig_simul == TRUE, sig_point]), "simultaneous significance implies pointwise")

## 3. within-model Wald
nm <- c(paste0(SURF5, "_bil"), paste0(SURF5, "_coal")); bb <- setNames(c(b, b + c(0.3, 0, 0, 0, -0.5)), nm); V <- diag(10) * 0.02; dimnames(V) <- list(nm, nm)
pw <- s1_pairs(bb, V, c("bil", "coal"))$tests; d <- bb[6:10] - bb[1:5]; Sd <- diag(5) * 0.04
ok(abs(pw[stage == "S1PW" & axis == "whole", est] - sum(d^2 / 0.04)) < 1e-9, "whole-surface pair Wald = d' S^-1 d")
ok(abs(pw[stage == "S1P" & axis == "int", est] - (-0.5)) < 1e-12, "interaction difference")

## 4. stacked covariance (stage 1 clogit via coxph, stage 2 MNL via fit_mnl), dispute shocks independent or shared
sim <- function(shared, nd = 300) {
  u1 <- rnorm(nd, 0, 0.8); u2 <- if (shared) u1 else rnorm(nd, 0, 0.8)
  S1 <- rbindlist(lapply(1:nd, function(d) { x <- rnorm(8); p <- exp((1 + u1[d]) * x); data.table(disp = d, ev = d, x = x, chosen = as.integer(seq_along(x) == sample.int(8, 1, prob = p)), w = 1) }))
  S2 <- rbindlist(lapply(1:nd, function(d) { x <- rnorm(15); uA <- -2 + (0.8 + u2[d]) * x; uB <- -2.5 + 0.5 * x
    P <- cbind(1, exp(uA), exp(uB)); P <- P / rowSums(P); y <- apply(P, 1, function(p) sample(c("out", "A", "B"), 1, prob = p))
    data.table(dispnum = d, ccode = sample.int(400, 15), x = x, y = y) }))
  list(S1 = S1, S2 = S2) }
fit2 <- function(S, w1 = NULL) { S1 <- S$S1; S2 <- S$S2
  m <- coxph(Surv(rep(1, nrow(S1)), chosen) ~ x + strata(ev), data = S1, method = "breslow", weights = S1$w)
  f <- fit_mnl(S2, list(A = "x", B = "x"), "t", vc = TRUE, avail = function(X, a) matrix(TRUE, nrow(X), length(a), dimnames = list(NULL, a)))
  list(m = m, f = f) }
for (shared in c(FALSE, TRUE)) {
  S <- sim(shared); F <- fit2(S); I1 <- s1_infl(F$m, S$S1$disp); I2 <- s2_infl(F$f); VS <- stack_cov(I1, I2)
  v11 <- VS["x", "x"]; v22 <- VS["A:x", "A:x"]; v12 <- VS["x", "A:x"]
  ok(abs(v11 - s1_vc1w(F$m, S$S1$disp)[1, 1]) < 1e-10, "stacked V11 = stage-1 dispute-clustered variance")
  f2V <- { Sc <- F$f$scores_disp; Hi <- F$f$Hinv; Vd <- Hi %*% crossprod(Sc) %*% Hi / outer(F$f$pscale, F$f$pscale); dimnames(Vd) <- list(names(F$f$b), names(F$f$b)); Vd }
  ok(abs(v22 - f2V["A:x", "A:x"]) < 1e-10, "stacked V22 = stage-2 dispute-clustered variance")
  ## dispute bootstrap (400 draws) of the two slopes; tolerance 3 / sqrt(400) = 0.15 on the correlation
  NBS <- 400L; BS <- t(replicate(NBS, { ix <- data.table(d0 = sample.int(300, 300, replace = TRUE), dn = 1:300)
    S1b <- S$S1[ix, on = .(disp = d0), allow.cartesian = TRUE][, `:=`(ev = dn, disp = dn)]; S2b <- S$S2[ix, on = .(dispnum = d0), allow.cartesian = TRUE][, dispnum := dn]
    Fb <- fit2(list(S1 = S1b, S2 = S2b)); c(coef(Fb$m)[["x"]], Fb$f$b[["A:x"]]) }))
  cb <- cov(BS)[1, 2]; rho <- v12 / sqrt(v11 * v22); rhob <- cor(BS)[1, 2]
  cat(sprintf("  shared=%s: stacked corr %.3f, bootstrap corr %.3f (v12 %.4f, boot %.4f)\n", shared, rho, rhob, v12, cb))
  tol <- 3 / sqrt(NBS)
  if (!shared) ok(abs(rho) < tol & abs(rhob - rho) < tol, "independent shocks: stacked cross-correlation near 0 and within bootstrap noise of the bootstrap's")
  if (shared) ok(rho > tol & abs(rho - rhob) < tol, "shared shock: positive stacked cross-correlation, within bootstrap noise of the bootstrap's")
}

## 5. caps
D <- data.table(ev_id = 1:1000, type = rep(0:1, 500), dM = c(rnorm(990), rep(30, 10)), dR = rnorm(1000))
D[, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]; Dc <- s1_cap_gaps(D, c("bil", "coal")); q <- quantile(D$dM, c(.01, .99))
ok(max(Dc$dM) <= q[[2]] + 1e-12 & min(Dc$dM) >= q[[1]] - 1e-12, "dM capped at its 1st / 99th percentiles")
ok(max(abs(Dc$dMR - Dc$dM * Dc$dR)) < 1e-12 & max(abs(Dc$dM2_coal - Dc$dM^2 * (Dc$type == 1))) < 1e-12, "squares, products and role columns rebuilt after the cap")
ok(identical(D$dM[995], 30), "s1_cap_gaps does not modify its input")
## 6. GPT G-052 / G-053: global minimum over c and boundary handling
set.seed(123)
for (rep in 1:200) { V <- crossprod(matrix(rnorm(100), 10)) / 10; b2 <- rnorm(5); b1 <- runif(1, 0.1, 5) * b2 + rnorm(5, sd = 0.7)
  x <- pair_cross(b1, b2, V, "t"); T <- x$tests[axis == "shape", est]
  Om <- function(c) { O <- V[1:5, 1:5] + c^2 * V[6:10, 6:10] - c * (V[1:5, 6:10] + t(V[1:5, 6:10])); (O + t(O)) / 2 }
  dense <- min(vapply(exp(seq(-12, 12, by = 0.002)), function(c) { D <- b1 - c * b2; drop(t(D) %*% solve(Om(c), D)) }, 0))
  if (T > dense + 1e-6) stop("FAIL: pair_cross missed the global minimum (", T, " vs ", dense, ")") }
ok(TRUE, "pair_cross finds the global minimum over c on 200 random fixtures (dense-grid check)")
V <- diag(c(rep(0.01, 5), rep(100, 5))); xb <- pair_cross(c(1, 0, 0, 0, 0), c(0, 1, 0, 0, 0), V, "flat")   # imprecise joiner surface: T falls as c grows
ok(xb$tests[axis == "c_boundary", est] == 1 && is.na(xb$tests[axis == "shape", se]), "upper boundary flagged; no df, so no regular p-value")
V <- diag(10) * 0.01; xl <- pair_cross(c(1, -1, 0.5, 0, 0.2), -c(1, -1, 0.5, 0, 0.2), V, "opposite")   # opposite shapes: best positive c -> 0
ok(xl$tests[axis == "c_boundary", est] == -1 && is.na(xl$tests[axis == "shape", se]), "lower boundary flagged; no df, so no regular p-value")
x0 <- pair_cross(c(1, -1, 0.5, 0, 0.2), 0.5 * c(1, -1, 0.5, 0, 0.2), V, "prop")
ok(x0$tests[axis == "c_boundary", est] == 0 && x0$tests[axis == "shape", se] == 4, "interior solution keeps 4 df")
cat("ALL PAIRWISE TESTS PASSED\n")
