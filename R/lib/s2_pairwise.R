## R/lib/s2_pairwise.R -- pairwise attack-surface comparisons (PI 2026-12-24: "I need to see whether the attack surfaces differ for each
## pairwise comparison, and where"). A surface is u(dM, dR) = b_dM dM + b_dM2 dM^2 + b_dR dR + b_dR2 dR^2 + b_dMR dM dR: the utility of a target
## (stage 1) or of joining a side (stage 2) at gaps (dM, dR) to it, relative to a peer (dM = dR = 0, where u = 0). Gaps: attacker / joiner minus
## the target / the side it would fight, at t - 1, in the stage's own scale units.
##   Within one model (same scale): stage 1 coal vs bil; stage 2 A vs B, A vs O, B vs O (A and O fight side B, B fights side A). Wald tests on the
##   coefficient difference (whole surface 5 df, curvature 3 df, interaction 1 df) and the interaction difference; difference map on the grid.
##   Across stages (initiator type x joiner type, 6 pairs): the two models' utilities are on different scales, so only SHAPES are compared:
##   shapes are equal iff b1 = c b2 with c > 0; minimum-distance test over c (4 df; pair_cross). The map shows the initiator surface minus the
##   rescaled joiner surface, divided by the initiator surface's spread over the grid, sigma(b) = sd over grid points of u (u = 0 at the peer point). Joint covariance of (b1, b2): dispute-level influence functions of the two fits stacked
##   (stage 1: coxph dfbeta summed by dispute; stage 2: MNL scores summed by dispute times the inverse Hessian), i.e. dispute-clustered for
##   V11, V22 and V12 alike.
##   Maps: on the grid dM, dR in -2..2 (step 0.25), the difference, its SE, z, pointwise significance (|z| > 1.96) and simultaneous significance
##   (|z| above the 95th percentile of max |z| over the grid under N(0, V); 10,000 draws, seed 123).
SURF5 <- c("dM", "dM2", "dR", "dR2", "dMR")
PAIR_GRID <- function(step = 0.25, lim = 2) { g <- CJ(dM = seq(-lim, lim, by = step), dR = seq(-lim, lim, by = step)); g[, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]; g[] }
pair_X <- function(G) as.matrix(G[, ..SURF5])
## coefficient names of one surface: stage 1 role r -> dM_r ...; stage 2 option al -> al:sA_dM ... (SURF_TERMS, R/lib/s2_fit.R)
s1_surf_names <- function(r) paste0(SURF5, "_", r)
s2_surf_names <- function(al) paste0(al, ":", SURF_TERMS[[al]], SURF5)
## Wald statistic d' S^+ d (generalised inverse; rank as df when asked)
wald_g <- function(d, S, rank = NULL) { e <- eigen((S + t(S)) / 2, symmetric = TRUE); tol <- max(e$values) * 1e-9
  k <- if (is.null(rank)) sum(e$values > tol) else rank; U <- e$vectors[, seq_len(k), drop = FALSE]; z <- drop(crossprod(U, d))
  c(stat = sum(z^2 / e$values[seq_len(k)]), df = k) }
## map of a linear difference a = A b-difference with covariance S (5 x 5): pointwise and simultaneous
pair_map <- function(dvec, S, G = PAIR_GRID(), nsim = 10000L, seed = 123L) { X <- pair_X(G); est <- drop(X %*% dvec); se <- sqrt(pmax(rowSums((X %*% S) * X), 0))
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL   # leave the caller's RNG stream untouched
  on.exit(if (is.null(old)) { if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()) } else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed); e <- eigen((S + t(S)) / 2, symmetric = TRUE); L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), length(e$values))
  Zs <- matrix(rnorm(nsim * ncol(L)), nsim) %*% t(L); T <- abs(Zs %*% t(X)) / rep(se, each = nsim); T[, se < 1e-12] <- 0
  crit <- quantile(apply(T, 1, max), 0.95, names = FALSE)
  out <- copy(G[, .(dM, dR)])[, `:=`(est = est, se = se, z = ifelse(se > 1e-12, est / se, 0))]
  out[, `:=`(sig_point = abs(z) > qnorm(0.975), sig_simul = abs(z) > crit, crit_simul = crit)][] }
pair_map_summary <- function(mp) mp[!(dM == 0 & dR == 0), .(share_sig_point = mean(sig_point), share_sig_simul = mean(sig_simul), share_pos_point = mean(sig_point & est > 0),
                                                         share_neg_point = mean(sig_point & est < 0), crit_simul = crit_simul[1])]
## within-model pair: coefficient vectors n1, n2 (names in b), one covariance V. Rows: whole / curvature / interaction Wald, the interaction difference.
pair_within <- function(b, V, n1, n2, lab, stage, map = FALSE, G = PAIR_GRID()) {
  if (!all(c(n1, n2) %in% names(b))) return(list(tests = data.table(stage = stage, alt = lab, axis = "missing", gap = NA_real_, est = NA_real_, se = NA_real_), map = NULL))
  A <- cbind(diag(5), -diag(5)); ix <- c(n1, n2); d <- drop(A %*% b[ix]); S <- A %*% V[ix, ix] %*% t(A); names(d) <- SURF5; dimnames(S) <- list(SURF5, SURF5)
  bl <- list(whole = SURF5, curvature = c("dM2", "dR2", "dMR"), interaction = "dMR")
  tw <- rbindlist(lapply(names(bl), function(k) { w <- wald_g(d[bl[[k]]], S[bl[[k]], bl[[k]], drop = FALSE], length(bl[[k]])); data.table(stage = paste0(stage, "PW"), alt = lab, axis = k, gap = NA_real_, est = w[["stat"]], se = w[["df"]]) }))
  ti <- data.table(stage = paste0(stage, "P"), alt = lab, axis = "int", gap = NA_real_, est = d[["dMR"]], se = sqrt(S["dMR", "dMR"]))
  mp <- pair_map(d, S, G); sm <- pair_map_summary(mp)
  ts <- data.table(stage = paste0(stage, "PM"), alt = lab, axis = names(sm), gap = NA_real_, est = unlist(sm), se = NA_real_)
  list(tests = rbind(tw, ti, ts), map = if (map) mp[, `:=`(pair = lab, stage = stage)][] else NULL) }
## stage 1 (between targets): coal - bil. b, V: the no-FE fit's surface coefficients and covariance (three-way, as the main SEs)
s1_pairs <- function(b, V, roles, map = FALSE) { if (!all(c("bil", "coal") %in% roles)) return(NULL); pair_within(b, V, s1_surf_names("coal"), s1_surf_names("bil"), "coal-bil", "S1", map) }
## stage 2 (one MNL fit f): B - A, O - A, O - B
S2_PAIRS <- list(`B-A` = c("B", "A"), `O-A` = c("O", "A"), `O-B` = c("O", "B"))
s2_pairs <- function(f, stage = "S2", map = FALSE) { r <- lapply(names(S2_PAIRS), function(p) pair_within(f$b, f$V, s2_surf_names(S2_PAIRS[[p]][1]), s2_surf_names(S2_PAIRS[[p]][2]), p, stage, map))
  list(tests = rbindlist(lapply(r, `[[`, "tests")), map = rbindlist(lapply(r, `[[`, "map"))) }

## ---- across stages ----------------------------------------------------------------------------------------------------------------------
## GPT G-054: the stage-2 influence conditions on the estimated theta / bbar (stage 2 takes theta from the stage-1 target FE as given), so the
## stacked covariance and the cross-stage shape tests are conditional on theta, not full two-stage inference.
## dispute-level influence (rows = disputes, named; columns = coefficients): stage 1 coxph dfbeta (weighted) summed by dispute
s1_infl <- function(m, disp) { I <- rowsum(residuals(m, type = "dfbeta", weighted = TRUE), disp, reorder = TRUE); colnames(I) <- names(coef(m)); I }
## stage 2: fit_mnl(vc = TRUE) keeps the dispute-summed scores and the inverse Hessian on the scaled parameters (b = par / pscale)
s2_infl <- function(f) { stopifnot(!is.null(f$scores_disp), !is.null(f$Hinv)); I <- (f$scores_disp %*% f$Hinv) / rep(f$pscale, each = nrow(f$scores_disp)); colnames(I) <- names(f$b); I }
## stacked covariance of two influence matrices (disputes absent from a fit contribute 0 there)
stack_cov <- function(I1, I2) { ds <- sort(union(rownames(I1), rownames(I2)))
  Z1 <- matrix(0, length(ds), ncol(I1), dimnames = list(ds, colnames(I1))); Z1[rownames(I1), ] <- I1
  Z2 <- matrix(0, length(ds), ncol(I2), dimnames = list(ds, colnames(I2))); Z2[rownames(I2), ] <- I2
  Z <- cbind(Z1, Z2); crossprod(Z) }
## shape of a surface: b / sigma(b), sigma(b)^2 = b' Q b with Q the (population) covariance of the grid design rows; and its Jacobian
pair_Q <- function(G = PAIR_GRID()) { X <- pair_X(G); Xc <- sweep(X, 2, colMeans(X)); crossprod(Xc) / nrow(X) }
shape_of <- function(b, Q) { s <- sqrt(drop(t(b) %*% Q %*% b)); list(h = b / s, J = (diag(length(b)) - (b %*% t(b) %*% Q) / s^2) / s, sigma = s) }
## one cross-stage pair: b1 (initiator surface), b2 (joiner surface), V the 10 x 10 stacked covariance of (b1, b2).
## Shape test (minimum distance; revised 2026-12-24 after a delta-method test on b / sigma(b) proved unstable: its covariance is near-singular
## away from the null, and the statistic swung from 2.6 to 42.9 for the same pair depending on how the rank was handled):
##   H0: b1 = c b2 for some c > 0. T = min over c > 0 of (b1 - c b2)' Omega(c)^-1 (b1 - c b2), Omega(c) = V11 + c^2 V22 - c (V12 + V21);
##   chi-square with 5 - 1 = 4 df under H0 (one nuisance parameter c). c_hat puts the joiner surface on the initiator's scale.
##   c_hat at the upper end of the search (c_boundary = 1): no positive rescaling of the joiner surface fits better than flattening it, and T
##   then equals the Wald statistic of the joiner surface against zero; that statistic is chi-square(5) when the joiner surface is flat, so its
##   4-df p-value is somewhat anti-conservative there (flagged in the table).
##   c_neg_better flags a negative c fitting better (opposite shapes).
##   Map, consistent with the test: d(x) = x'(b1 - c_hat b2) / sigma(b1), the initiator surface minus the rescaled joiner surface in units of the
##   initiator surface's grid spread, SE from Omega(c_hat) / sigma(b1)^2 (c_hat treated as fixed); pointwise and simultaneous as within pairs.
##   At the boundary the estimate's scale is not meaningful (c_hat huge) but z, and so the significance pattern, is: z -> -x'b2 / se(x'b2).
##   (A delta-method map of b1 / sigma1 - b2 / sigma2 was tried and dropped: its covariance is near-singular away from the null, and it marked
##   up to 19% of the grid significant for pairs whose shape test was p = .31.)
pair_cross <- function(b1, b2, V, lab, map = FALSE, G = PAIR_GRID()) { Q <- pair_Q(G)
  b1 <- unname(b1); b2 <- unname(b2); V11 <- V[1:5, 1:5]; V22 <- V[6:10, 6:10]; V12 <- V[1:5, 6:10]
  Om <- function(c) { O <- V11 + c^2 * V22 - c * (V12 + t(V12)); (O + t(O)) / 2 }
  md <- function(c) { D <- b1 - c * b2; drop(t(D) %*% solve(Om(c), D)) }
  ## GPT G-052: the objective need not be unimodal in log c. Grid over log c in [-12, 12] (481 points), then a local optimize around the best
  ## grid point; both search limits flagged (c_boundary = 1 upper: joiner surface flat relative to the initiator's; -1 lower: c -> 0)
  gmin <- function(sg) { tt <- seq(-12, 12, by = 0.05); v <- vapply(tt, function(t) md(sg * exp(t)), 0); i <- which.min(v)
    o <- optimize(function(t) md(sg * exp(t)), c(tt[max(1L, i - 1L)], tt[min(length(tt), i + 1L)]))
    if (o$objective > v[i]) list(minimum = tt[i], objective = v[i]) else o }
  op <- gmin(1); ch <- exp(op$minimum); T <- op$objective
  on <- gmin(-1)
  bnd <- if (op$minimum > 11.9) 1 else if (op$minimum < -11.9) -1 else 0
  h1 <- shape_of(b1, Q); h2 <- shape_of(b2, Q); g <- (b1 - ch * b2) / h1$sigma; S <- Om(ch) / h1$sigma^2; names(g) <- SURF5; dimnames(S) <- list(SURF5, SURF5)
  tests <- data.table(stage = "XSP", alt = lab, axis = c("int_shape", "c_hat", "c_boundary", "c_neg_better", "sigma1", "sigma2"), gap = NA_real_,
                      est = c(g[["dMR"]], ch, bnd, as.numeric(on$objective < T), h1$sigma, h2$sigma), se = c(sqrt(S["dMR", "dMR"]), rep(NA_real_, 5)))
  ## GPT G-053: at either search limit the 4-df calibration does not hold; se (df) = NA there, so no regular p-value is computed downstream
  tests <- rbind(data.table(stage = "XSPW", alt = lab, axis = "shape", gap = NA_real_, est = T, se = if (bnd == 0) 4 else NA_real_), tests)
  mp <- pair_map(g, S, G); sm <- pair_map_summary(mp)
  tests <- rbind(tests, data.table(stage = "XSPM", alt = lab, axis = names(sm), gap = NA_real_, est = unlist(sm), se = NA_real_))
  list(tests = tests, map = if (map) mp[, `:=`(pair = lab, stage = "cross")][] else NULL, b = list(b1 = b1, b2 = b2, V = V)) }
## the six cross-stage pairs from a stage-1 no-FE coxph fit m1 (on D) and a stage-2 MNL fit f2 (vc = TRUE)
S2_JOIN_LAB <- c(A = "join attacker", B = "join defender", O = "co-originate")
pairs_cross <- function(m1, D, f2, roles = c("bil", "coal"), map = FALSE) {
  I1 <- s1_infl(m1, D$disp); I2 <- s2_infl(f2); VS <- stack_cov(I1, I2); out <- list(); mp <- list(); bv <- list()
  for (r in roles) for (al in c("A", "B", "O")) { n1 <- s1_surf_names(r); n2 <- s2_surf_names(al); if (!all(n1 %in% colnames(I1)) || !all(n2 %in% colnames(I2))) next
    ix <- c(n1, n2); V <- VS[ix, ix]; x <- pair_cross(coef(m1)[n1], f2$b[n2], V, paste0(r, "-", al), map); out[[length(out) + 1L]] <- x$tests; mp[[length(mp) + 1L]] <- x$map
    bv[[paste0(r, "-", al)]] <- x$b }
  list(tests = rbindlist(out), map = rbindlist(mp), V12_max = max(abs(VS[colnames(I1), colnames(I2)])), bv = bv) }
