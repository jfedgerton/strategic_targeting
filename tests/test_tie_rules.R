## Unit test for the co-starter tie rules (R/lib/s2_cell.R s1_tie_rule). Synthetic data with known answers. Run from the repo root:
##   Rscript tests/test_tie_rules.R
suppressPackageStartupMessages(library(data.table))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
roles <- c("bil", "coal")
## six states, one year of positions (t - 1 = 1999) used by decisions in 2000
r0 <- c(-3.0, -4.0, -3.5, -5.0, -4.5, -4.2)                                                 # state 1 most central, state 4 least
key <- data.table(ccode = rep(1:6, 2), year = rep(c(1999L, 2000L), each = 6)); R <- c(r0, r0)   # as the real key: every year has positions
PV <- data.table(ccode = 1:6, year = 1999L, M = c(-2.0, -3.0, -1.5, -5.0, -4.0, -4.5))   # state 3 strongest, state 4 weakest
S_M <- 2; sc <- tapply(R, key$year, s2_gap_scale)                                  # stage-1 dR uses the scale of year t
Mof <- function(c) PV$M[match(c, PV$ccode)]; Rof <- function(c) r0[c]
mk <- function(ev, disp, c1, target, type, w, n_start) {
  cand <- setdiff(4:6, c1); d <- data.table(ev_id = ev, row = ev * 10L + seq_along(cand), chosen = as.integer(cand == target), type = type, w = w,
                                              disp = disp, c1 = c1, c2 = cand, yr = 2000L, n_start = n_start)
  d[, `:=`(dM = (Mof(c1) - Mof(c2)) / S_M, dR = (Rof(c1) - Rof(c2)) / sc[["2000"]])] }
## dispute 10: three co-starters (states 1, 2, 3) attack state 5 in a coalition, weight 1/3 each; dispute 20: state 1 alone attacks state 6
D <- rbind(mk(1L, 10L, 1L, 5L, 1L, 1/3, 3L), mk(2L, 10L, 2L, 5L, 1L, 1/3, 3L), mk(3L, 10L, 3L, 5L, 1L, 1/3, 3L), mk(4L, 20L, 1L, 6L, 0L, 1, 1L))
D[, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]
keep <- function(rule, ...) { X <- s1_tie_rule(D, rule, key, R, PV, roles, ...); unique(X[chosen == 1L, .(disp, c1, w)])[order(disp)] }
## each: unchanged
stopifnot(identical(s1_tie_rule(D, "each", key, R, PV, roles), D))
## one per dispute, weight restored to 1, the single-starter dispute untouched
for (rule in c("lowest", "strongest", "weakest", "central", "isolated", "rand", "avg")) {
  k <- keep(rule); stopifnot(nrow(k) == 2L, all(abs(k$w - 1) < 1e-12), k[disp == 20L, c1] == 1L) }
stopifnot(keep("lowest")[disp == 10L, c1] == 1L, keep("strongest")[disp == 10L, c1] == 3L, keep("weakest")[disp == 10L, c1] == 2L,
          keep("central")[disp == 10L, c1] == 1L, keep("isolated")[disp == 10L, c1] == 2L)
## rand: reproducible by seed, and every co-starter can be drawn
stopifnot(identical(keep("rand", seed = 123L), keep("rand", seed = 123L)))
stopifnot(setequal(unique(sapply(1:60, function(s) keep("rand", seed = s)[disp == 10L, c1])), 1:3))
## avg: the lowest-ccode co-starter's rows, gaps from the co-starters' mean share and mean PageRank (each 1/n); single-starter rows unchanged
A <- s1_tie_rule(D, "avg", key, R, PV, roles); a <- A[ev_id == 1L & c2 == 5L]
mcs <- mean(exp(Mof(1:3))); mpr <- mean(exp(Rof(1:3)))
stopifnot(abs(a$dM - (log(mcs) - Mof(5)) / S_M) < 1e-9, abs(a$dR - (log(mpr) - Rof(5)) / sc[["2000"]]) < 1e-9)
stopifnot(abs(a$dMR_coal - a$dM * a$dR) < 1e-12, a$dM_bil == 0)
stopifnot(isTRUE(all.equal(A[ev_id == 4L, .(dM, dR)], D[ev_id == 4L, .(dM, dR)], check.attributes = FALSE)))
## a dispute missing one of its co-starters fails loudly
bad <- D[!(ev_id == 3L)]; stopifnot(inherits(try(s1_tie_rule(bad, "lowest", key, R, PV, roles), silent = TRUE), "try-error"))
## GPT G-040: unequal co-starter weights (e.g. 0.25 / 0.25 / 0.50): every one-per-dispute rule keeps the dispute's TOTAL chosen weight
U <- copy(D); U[disp == 10L & c1 == 1L, w := 0.25]; U[disp == 10L & c1 == 2L, w := 0.25]; U[disp == 10L & c1 == 3L, w := 0.50]
for (rule in c("lowest", "strongest", "weakest", "central", "isolated", "avg")) { k <- unique(s1_tie_rule(U, rule, key, R, PV, roles)[chosen == 1L & disp == 10L, .(ev_id, w)])
  stopifnot(nrow(k) == 1L, abs(k$w - 1) < 1e-12) }
cat("test_tie_rules: all checks passed\n")
