## tests/test_options.R -- synthetic checks for the PI 2026-12-24 decision options and the staying-out bootstrap (Fable audit F03, F04).
## Run: Rscript tests/test_options.R   (from the repo root)
suppressPackageStartupMessages({ library(data.table); library(survival) })
source("R/lib/s2.R"); source("R/lib/s2_fit.R"); source("R/lib/sry.R"); source("R/lib/s2_cell.R")
set.seed(123)
ok <- function(cond, msg) { if (!isTRUE(cond)) stop("FAIL: ", msg); cat("ok:", msg, "\n") }

## 1. s1_options: unit weights and dropped disputes
D <- data.table(ev_id = rep(1:6, each = 4), disp = rep(c(10, 10, 11, 12, 13, 13), each = 4), w = rep(c(0.5, 0.5, 1, 0.125, 0.5, 0.5), each = 4),
                chosen = rep(c(1, 0, 0, 0), 6), x = rnorm(24))
u <- s1_options(D, "unit"); ok(all(u$w == 1), "unit sets every decision to weight 1, including sub-1 single-starter weights")
ok(identical(D$w, rep(c(0.5, 0.5, 1, 0.125, 0.5, 0.5), each = 4)), "s1_options does not modify its input")
dd <- s1_options(D, "1n", "13"); ok(!any(dd$disp == 13) && all(dd$w == D[disp != 13]$w), "drop removes the dispute and keeps the 1/n weights")
ok(inherits(try(s1_options(D, "1n", "99"), silent = TRUE), "try-error"), "dropping an unknown dispute stops")
ok(inherits(try(s1_options(D, "half"), silent = TRUE), "try-error"), "an unknown weight option stops")

## 2. stratum-constant integer weights equal duplicated strata (Breslow, one chosen per stratum)
S <- 60; J <- 5
X <- data.table(sid = rep(1:S, each = J), alt = rep(1:J, S), x1 = rnorm(S * J), x2 = rnorm(S * J))
X[, u := 0.8 * x1 - 0.5 * x2 + -log(-log(runif(.N)))][, chosen := as.integer(u == max(u)), by = sid][, tt := 1]
k <- sample(0:3, S, replace = TRUE); X[, kw := k[sid]]
mw <- coxph(Surv(tt, chosen) ~ x1 + x2 + strata(sid), data = X[kw > 0], weights = kw, method = "breslow")
XD <- X[kw > 0][rep(seq_len(.N), kw)][, rep_id := rowid(sid, alt)][, sid2 := paste(sid, rep_id)]
md <- coxph(Surv(tt, chosen) ~ x1 + x2 + strata(sid2), data = XD, method = "breslow")
ok(max(abs(coef(mw) - coef(md))) < 1e-8, sprintf("weights k equal duplication (max coef diff %.1e)", max(abs(coef(mw) - coef(md)))))

## 3. s1_vc1w equals the textbook cluster sandwich from dfbeta residuals
m <- coxph(Surv(tt, chosen) ~ x1 + x2 + strata(sid), data = X, method = "breslow"); g <- (X$sid - 1) %/% 6
V1 <- s1_vc1w(m, g); Dd <- rowsum(residuals(m, type = "dfbeta"), g); ok(max(abs(V1 - crossprod(Dd))) < 1e-12, "s1_vc1w is the dispute-cluster sandwich")
ok(max(abs(sqrt(diag(V1)) - sqrt(diag(vcov(coxph(Surv(tt, chosen) ~ x1 + x2 + strata(sid) + cluster(g), data = X, method = "breslow")))))) < 1e-8,
   "s1_vc1w matches coxph's own cluster() SEs")
cat("ALL OPTION TESTS PASSED\n")
