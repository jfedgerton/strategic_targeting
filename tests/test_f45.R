## Unit test for the F-04/05 surface pieces and the F-02 helpers (R/lib/s2_cell.R). Synthetic coefficients, known answers. Run from the repo root:
##   Rscript tests/test_f45.R
suppressPackageStartupMessages(library(data.table))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
roles <- c("bil", "coal"); tt <- c("dM", "dM2", "dR", "dR2", "dMR")
b <- setNames(c(0.5, -0.2, 0.3, -0.1, 0.6,   1.5, 0.4, -0.2, 0.2, 0.1), as.vector(outer(tt, roles, paste, sep = "_")))
V <- diag(0.01, 10); dimnames(V) <- list(names(b), names(b))
r <- s1_f45(b, V, roles)
g <- function(al, ax, gp) r[alt == al & axis == ax & (if (is.na(gp)) is.na(gap) else gap == gp), est]
## by hand: coal M(-1) = -1.5 + 0.4 = -1.1; bil M(-1) = -0.5 - 0.2 = -0.7; difference -0.4
stopifnot(abs(g("coal", "M", -1) - (-1.1)) < 1e-12, abs(g("bil", "M", -1) - (-0.7)) < 1e-12, abs(g("coal-bil", "M", -1) - (-0.4)) < 1e-12)
## R(+1) = b_dR + b_dR2: coal 0.0, bil 0.2; R(-1) = -b_dR + b_dR2: coal 0.4, bil -0.4
stopifnot(abs(g("coal", "R", 1) - 0) < 1e-12, abs(g("bil", "R", 1) - 0.2) < 1e-12, abs(g("coal-bil", "R", -1) - 0.8) < 1e-12)
## interaction alone and the decomposition identity (also asserted inside s1_f45)
stopifnot(abs(g("coal-bil", "int", NA) - (0.1 - 0.6)) < 1e-12, abs(g("coal-bil", "int_neg", NA) - 0.5) < 1e-12)
stopifnot(abs(g("coal-bil", "MR", 1) - (g("coal-bil", "M", -1) + g("coal-bil", "R", 1) - g("coal-bil", "int", NA))) < 1e-12)
## agrees with the existing contrast functions
old <- s1_diff_contrasts(b, V, roles); stopifnot(abs(old[axis == "MR", est] - g("coal-bil", "MR", 1)) < 1e-12, abs(old[axis == "M" & gap == -1, est] - g("coal-bil", "M", -1)) < 1e-12)
## Wald: with V = 0.01 I, var of each difference is 0.02, so W = sum(d^2) / 0.02
d <- s1_f45_dcoef(b, roles)
stopifnot(abs(r[axis == "W_surf", est] - sum(d^2) / 0.02) < 1e-8, abs(r[axis == "W_curv", est] - sum(d[paste0("coal-bil.", c("dM2", "dR2", "dMR"))]^2) / 0.02) < 1e-8)
stopifnot(r[axis == "W_surf", se] == 5, r[axis == "W_curv", se] == 3)
## s1_regap: rebuilds squares, cross term and by-role columns from the chosen versions
D <- data.table(type = c(0L, 1L), dM_lead = c(1, 2), dR_lead = c(3, 4), dM_sum = c(1, 5), dR_sum = c(3, 6))
X <- s1_regap(D, "sum", "lead", roles)
stopifnot(identical(X$dM, c(1, 5)), identical(X$dR, c(3, 4)), identical(X$dMR_coal, c(0, 20)), identical(X$dM2_bil, c(1, 0)))
cat("test_f45: all checks passed\n")
