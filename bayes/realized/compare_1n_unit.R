## bayes/realized/compare_1n_unit.R -- Dec 29 2026: role contrasts of rungs 2b (additive) and 2c (AME), 1/n main export vs the unit-weight fits
suppressMessages(library(data.table))
A <- "bayes/out_rung2b_fmid"; U <- "bayes/out_rung2b_fmid_unit"
rd <- function(d, m) { f <- list.files(d, pattern = sprintf("^rung%s_contrasts *\\.csv$", m), full.names = TRUE); stopifnot(length(f) == 1L); fread(f[1]) }
out <- rbindlist(lapply(c("2b", "2c"), function(m) { a <- rd(A, m); u <- rd(U, m); stopifnot(nrow(a) == nrow(u))
  x <- merge(a, u, by = c("contrast", "point"), suffixes = c("_1n", "_unit")); stopifnot(nrow(x) == nrow(a)); x[, model := m] }))
out[, `:=`(shift = mean_1n - mean_unit, flip90 = (p_gt0_1n >= .9 | p_gt0_1n <= .1) != (p_gt0_unit >= .9 | p_gt0_unit <= .1))]
fwrite(out, "bayes/realized/compare_1n_unit.csv")
o <- out[, .(model, contrast, point, m1n = round(mean_1n, 2), p1n = round(p_gt0_1n, 2), mu = round(mean_unit, 2), pu = round(p_gt0_unit, 2), flip90)]
print(o[contrast == "coal-solo"], row.names = FALSE)
cat("\nall contrasts: n =", nrow(out), "| median |shift|", round(median(abs(out$shift)), 3), "| max |shift|", round(max(abs(out$shift)), 2),
    "| cells crossing the 0.9/0.1 line:", sum(out$flip90), "\n")
print(o[flip90 == TRUE], row.names = FALSE)
