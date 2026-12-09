## review/tests/p001_load.R -- shared loader for the P-001 tests: parse R/loo_theta.R (never run it) and evaluate only the named top-level
## helper definitions (`name <- function(...)`) into an environment. A missing helper fails loudly.
p001_helpers <- function(names, f = "R/loo_theta.R") {
  if (!file.exists(f)) stop("run from the repo root (", f, " not found)")
  ex <- parse(f, keep.source = FALSE); env <- new.env()
  defd <- vapply(ex, function(e) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) as.character(e[[2]]) else "", "")
  miss <- setdiff(names, defd); if (length(miss)) stop("FAIL: R/loo_theta.R defines no helper(s): ", paste(miss, collapse = ", "))
  for (n in names) eval(ex[[which(defd == n)[1]]], env)
  env
}
