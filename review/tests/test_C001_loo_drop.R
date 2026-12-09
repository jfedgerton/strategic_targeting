## review/tests/test_C001_loo_drop.R -- finding C-001: leave-own-dispute-out in R/loo_theta.R must drop every stage-1 event whose
## dispnums (";"-separated source disputes) contains d, not only events with disp == d; n_ev_dropped must count with the same rule.
## Run from the repo root: Rscript review/tests/test_C001_loo_drop.R
## The expected answers are written out by hand for a synthetic D; the code under test is only the helper loo_hits() taken from
## R/loo_theta.R (parsed, not run); since P-001 also drop_sets() / refit_of(), which must apply the same rule to the refit sample and n_ev_dropped.
suppressPackageStartupMessages(library(data.table))
f <- "R/loo_theta.R"; if (!file.exists(f)) stop("run from the repo root (", f, " not found)")
ex <- parse(f, keep.source = FALSE)
is_def <- vapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("loo_hits")), TRUE)
if (!any(is_def)) stop("FAIL: R/loo_theta.R defines no loo_hits(D, d) helper (leave-out rule is still `disp != d` inline)")
env <- new.env(); eval(ex[[which(is_def)[1]]], env); loo_hits <- env$loo_hits

## synthetic events (2 candidate rows each): ev 1 is a collapsed event, primary disp 5, sources 5 and 7; ev 2 only 7; ev 3 only 9;
## ev 4 sources 17;70 (string-match trap: d = 7 must not match "17" or "70")
D <- data.table(ev_id = rep(1:4, each = 2), disp = rep(c(5L, 7L, 9L, 17L), each = 2), dispnums = rep(c("5;7", "7", "9", "17;70"), each = 2))
## hand-written truth: which ev_ids are "own-dispute" events for each d
truth <- list("5" = 1L, "7" = 1:2, "9" = 3L, "17" = 4L, "70" = 4L, "99" = integer(0))
ok <- TRUE
for (d in names(truth)) {
  h <- loo_hits(D, as.integer(d))
  if (!is.logical(h) || length(h) != nrow(D) || anyNA(h)) { cat("FAIL d =", d, ": loo_hits must return a logical per row, no NA\n"); ok <- FALSE; next }
  got_drop <- sort(unique(D$ev_id[h])); got_keep <- sort(unique(D$ev_id[!h]))
  if (!identical(got_drop, truth[[d]])) { cat(sprintf("FAIL d = %s: dropped ev %s, expected %s\n", d, paste(got_drop, collapse = ","), paste(truth[[d]], collapse = ","))); ok <- FALSE }
  if (length(intersect(got_drop, got_keep))) { cat("FAIL d =", d, ": an event is split between dropped and kept rows\n"); ok <- FALSE }
}
## missing dispnums must fail loudly (not fall back to disp)
if (!inherits(tryCatch(loo_hits(D[, !"dispnums"], 7L), error = function(e) e), "error")) { cat("FAIL: loo_hits does not stop when dispnums is missing\n"); ok <- FALSE }

## P-001 rewrite: the leave-out step now uses drop_sets() (dispnums rule + escalation-only links) for the drop set, refit_of() for the refit
## sample, and n_ev_dropped = length(drop set). Check those helpers against the same hand-written truth (no escalation links here).
src <- readLines(f)
if (any(grepl("disp\\s*[!=]=\\s*d\\b", src))) { cat("FAIL: R/loo_theta.R still selects own-dispute events by `disp == d` / `disp != d`\n"); ok <- FALSE }
H2 <- new.env(); defd <- vapply(ex, function(e) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) as.character(e[[2]]) else "", "")
for (n in c("parse_dn", "drop_sets", "refit_of")) { if (!n %in% defd) stop("FAIL: R/loo_theta.R defines no ", n); eval(ex[[which(defd == n)[1]]], H2) }
CH <- unique(D[, .(ev_id, c2 = as.character(ev_id), dispnums)]); CH[, dl := H2$parse_dn(dispnums)]
dr <- H2$drop_sets(CH, as.integer(names(truth)), data.table(ev_id = integer(0), dispnum = integer(0)))
for (d in names(truth)) {
  if (!identical(dr[[d]], truth[[d]])) { cat(sprintf("FAIL d = %s: drop_sets gives ev %s, expected %s\n", d, paste(dr[[d]], collapse = ","), paste(truth[[d]], collapse = ","))); ok <- FALSE }
  Rr <- H2$refit_of(dr[[d]], D, CH, function(Dx) sort(unique(Dx$ev_id)))   # stub fit: returns the events it was given
  if (!identical(Rr$e, setdiff(1:4, truth[[d]]))) { cat("FAIL d =", d, ": refit sample is not D minus the drop set\n"); ok <- FALSE }
}
if (!any(grepl("n_ev_dropped = length(de)", src, fixed = TRUE))) { cat("FAIL: n_ev_dropped is not the size of the drop set\n"); ok <- FALSE }
if (!ok) stop("test_C001_loo_drop: FAILED")
cat("test_C001_loo_drop: PASS\n")
