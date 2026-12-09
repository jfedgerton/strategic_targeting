## review/tests/test_P001_placebo.R -- P-001 (plan Appendix A2 matched placebo L4, A4 narrow conflict cluster, L7 unrelated placebo).
## Run from the repo root: Rscript review/tests/test_P001_placebo.R. The candidate sets and counts below are written out by hand.
suppressPackageStartupMessages(library(data.table))
source("review/tests/p001_load.R")
H <- p001_helpers(c("parse_dn", "drop_sets", "cluster_events", "l4_candidates", "l7_candidates", "placebo_matches"))
ok <- TRUE; chk <- function(cond, msg) if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); ok <<- FALSE }
## dispute 1 (onset 2000, targets A and B; stage-2 participant 900) and its neighbours. Chosen events:
##   ev 1, 2  : d1 chooses A (own count on T_1 = 2)
##   ev 3     : co-listed "1;5", target C (so d5 shares an event with d1 -> excluded; ev 3 is not on T_1, own count stays 2)
##   ev 4, 5  : d2 chooses A twice            -> candidate, count 2 (exact)
##   ev 6, 7  : d3 chooses B twice            -> candidate, count 2 (exact; tie with d2)
##   ev 8     : d4 chooses A once             -> candidate, count 1
##   ev 9, 10 : d5 chooses A twice            -> excluded (co-listed with d1 in ev 3)
##   ev 11    : d6, initiator 900 chooses B in 2001 -> a narrow conflict-cluster event of d1 (participant, d1 target, |yr - onset| <= 1) -> d6 excluded
##   ev 12    : d6 chooses B again in 2010
##   ev 13    : initiator 900 chooses B in 2003 (d8): outside +-1 year, not a cluster event -> d8 candidate, count 1
##   ev 14-16 : d7 chooses C three times      -> no choice on T_1 (L7 pool, n events 3)
##   ev 17    : d9 chooses D once             -> no choice on T_1 (L7 pool, n events 1)
CH <- data.table(ev_id = 1:17, c1 = c(10L, 10L, 10L, 20L, 20L, 30L, 30L, 40L, 50L, 50L, 900L, 60L, 900L, 70L, 70L, 70L, 80L),
                 c2 = c("A", "A", "C", "A", "A", "B", "B", "A", "A", "A", "B", "B", "B", "C", "C", "C", "D"),
                 yr = c(2000L, 2000L, 2000L, 1990L, 1991L, 1992L, 1993L, 1994L, 1995L, 1996L, 2001L, 2010L, 2003L, 1980L, 1981L, 1982L, 1983L),
                 dispnums = c("1", "1", "1;5", "2", "2", "3", "3", "4", "5", "5", "6", "6", "8", "7", "7", "7", "9"))
CH[, dl := H$parse_dn(dispnums)]
TSl <- list("1" = c("A", "B")); allD <- c(1:9)
dr <- H$drop_sets(CH, allD, data.table(ev_id = integer(0), dispnum = integer(0)))
P <- data.table(dispnum = 1L, ccode = 900L); onset <- c("1" = 2000L)
CL <- H$cluster_events(CH, P, TSl, onset)
chk(identical(sort(CL[["1"]]), 11L), paste("narrow cluster of d1 should be ev 11, got", paste(CL[["1"]], collapse = ",")))
C4 <- H$l4_candidates(1L, TSl, CH, dr, CL)
chk(identical(C4$own[["1"]], 2L), "own choices of d1 on its targets = 2")
cand <- C4$cand[["1"]]; setkey(cand, d2)
chk(identical(cand$d2, c(2L, 3L, 4L, 8L)), paste("L4 candidates should be 2, 3, 4, 8; got", paste(cand$d2, collapse = ",")))
chk(identical(cand$n, c(2L, 2L, 1L, 1L)), paste("L4 candidate counts should be 2, 2, 1, 1; got", paste(cand$n, collapse = ",")))
## matching: closest count (2) -> d2 or d3, never 4 or 8; reproducible for seed 123 + rep; the tie is not always broken the same way
picks <- vapply(1:20, function(r) H$placebo_matches(C4$own, C4$cand, 123 + r)[["1"]], 0L)
chk(all(picks %in% c(2L, 3L)), "L4 must pick the closest count (d2 or d3)")
chk(identical(picks, vapply(1:20, function(r) H$placebo_matches(C4$own, C4$cand, 123 + r)[["1"]], 0L)), "L4 tie-break must be reproducible with seed 123 + rep")
chk(length(unique(picks)) == 2L, "L4 ties must be broken at random across reps (both d2 and d3 should appear in 20 reps)")
## the pick must not depend on the row order of the candidate table
C4r <- C4; C4r$cand[["1"]] <- C4$cand[["1"]][order(-d2)]
chk(identical(picks, vapply(1:20, function(r) H$placebo_matches(C4r$own, C4r$cand, 123 + r)[["1"]], 0L)), "L4 pick must not depend on candidate row order")
## no candidate -> NA (reported; d keeps its full bbar)
chk(is.na(H$placebo_matches(list("1" = 2L), list("1" = data.table(d2 = integer(0), n = integer(0))), 124)[["1"]]), "no candidate must give NA")
## L7: disputes with NO choice on T_1, matched on the number of events dropped (own n_ev_dropped of d1 = 3: ev 1, 2, 3)
C7 <- H$l7_candidates(1L, TSl, CH, dr)
chk(identical(C7$own[["1"]], 3L), "L7 own count = n_ev_dropped of d1 = 3")
c7 <- C7$cand[["1"]]; setkey(c7, d2)
chk(identical(c7$d2, c(7L, 9L)) && identical(c7$n, c(3L, 1L)), paste("L7 candidates should be d7 (3 events), d9 (1); got", paste(c7$d2, c7$n, collapse = ",")))
chk(all(vapply(1:5, function(r) H$placebo_matches(C7$own, C7$cand, 123 + r)[["1"]], 0L) == 7L), "L7 must pick d7 (exact count 3)")
if (!ok) stop("test_P001_placebo: FAILED")
cat("test_P001_placebo: PASS\n")
