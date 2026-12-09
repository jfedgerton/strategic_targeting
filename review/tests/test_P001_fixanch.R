## review/tests/test_P001_fixanch.R -- P-001 (plan §2.1 FIX-ANCH, §2.2 REB-3B): leave-out b for dispute d's targets, anchored to the full fit on
## the repeat targets d does not touch. Run from the repo root: Rscript review/tests/test_P001_fixanch.R
## The stage-1 fit is replaced by a stub whose target FE are known in closed form: e_t = log(number of choices of t) + an arbitrary level
## (different in every refit, as a reference-target change would be). Removing d's events then changes only the FE of the targets d touches,
## so the anchored b of every untouched repeat target must equal b*_full exactly. All expected values are written out by hand below.
suppressPackageStartupMessages(library(data.table))
source("review/tests/p001_load.R")
H <- p001_helpers(c("parse_dn", "refit_of", "align_of", "anchor_shift", "fixanch_b", "reb3b_b"))
ok <- TRUE; chk <- function(cond, msg) if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); ok <<- FALSE }
## chosen events (one row per event; the stub needs only the chosen rows). Targets and choice counts in the full data:
##   a 4 (ev 1-4; ev 1 is d = 10's), b 2 (ev 5-6; ev 5 is d = 10's), c 3 (ev 7-9; ev 7 is d = 10's), x 5 (ev 10-14), z 3 (ev 15-17), y 1 (ev 18)
##   q 2 (ev 19-20, both d = 40's: q has no choice left without d = 40)
CH <- data.table(ev_id = 1:20, c2 = c(rep("a", 4), rep("b", 2), rep("c", 3), rep("x", 5), rep("z", 3), "y", "q", "q"),
                 dispnums = c("10", "11", "12", "13", "10;55", "14", "10", "15", "16", rep("17", 5), rep("18", 3), "19", "40", "40"))
CH[, dl := H$parse_dn(dispnums)]
D <- copy(CH)[, chosen := 1L]
lvl <- 0
stub <- function(Dx) { n <- table(Dx[chosen == 1L, c2]); lvl <<- lvl + 1.7; e <- log(as.numeric(n)) + lvl; names(e) <- names(n); e }   # level shifts every call
REP <- c("a", "b", "c", "x", "z", "q")                               # chosen >= 2 times in the full data (y is not a repeat target)
lf <- log(c(a = 4, b = 2, c = 3, x = 5, z = 3, q = 2)); bstar <- lf - mean(lf)   # b*_full: full FE centred on the repeat-target mean, unclipped
## ---- d = 10: targets {a, b, y}; drops ev 1, 5, 7 (touches a, b and c; c is not d's target) ----
R10 <- H$refit_of(c(1L, 5L, 7L), D, CH, stub)
chk(identical(sort(R10$touched), c("a", "b", "c")), "touched targets of d = 10 should be a, b, c")
chk(identical(unname(R10$n_rem[c("a", "b", "c", "x", "z", "y", "q")]), c(3, 1, 2, 5, 3, 1, 2)), "remaining choice counts after dropping d = 10")
A10 <- H$align_of(R10, Td = c("a", "b", "y"), REP = REP, bstar = bstar)
## anchor set: REP minus d's targets minus touched = {x, z, q}; shift = mean(b*[x, z, q]) - mean(e_loo[x, z, q]) with e_loo = log(n_rem) + level
lr <- log(c(a = 3, b = 1, x = 5, z = 3, q = 2))
exp_a <- lr[["a"]] - mean(lr[c("x", "z", "q")]) + mean(bstar[c("x", "z", "q")])
exp_b <- lr[["b"]] - mean(lr[c("x", "z", "q")]) + mean(bstar[c("x", "z", "q")])
chk(isTRUE(all.equal(A10$b_fixanch[["a"]], exp_a, tolerance = 1e-12)), sprintf("FIX-ANCH b(a) %.6f, expected %.6f", A10$b_fixanch[["a"]], exp_a))
chk(isTRUE(all.equal(A10$b_fixanch[["b"]], exp_b, tolerance = 1e-12)), sprintf("FIX-ANCH b(b) %.6f, expected %.6f", A10$b_fixanch[["b"]], exp_b))
chk(!"y" %in% names(A10$b_fixanch), "a non-repeat target (y) must stay missing in the 511 rule")
chk(isTRUE(all.equal(A10$bbar_fixanch, mean(c(exp_a, exp_b)), tolerance = 1e-12)), "bbar_loo = mean over d's repeat targets")
chk(isTRUE(all.equal(A10$bbar_fixanch_3b, mean(c(exp_a, exp_b, 0)), tolerance = 1e-12)), "3b fill: the non-repeat target y counts as 0")
## untouched repeat targets: anchored leave-out b equals b*_full EXACTLY (no d-specific level shift)
sh <- H$anchor_shift(R10$e, bstar, REP, c("a", "b", "y"), R10$touched)
for (t in c("x", "z", "q")) chk(abs(R10$e[[t]] + sh - bstar[[t]]) < 1e-12, paste("anchored b of untouched target", t, "differs from b*_full"))
chk(A10$n_unident == 0L && A10$n_clipped == 0L, "d = 10: nothing unidentified or clipped")
## the true b of a and b is NOT what per-refit centring gives: the stub level differs by refit, centring removes it, but the centring set changes
## REB-3B per-refit (REP rebuilt on D_-d: a 3, c 2, x 5, z 3, q 2 remain repeat targets; b has 1 choice -> lost -> 0)
repd <- c("a", "c", "x", "z", "q"); lrd <- log(c(a = 3, c = 2, x = 5, z = 3, q = 2))
exp_pc_a <- lrd[["a"]] - mean(lrd)
chk(isTRUE(all.equal(A10$bbar_reb3b_pc, mean(c(exp_pc_a, 0)), tolerance = 1e-12)), "REB-3B per-refit: a centred on the leave-out repeat mean, lost b -> 0")
chk(isTRUE(all.equal(A10$bbar_reb3b_anch, mean(c(exp_a, 0)), tolerance = 1e-12)), "REB-3B anchored: a as FIX-ANCH, lost b -> 0")
chk(isTRUE(all.equal(A10$bbar_reb3b, mean(c(exp_pc_a, 0, 0)), tolerance = 1e-12)), "REB-3B prototype: every d target outside the leave-out repeat set (b, y) -> 0")
## ---- d = 40: target {q}; both q choices are d's -> FE unidentified -> b = 0, flagged ----
R40 <- H$refit_of(c(19L, 20L), D, CH, stub)
A40 <- H$align_of(R40, Td = "q", REP = REP, bstar = bstar)
chk(identical(A40$b_fixanch[["q"]], 0), "an unidentified target (0 remaining choices) gets b = 0")
chk(A40$n_unident == 1L, "the unidentified target is flagged")
chk(identical(A40$bbar_fixanch, 0), "bbar_loo of d = 40 is 0")
## ---- clipping at +-5: a target whose aligned FE exceeds 5 is clipped and counted ----
e2 <- c(a = 9, x = 0, z = 0); b2 <- c(a = 1, x = 0, z = 0)
fb <- H$fixanch_b(e2, H$anchor_shift(e2, b2, c("a", "x", "z"), "a", "a"), "a", c(a = 1))
chk(identical(fb$b[["a"]], 5) && fb$clipped == 1L, "aligned FE 9 is clipped to 5 and counted")
## ---- no anchor targets left must fail loudly ----
chk(inherits(tryCatch(H$anchor_shift(c(a = 1), c(a = 0), "a", "a", character(0)), error = function(e) e), "error"), "empty anchor set must stop")
if (!ok) stop("test_P001_fixanch: FAILED")
cat("test_P001_fixanch: PASS\n")
