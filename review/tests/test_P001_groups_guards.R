## review/tests/test_P001_groups_guards.R -- P-001 (plan §2.3 groups; Appendix A1 guards; §7 decision 5: the zero-drop share > 10% only warns).
## Also checks the L0 escalation-only link rule and the A1(i) cross-source count from an events.rds-like table.
## Run from the repo root: Rscript review/tests/test_P001_groups_guards.R. Every expected answer is written out by hand.
suppressPackageStartupMessages(library(data.table))
source("review/tests/p001_load.R")
H <- p001_helpers(c("parse_dn", "escal_links", "drop_sets", "src_counts", "dispute_groups", "run_guards_pre", "run_guards_post"))
ok <- TRUE; chk <- function(cond, msg) if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); ok <<- FALSE }
## chosen events: t1 x3 (ev 1 d10, ev 2 d20, ev 3 d30); t2 x2 (ev 4, 5 both d40); t3 x2 (ev 6 d50, ev 7 d60); t4 x1 (ev 8 d70)
CH <- data.table(ev_id = 1:8, c1 = c(2L, 20L, 30L, 40L, 40L, 50L, 60L, 70L), c2 = c("1", "1", "1", "2", "2", "3", "3", "4"), yr = 2000L + 0:7,
                 dispnums = c("10", "20", "30", "40", "40", "50", "60", "70"))
CH[, dl := H$parse_dn(dispnums)]
REP <- c("1", "2", "3")
TSl <- list("99" = "1", "10" = "1", "40" = "2", "50" = "3", "70" = "4", "20" = c("1", "3"))
disps <- as.integer(names(TSl))
esc0 <- data.table(ev_id = integer(0), dispnum = integer(0))
dr <- H$drop_sets(CH, disps, esc0)
G <- H$dispute_groups(CH, TSl, REP, dr, disps); setkey(G, dispnum)
truth <- data.table(dispnum = c(10L, 20L, 40L, 50L, 70L, 99L), group = c("informative", "informative", "lost_repeat", "lost_repeat", "not_joint", "no_s1_events"),
                    unident = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE), n_ev_dropped = c(1L, 1L, 2L, 1L, 1L, 0L),
                    n_targets_rep = c(1L, 2L, 1L, 1L, 0L, 1L), n_targets_lost = c(0L, 0L, 1L, 1L, 0L, 0L), n_targets_unident = c(0L, 0L, 1L, 0L, 0L, 0L))
for (v in setdiff(names(truth), "dispnum")) chk(identical(G[J(truth$dispnum), get(v)], truth[[v]]), paste("group table column", v, ":", paste(G[J(truth$dispnum), get(v)], collapse = ",")))
## ---- L0: escalation-only links. events.rds: non-escalation rows carry dispnums; an escalation row with the same (initiator, target, year)
## as ev 2 lists dispute 77 (not in ev 2's dispnums) and dispute 20 (already there) -> exactly one link: (ev 2, d 77)
EV <- data.frame(initiator = c(CH$c1, 20L), target = c(as.integer(CH$c2), 1L), year = c(CH$yr, 2001L), dispnums = c(CH$dispnums, "20;77"),
                 dispnum = c(as.integer(CH$dispnums), 77L), escalation = c(rep(FALSE, 8), TRUE))
esc <- H$escal_links(CH, EV)
chk(identical(esc$ev_id, 2L) && identical(esc$dispnum, 77L), "escal_links should find exactly (ev 2, dispute 77)")
dr2 <- H$drop_sets(CH, c(20L, 77L), esc)
chk(identical(sort(dr2[["77"]]), 2L) && identical(sort(dr2[["20"]]), 2L), "the drop set of 77 must include its escalation-only event")
## ---- A1(i) cross-source count from events.rds (matched on initiator, target, year) ----
sc <- H$src_counts(EV, CH, c(10L, 20L, 40L, 77L, 99L), esc)
chk(identical(unname(sc[c("10", "20", "40", "77", "99")]), c(1L, 1L, 2L, 1L, 0L)), paste("src_counts:", paste(sc, collapse = ",")))
## ---- guards before refits (A1 i, A1 ii) ----
gf <- tempfile()
GP <- data.table(dispnum = 1:20, group = c(rep("informative", 19), "no_s1_events"), n_ev_dropped = c(rep(1L, 19), 0L), n_ev_expected_src = c(rep(1L, 19), 0L), n_O = 0L)
r <- tryCatch(withCallingHandlers(H$run_guards_pre(GP, gf), warning = function(w) stop("unexpected warning: ", conditionMessage(w))), error = function(e) e)
chk(!inherits(r, "error"), paste("clean guard input must pass silently:", if (inherits(r, "error")) conditionMessage(r)))
chk(file.exists(gf) && any(grepl("A1\\(i\\)", readLines(gf))), "the guard file records A1(i)")
G1 <- copy(GP); G1[3, n_ev_expected_src := 2L]
chk(inherits(tryCatch(H$run_guards_pre(G1, tempfile()), error = function(e) e), "error"), "A1(i): an n_ev_dropped / events.rds mismatch must stop")
G2 <- copy(GP); G2[20, n_O := 1L]
chk(inherits(tryCatch(H$run_guards_pre(G2, tempfile()), error = function(e) e), "error"), "A1(ii): a zero-drop dispute with an originator must stop")
G3 <- copy(GP); G3[1:3, `:=`(n_ev_dropped = 0L, n_ev_expected_src = 0L, group = "no_s1_events")]   # 4 of 20 = 20% zero-drop, no originators
wn <- 0L; r3 <- tryCatch(withCallingHandlers(H$run_guards_pre(G3, gf), warning = function(w) { wn <<- wn + 1L; invokeRestart("muffleWarning") }), error = function(e) e)
chk(!inherits(r3, "error"), "A1(ii): zero-drop share > 10% must NOT stop (decision 5)")
chk(wn >= 1L, "A1(ii): zero-drop share > 10% must warn")
chk(any(grepl("WARN", readLines(gf))), "the zero-drop warning is written to the guard file")
## ---- guards after refits (A1 iii): informative disputes whose drop removed a choice of one of their repeat targets must move ----
GQ <- data.table(dispnum = 1:6, group = "informative", moves_expected = TRUE, bbar_full = 1, bbar_loo_fixanch = c(0.5, 0.4, 0.3, 0.2, 1, 1))
r4 <- tryCatch(H$run_guards_post(GQ, gf), error = function(e) e)
chk(!inherits(r4, "error"), "A1(iii): 2 non-moving disputes are listed but do not stop")
chk(any(grepl("5", readLines(gf))) && any(grepl("6", readLines(gf))), "A1(iii): the exceptions are listed")
GQ[4, bbar_loo_fixanch := 1 + 1e-10]
chk(inherits(tryCatch(H$run_guards_post(GQ, tempfile()), error = function(e) e), "error"), "A1(iii): 3 non-moving informative disputes must stop")
GQ2 <- copy(GQ)[4:6, moves_expected := FALSE]
chk(!inherits(tryCatch(H$run_guards_post(GQ2, tempfile()), error = function(e) e), "error"), "A1(iii): disputes whose drop did not touch a repeat target are exempt")
if (!ok) stop("test_P001_groups_guards: FAILED")
cat("test_P001_groups_guards: PASS\n")
