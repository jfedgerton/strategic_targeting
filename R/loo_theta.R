## R/loo_theta.R -- leave-own-dispute-out (loo) check on theta, revised design (P-001; review/robustness_plan_loo.md §2, §3, A1-A4, decisions §7).
## Concern: bbar for dispute d uses stage-1 target FE estimated from ALL events, including d's own choices, which are also stage-2 outcomes.
## Drop set of d (plan §2.1): every stage-1 event whose dispnums contains d (C-001), plus events linked to d only through escalation rows of
##   events.rds (L0; matched on initiator, target, year).
## b rules (REP = targets chosen >= 2 times in the FULL data, held fixed as in joint_fe_draw; b*_full = full FE centred on the REP mean, unclipped):
##   FIX-ANCH (primary, decision 1): refit the target-FE model on D_-d; anchor set A_d = REP minus d's targets minus every target with a dropped
##     chosen event; b_t = e_t - mean_A(e) + mean_A(b*_full), clipped to +-5. A target of d in REP with 0 remaining choices gets b = 0 (flagged
##     "unidentified"). Targets outside REP stay missing (511 sample); the 544 / 3b version gives them 0.
##   REB-3B (alternative, L3): REP rebuilt on D_-d.
##     bbar_loo_reb3b      = the prototype (scratch check_R001_R003.R): per-refit centring on the leave-out repeat mean; every target of d outside
##                           the leave-out repeat set gets 0 (3b fill). Row L511a.
##     bbar_loo_reb3b_pc   = per-refit centring; only targets of d that were in REP and lost repeat status get 0; others outside REP stay missing.
##     bbar_loo_reb3b_anch = as _pc but anchored like FIX-ANCH (same A_d). On the informative disputes _anch equals FIX-ANCH, so L457pc - L457
##                           is the centring (level-shift) component only.
##   Cluster (L6, narrow, decision 4): FIX-ANCH with the drop set extended by every chosen event (c1, c2, yr) with c1 a stage-2 participant of d
##     (A, B or originator in the build), c2 a target of d and |yr - onset year of d| <= 1.
## Groups (plan §2.3, from the full data and REP, no refits): no_s1_events (nothing dropped), lost_repeat (a target of d in REP keeps < 2 choices),
##   informative (the rest of the 511); not_joint = no target of d in REP (the 33 disputes outside the 511; only in the 544 rows).
## Modes:
##   --mode=point   (default) L0, L1 guards, groups, FIX-ANCH and REB-3B, cluster variant, the §2.4 rows, L8. Writes loo_bbar.csv, loo_theta.csv,
##                  loo_guard.txt, loo_O_influence.csv.
##   --mode=placebo L4 matched placebo (A2; --reps4, default 40, seed 123 + rep) and L7 unrelated placebo (--reps7, default 20, seed 123 + rep).
##                  Writes loo_placebo.csv, loo_placebo_theta.csv (column placebo_type = L4 / L7).
##   --mode=boot    L5 (A3): the first --B (default 500) draws of the main-table Bayesian-bootstrap weights (boot_weights, seed 123, prefix-stable).
##                  Checkpoint every 10 draws in loo_boot_draws.rds (resumed only under an identical stamp); --pilot=k runs only draws 1..k and
##                  prints per-draw time, failures and peak worker RSS. Writes loo_theta_boot.csv once all B draws exist.
## Stamp: <out>/loo_theta.stamp holds the md5 of every input and code file plus one line per mode run; a folder made from different inputs or
##   code is refused (use a new --out). SEs in loo_theta.csv are naive (conditional on bbar).
## Usage: Rscript R/loo_theta.R --build=DIR --dump=FILE --positions=FILE --spec=ID --edges_dir=DIR --out=DIR [--mode=point|placebo|boot]
##        [--events=data_entry/events.rds] [--cores=8] [--cell_dir=DIR main-table boot cell, for the F511 / draw checks and bootstrap SEs]
##        [--n_test=k sandbox: refits only for the first k disputes that drop events] [--reps4=40] [--reps7=20] [--B=500] [--pilot=k]
##        [--draws=i,j,... boot debug only: run just these draws (each <= the pilot / B limit); refused if --out holds a checkpoint and --pilot is not set]
## N-007 (boot mode only): an invalid leave-out stage-1 refit is retried once (iter.max 100, warm start from the draw's full stage-1 coefficients);
##   if still invalid, that dispute leaves the full AND loo columns of that draw (paired, N-005). A draw fails only if its full stage-1 fit fails.
##   Per draw: n_refit_fail_first, n_retry_ok, n_dropped, dropped_disp, n_unpaired, n_disp_<column>; totals in loo_guard_boot.txt and loo_theta_boot.csv.
suppressPackageStartupMessages({ library(data.table); library(parallel); library(survival) })

## =========================== helpers (pure; review/tests/test_P001_*.R parse and test them) ===========================
parse_dn <- function(x) lapply(strsplit(as.character(x), ";", fixed = TRUE), function(v) unique(as.integer(v)))
## C-001 rule, kept for reference and tests: an event is d's own if d is any of its source disputes
loo_hits <- function(D, d) { if (!"dispnums" %in% names(D)) stop("stage-1 dump has no dispnums"); vapply(strsplit(D$dispnums, ";", fixed = TRUE), function(x) as.character(d) %in% x, TRUE) }
## L0: chosen events whose (initiator, target, year) matches an escalation row of events.rds that lists a dispute absent from the event's dispnums
escal_links <- function(CH, ev) {
  ev <- as.data.table(ev); es <- ev[escalation == TRUE]
  if (!nrow(es)) return(data.table(ev_id = integer(0), dispnum = integer(0)))
  dl <- parse_dn(es$dispnums); if ("dispnum" %in% names(es)) dl <- mapply(function(a, b) unique(c(a, b)), dl, as.integer(es$dispnum), SIMPLIFY = FALSE)
  L <- data.table(k = rep(paste(es$initiator, es$target, es$year), lengths(dl)), dispnum = unlist(dl))[!is.na(dispnum)]
  m <- merge(CH[, .(ev_id, k = paste(c1, c2, yr), dl)], L, by = "k", allow.cartesian = TRUE)
  if (!nrow(m)) return(data.table(ev_id = integer(0), dispnum = integer(0)))
  m <- m[!mapply(function(d, l) d %in% l, dispnum, dl)]
  unique(m[, .(ev_id = as.integer(ev_id), dispnum = as.integer(dispnum))])[order(ev_id, dispnum)]
}
## drop set per dispute: ev_ids whose dispnums contain d, plus d's escalation-only links (esc from escal_links)
drop_sets <- function(CH, disps, esc) {
  long <- unique(rbind(data.table(ev_id = rep(CH$ev_id, lengths(CH$dl)), d = unlist(CH$dl)), esc[, .(ev_id, d = dispnum)]))
  s <- split(long$ev_id, long$d)
  setNames(lapply(as.character(disps), function(d) { v <- s[[d]]; if (is.null(v)) integer(0) else sort(unique(as.integer(v))) }), as.character(disps))
}
## A1(i): the same count from events.rds alone: non-escalation rows whose dispnums contain d and whose (initiator, target, year) is a chosen
## stage-1 event, plus escalation-only links
src_counts <- function(ev, CH, disps, esc) {
  ne <- as.data.table(ev)[escalation == FALSE]; ne[, k := paste(initiator, target, year)]; ne <- ne[k %in% CH[, paste(c1, c2, yr)]]
  dl <- parse_dn(ne$dispnums)
  long <- unique(rbind(data.table(k = rep(ne$k, lengths(dl)), d = unlist(dl)),
                       merge(esc, CH[, .(ev_id, k = paste(c1, c2, yr))], by = "ev_id")[, .(k, d = dispnum)]))
  n <- long[, .N, by = d]; v <- n$N[match(disps, n$d)]; v[is.na(v)] <- 0L
  setNames(as.integer(v), as.character(disps))
}
## plan §2.3 groups and counts (no refits)
dispute_groups <- function(CH, TSl, REP, drops, disps) {
  nfull <- table(CH$c2)
  rbindlist(lapply(disps, function(d) { dc <- as.character(d); Td <- unique(as.character(TSl[[dc]])); TdR <- intersect(Td, REP)
    de <- drops[[dc]]; if (is.null(de)) de <- integer(0); dt <- CH[ev_id %in% de, c2]
    rem <- vapply(TdR, function(t) as.numeric(nfull[[t]]) - sum(dt == t), 0)
    lost <- sum(rem < 2); un <- sum(rem == 0); n_on <- sum(CH$c2 %in% Td); own <- sum(dt %in% Td)
    grp <- if (!length(TdR)) "not_joint" else if (!length(de)) "no_s1_events" else if (lost > 0) "lost_repeat" else "informative"
    data.table(dispnum = as.integer(d), group = grp, unident = un > 0, n_ev_dropped = length(de), n_targets = length(Td), n_targets_rep = length(TdR),
               n_targets_lost = as.integer(lost), n_targets_unident = as.integer(un), own_share = if (n_on) own / n_on else NA_real_,
               moves_expected = grp == "informative" && any(TdR %in% dt)) }))
}
## A1 guards. pre (before refits): (i) n_ev_dropped equals the events.rds count, stop; (ii) an originator outcome with nothing dropped, stop;
## (ii) zero-drop share > zero_max only WARNS (decision 5). Writes the guard file before stopping.
run_guards_pre <- function(G, file, zero_max = 0.10) {
  G <- G[group != "not_joint"]; bad <- G[n_ev_dropped != n_ev_expected_src]; orz <- G[n_O > 0 & n_ev_dropped == 0]; sh <- mean(G$n_ev_dropped == 0)
  txt <- c(sprintf("A1(i) cross-source count (n_ev_dropped vs events.rds): %d of %d disputes mismatch%s", nrow(bad), nrow(G),
                   if (nrow(bad)) paste0(" -> STOP: ", paste(head(sprintf("%d (%d vs %d)", bad$dispnum, bad$n_ev_dropped, bad$n_ev_expected_src), 20), collapse = ", ")) else ""),
           sprintf("A1(ii) zero-drop disputes with an originator outcome: %d%s", nrow(orz), if (nrow(orz)) paste0(" -> STOP: ", paste(orz$dispnum, collapse = ", ")) else ""),
           sprintf("A1(ii) zero-drop share: %d of %d = %.1f%% (threshold %.0f%%)%s", sum(G$n_ev_dropped == 0), nrow(G), 100 * sh, 100 * zero_max,
                   if (sh > zero_max) " -> WARN (decision 5: warn, do not stop)" else ""))
  writeLines(txt, file)
  if (sh > zero_max) warning(sprintf("zero-drop share %.1f%% exceeds %.0f%%", 100 * sh, 100 * zero_max))
  if (nrow(bad) || nrow(orz)) stop("leave-out guard failed: ", paste(grep("STOP", txt, value = TRUE), collapse = " | "))
  invisible(txt)
}
## post (after refits): (iii) informative disputes whose drop removed a choice of one of their repeat targets must move; list exceptions, stop if > max_nonmove
run_guards_post <- function(G, file, tol = 1e-8, max_nonmove = 2L) {
  ex <- G[moves_expected == TRUE & !(abs(bbar_loo_fixanch - bbar_full) > tol)]
  txt <- sprintf("A1(iii) informative disputes expected to move but |bbar_loo - bbar_full| <= %g: %d of %d%s%s", tol, nrow(ex), sum(G$moves_expected == TRUE),
                 if (nrow(ex)) paste0(" (", paste(ex$dispnum, collapse = ", "), ")") else "", if (nrow(ex) > max_nonmove) " -> STOP" else "")
  cat(txt, "\n", sep = "", file = file, append = TRUE)
  if (nrow(ex) > max_nonmove) stop("leave-out guard failed: ", txt)
  invisible(txt)
}
## one stage-1 refit without a drop set: raw target FE e (any reference level), remaining choice counts per target, targets with a dropped choice
refit_of <- function(drop_ids, D, CH, fitfun) {
  rem <- table(factor(CH[!ev_id %in% drop_ids, c2], levels = sort(unique(CH$c2))))
  list(e = fitfun(D[!ev_id %in% drop_ids]), n_rem = setNames(as.numeric(rem), names(rem)), touched = sort(unique(CH[ev_id %in% drop_ids, c2])))
}
anchor_shift <- function(e, bstar, REP, Td, touched) {
  A <- setdiff(REP, union(Td, touched)); A <- A[A %in% names(e) & A %in% names(bstar)]; A <- A[is.finite(e[A]) & is.finite(bstar[A])]
  if (!length(A)) stop("empty anchor set")
  mean(bstar[A]) - mean(e[A])
}
fixanch_b <- function(e, shift, TdR, n_rem, clip = 5) {
  un <- 0L; cl <- 0L
  b <- vapply(TdR, function(t) { if (n_rem[[t]] == 0) { un <<- un + 1L; return(0) }
    v <- if (t %in% names(e)) e[[t]] + shift else NA_real_
    if (!is.finite(v)) stop("target FE of ", t, " missing despite ", n_rem[[t]], " remaining choice(s)")
    if (abs(v) > clip) cl <<- cl + 1L; min(max(v, -clip), clip) }, 0)
  list(b = setNames(b, TdR), unident = un, clipped = cl)
}
reb3b_b <- function(e, repd, Td, TdR, shift = NULL, clip = 5) {
  if (is.null(shift)) { cc <- repd[repd %in% names(e)]; cc <- cc[is.finite(e[cc])]; if (!length(cc)) stop("no leave-out repeat target"); shift <- -mean(e[cc]) }
  val <- function(t) { v <- if (t %in% names(e)) e[[t]] + shift else NA_real_; if (!is.finite(v)) stop("leave-out repeat target ", t, " has no finite FE"); min(max(v, -clip), clip) }
  list(proto = vapply(Td, function(t) if (t %in% repd) val(t) else 0, 0), lost = vapply(TdR, function(t) if (t %in% repd) val(t) else 0, 0))
}
## all leave-out b rules for dispute d (targets Td) from one refit R
align_of <- function(R, Td, REP, bstar, clip = 5) {
  Td <- unique(as.character(Td)); TdR <- intersect(Td, REP); nrep <- length(setdiff(Td, TdR))
  if (!length(TdR)) return(list(b_fixanch = numeric(0), n_unident = 0L, n_clipped = 0L, bbar_fixanch = NA_real_, bbar_fixanch_3b = 0,
                                bbar_reb3b = NA_real_, bbar_reb3b_pc = NA_real_, bbar_reb3b_anch = NA_real_))
  sh <- anchor_shift(R$e, bstar, REP, Td, R$touched); fb <- fixanch_b(R$e, sh, TdR, R$n_rem, clip)
  repd <- names(R$n_rem)[R$n_rem >= 2]; rp <- reb3b_b(R$e, repd, Td, TdR, NULL, clip); ra <- reb3b_b(R$e, repd, Td, TdR, sh, clip)
  list(b_fixanch = fb$b, n_unident = fb$unident, n_clipped = fb$clipped, bbar_fixanch = mean(fb$b), bbar_fixanch_3b = mean(c(fb$b, rep(0, nrep))),
       bbar_reb3b = mean(rp$proto), bbar_reb3b_pc = mean(rp$lost), bbar_reb3b_anch = mean(ra$lost))
}
## A4 narrow conflict cluster: chosen events with c1 a stage-2 participant of d, c2 a target of d, |yr - onset| <= 1
cluster_events <- function(CH, P, TSl, onset) {
  setNames(lapply(names(TSl), function(dc) { pp <- unique(P[dispnum == as.integer(dc), ccode]); if (!length(pp) || is.na(onset[dc])) return(integer(0))
    sort(CH[c1 %in% pp & c2 %in% as.character(TSl[[dc]]) & abs(yr - onset[[dc]]) <= 1, ev_id]) }), names(TSl))
}
## A2 (L4): candidates d2 != d with >= 1 chosen event on d's targets, not co-listed with d in any event's dispnums, not in d's narrow cluster
l4_candidates <- function(disps, TSl, CH, drops, CL) {
  L <- merge(data.table(d2 = rep(as.integer(names(drops)), lengths(drops)), ev_id = unlist(drops)), CH[, .(ev_id, c2)], by = "ev_id"); own <- list(); cand <- list()
  for (d in disps) { dc <- as.character(d); Td <- as.character(TSl[[dc]])
    own[[dc]] <- as.integer(sum(CH[ev_id %in% drops[[dc]], c2] %in% Td))
    colist <- unique(unlist(CH$dl[vapply(CH$dl, function(l) d %in% l, TRUE)])); incl <- unique(unlist(CH[ev_id %in% CL[[dc]], dl]))
    cand[[dc]] <- L[c2 %in% Td & d2 != d & !d2 %in% colist & !d2 %in% incl, .(n = as.integer(uniqueN(ev_id))), by = d2][order(d2)] }
  list(own = own, cand = cand)
}
## L7: candidates d2 != d with no chosen event on d's targets, matched on the number of events dropped
l7_candidates <- function(disps, TSl, CH, drops) {
  L <- merge(data.table(d2 = rep(as.integer(names(drops)), lengths(drops)), ev_id = unlist(drops)), CH[, .(ev_id, c2)], by = "ev_id"); nev <- L[, .(n = as.integer(uniqueN(ev_id))), by = d2]; own <- list(); cand <- list()
  for (d in disps) { dc <- as.character(d); Td <- as.character(TSl[[dc]]); hit <- unique(L[c2 %in% Td, d2])
    own[[dc]] <- length(drops[[dc]]); cand[[dc]] <- nev[d2 != d & !d2 %in% hit][order(d2)] }
  list(own = own, cand = cand)
}
## closest count; ties broken at random with set.seed(seed) (disputes visited in increasing order, candidates in increasing order); NA if none
placebo_matches <- function(own, cand, seed) {
  set.seed(seed); ds <- sort(as.integer(names(cand)))
  setNames(vapply(ds, function(d) { cd <- cand[[as.character(d)]]; if (is.null(cd) || !nrow(cd)) return(NA_integer_); cd <- cd[order(d2)]
    dist <- abs(cd$n - own[[as.character(d)]]); ti <- cd$d2[dist == min(dist)]; as.integer(if (length(ti) == 1L) ti else ti[sample.int(length(ti), 1L)]) }, 0L), as.character(ds))
}
## A3: the main-table draws (R/s2_07_boot_cells.R, R/main_table.R): dispute list and shared generator boot_weights() (lib/s2_cell.R, seed 123)
boot_disp_all <- function(dD, BX) sort(unique(c(as.data.table(dD)$disp, BX$dispnum)))
loo_weights <- function(disp_all, B) boot_weights(disp_all, B)
## ---- N-007 (decision: option 1, user 2026-12-09; resolves N-005), boot mode only ----
## warm start: full-fit coefficients matched by name onto the leave-out fit's coefficient names; names without a full-fit value get 0
warm_init <- function(nm, c0) { v <- setNames(numeric(length(nm)), nm); h <- intersect(nm, names(c0)); v[h] <- c0[h]; v }
## the stage-1 target-FE fit of R/lib/s2_cell.R s1_fit_fe (same rows, formula, FE levels, weights, validity policy), with the iteration limit
## and the start as arguments. iter_max = 50 and init = NULL reproduce s1_fit_fe exactly (review/tests/test_N007_boot_refits.R (d)).
s1_fit_fe_iter <- function(D, dump, ref_order, iter_max = 50L, init = NULL) {
  tgb <- unique(D[chosen == 1L, c2]); dd <- D[c2 %in% tgb]; dd <- dd[dd[, .(k = .N), by = ev_id][k > 1L], on = "ev_id"]
  dd[, tfe := droplevels(factor(as.character(c2), levels = intersect(ref_order, as.character(tgb))))]
  f <- as.formula(paste("Surv(rep(1, nrow(dd)), chosen) ~", paste(c(s1_terms(dump), dump$Z_cols, "tfe"), collapse = " + "), "+ strata(ev_id)"))
  ini <- NULL
  if (!is.null(init)) {   # coefficient names of this fit (a 0-iteration fit, used only for its names)
    nm <- names(coef(suppressWarnings(coxph(f, data = dd, weights = w, method = "breslow", control = coxph.control(iter.max = 0L)))))
    ini <- warm_init(nm, init) }
  w_ <- character(0)
  m <- withCallingHandlers(if (is.null(ini)) coxph(f, data = dd, weights = w, method = "breslow", control = coxph.control(iter.max = iter_max))   # init = NULL is not 'missing' in coxph
                           else coxph(f, data = dd, weights = w, method = "breslow", init = ini, control = coxph.control(iter.max = iter_max)),
                           warning = function(e) { w_ <<- c(w_, conditionMessage(e)); invokeRestart("muffleWarning") })
  bad <- c(if (any(grepl("converge|infinite|singular", w_, ignore.case = TRUE))) paste(unique(sub(" variable.*$", "", w_)), collapse = " | "),
           if (!all(is.finite(coef(m)))) "non-finite coefficients", if (m$iter >= iter_max) "iteration limit")
  if (length(bad)) stop("stage-1 fit invalid: ", paste(bad, collapse = "; "))
  list(m = m, dd = dd, warnings = w_)
}
## one leave-out refit in a bootstrap draw: first attempt with fit1; if its stage-1 fit fails, one retry with fit2 (more iterations, warm start);
## status ok / retried_ok / dropped. A failure outside the stage-1 fit (alignment) is not retried and drops the dispute.
boot_refit <- function(ids, Td, Dx, bst, fit1, fit2, CH, REP) {
  s1f <- function(ff) function(Dz) tryCatch(ff(Dz), error = function(e) stop(structure(class = c("s1_fail", "error", "condition"), list(message = conditionMessage(e), call = NULL))))
  job <- function(ff) tryCatch({ R <- refit_of(ids, Dx, CH, s1f(ff)); list(bbar = align_of(R, Td, REP, bst)$bbar_fixanch, err = NA_character_, s1 = FALSE) },
                               s1_fail = function(e) list(bbar = NA_real_, err = conditionMessage(e), s1 = TRUE),
                               error = function(e) list(bbar = NA_real_, err = conditionMessage(e), s1 = FALSE))
  r1 <- job(fit1); if (is.na(r1$err)) return(list(status = "ok", bbar = r1$bbar, err1 = NA_character_, err2 = NA_character_))
  if (!r1$s1) return(list(status = "dropped", bbar = NA_real_, err1 = r1$err, err2 = "no retry (not a stage-1 fit failure)"))
  r2 <- job(fit2)
  if (is.na(r2$err)) list(status = "retried_ok", bbar = r2$bbar, err1 = r1$err, err2 = NA_character_) else list(status = "dropped", bbar = NA_real_, err1 = r1$err, err2 = r2$err)
}
## paired columns of a draw: dropped disputes and any dispute without a finite bbar in both columns leave the full AND loo columns (N-005)
boot_pair <- function(bbf, RR, INF) {
  st <- vapply(RR, function(x) x$status, ""); d <- vapply(RR, function(x) as.integer(x$d), 0L); dropped <- sort(d[st == "dropped"])
  bbl <- copy(bbf); kp <- st != "dropped"; v <- setNames(vapply(RR[kp], function(x) x$bbar, 0), d[kp]); bbl[dispnum %in% d[kp], bbar := v[as.character(dispnum)]]
  fb <- bbf[is.finite(bbar), dispnum]; lb <- bbl[is.finite(bbar), dispnum]; keep <- setdiff(intersect(fb, lb), dropped)
  list(cols = list(full511 = bbf[dispnum %in% keep], loo511 = bbl[dispnum %in% keep], full457 = bbf[dispnum %in% keep & dispnum %in% INF], loo457 = bbl[dispnum %in% keep & dispnum %in% INF]),
       n_first_fail = as.integer(sum(st != "ok")), n_retry_ok = as.integer(sum(st == "retried_ok")), dropped = dropped,
       n_unpaired = as.integer(length(setdiff(union(fb, lb), intersect(fb, lb)))))   # finite in one column only (dropped rows keep the full value in both)
}
## one draw: a failed full stage-1 fit (fit0) fails the draw; otherwise refits (run_refits gets the full fit), pairing, stage-2 fits (fq)
boot_draw <- function(Db, fit0, run_refits, bbar_full_of, INF, fq) {
  e0 <- tryCatch(fit0(Db), error = function(e) NULL)
  if (is.null(e0)) return(list(full_fit_ok = FALSE))
  RR <- run_refits(e0); P <- boot_pair(bbar_full_of(e0), RR, INF)
  list(full_fit_ok = TRUE, P = P, vals = lapply(P$cols, fq), RR = RR)
}
## the checkpoint row of a draw
boot_row <- function(b, res, sec, rss_mb, COLS, QL3) {
  out <- setNames(as.list(rep(NA_real_, length(COLS) * length(QL3))), as.vector(outer(COLS, QL3, paste, sep = ":")))
  ok <- isTRUE(res$full_fit_ok); P <- res$P
  if (ok) for (cc in COLS) for (i in seq_along(QL3)) out[[paste(cc, QL3[i], sep = ":")]] <- res$vals[[cc]][i]
  nd <- setNames(lapply(COLS, function(cc) if (ok) as.integer(uniqueN(P$cols[[cc]]$dispnum)) else NA_integer_), paste0("n_disp_", COLS))
  c(list(draw = as.integer(b), full_fit_ok = ok, n_refit_fail_first = if (ok) P$n_first_fail else NA_integer_, n_retry_ok = if (ok) P$n_retry_ok else NA_integer_,
         n_dropped = if (ok) as.integer(length(P$dropped)) else NA_integer_, dropped_disp = if (ok) paste(P$dropped, collapse = ";") else NA_character_,
         n_unpaired = if (ok) P$n_unpaired else NA_integer_), nd, list(sec = sec, worker_rss_mb = rss_mb), out)
}
## totals over draws with a valid full fit; most-dropped disputes by count (ties by dispute number), at most 10
boot_drop_summary <- function(DR) {
  ok <- DR[full_fit_ok == TRUE]; ids <- unlist(strsplit(ok$dropped_disp[ok$n_dropped > 0], ";", fixed = TRUE))
  tb <- if (length(ids)) { t <- data.table(d = as.integer(ids))[, .N, by = d][order(-N, d)]; paste(head(sprintf("%d (%d)", t$d, t$N), 10), collapse = "; ") } else "none"
  S <- list(n_draws = nrow(DR), n_full_fail = as.integer(sum(!DR$full_fit_ok)), n_first_fail = as.integer(sum(ok$n_refit_fail_first)), n_retry_ok = as.integer(sum(ok$n_retry_ok)),
            n_dropped = as.integer(sum(ok$n_dropped)), n_draws_drop = as.integer(sum(ok$n_dropped > 0)), max_drop = if (nrow(ok)) as.integer(max(ok$n_dropped)) else 0L, top = tb)
  S$txt <- sprintf("N-007 leave-out refits over %d draws (%d full-fit failures): %d first-attempt failures, %d rescued by the retry, %d disputes dropped (paired, full and loo) in %d draws, max %d in a draw; most dropped: %s",
                   S$n_draws, S$n_full_fail, S$n_first_fail, S$n_retry_ok, S$n_dropped, S$n_draws_drop, S$max_drop, S$top)
  S
}

## =========================== setup ===========================
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
BUILD <- opt("build"); DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); EDIR <- opt("edges_dir"); OUT <- opt("out")
MODE <- opt("mode", "point"); EVF <- opt("events", "data_entry/events.rds"); CELL <- opt("cell_dir")
CORES <- as.integer(opt("cores", "8")); NTEST <- as.integer(opt("n_test", "0")); REPS4 <- as.integer(opt("reps4", "40")); REPS7 <- as.integer(opt("reps7", "20"))
BB <- as.integer(opt("B", "500")); PILOT <- as.integer(opt("pilot", "0"))
DRAWS <- opt("draws"); if (!is.null(DRAWS)) { DRAWS <- as.integer(strsplit(DRAWS, ",", fixed = TRUE)[[1]]); if (MODE != "boot" || anyNA(DRAWS) || any(DRAWS < 1L)) stop("--draws=i,j,... is a boot-mode debug flag with positive draw numbers") }
stopifnot(!is.null(BUILD), !is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(EDIR), !is.null(OUT), CORES >= 1L, MODE %in% c("point", "placebo", "boot"),
          file.exists(EVF), BB >= 1L, PILOT >= 0L, REPS4 >= 1L, REPS7 >= 1L)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); t0 <- Sys.time()
say <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

## ---- stamp (pattern: the C-003 SIG of R/permutation.R): every input and code file; a folder from other inputs / code is refused ----
SF <- c(dump = DUMPF, positions = POSF, edges = s2_edge_file(SPEC, EDIR), s2_build_files(BUILD, "build"), events = EVF, script = "R/loo_theta.R",
        lib_s2 = "R/lib/s2.R", lib_s2_fit = "R/lib/s2_fit.R", lib_sry = "R/lib/sry.R", lib_s2_cell = "R/lib/s2_cell.R", lib_grid = "R/lib/grid.R")
stopifnot(all(file.exists(SF)))
STAMP <- c(paste0("spec\t", SPEC), sprintf("%s\t%s\t%s", names(SF), unname(tools::md5sum(SF)), unname(SF)))
STF <- file.path(OUT, "loo_theta.stamp"); MODE_LINE <- sprintf("mode\t%s\tB\t%s\tn_test\t%d", MODE, if (MODE == "boot") BB else "NA", NTEST)
if (file.exists(STF)) { old <- readLines(STF); if (!identical(old[!startsWith(old, "mode\t")], STAMP))
  stop(OUT, " holds loo outputs from different inputs or code (", STF, "); use a new --out") }
write_stamp <- function() { old <- if (file.exists(STF)) readLines(STF) else character(0); om <- old[startsWith(old, "mode\t") & !startsWith(old, paste0("mode\t", MODE, "\t"))]
  writeLines(c(STAMP, om, MODE_LINE), paste0(STF, ".tmp")); if (!file.rename(paste0(STF, ".tmp"), STF)) stop("could not write ", STF) }

## ---- inputs (as main_table.R) ----
B <- s2_base(BUILD); W_REF <- B$window; dump <- readRDS(DUMPF)
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
X <- s2_prepare(B, key, R, s2_spec_edges("core", SPEC, EDIR)); D <- s1_prepare(dump, key, R); EV <- readRDS(EVF)
stopifnot(all(c("disp", "dispnums", "ev_id", "chosen", "c1", "c2", "yr", "w") %in% names(D)), "dispnum" %in% names(X), "dispnum" %in% names(B$TS),
          all(c("initiator", "target", "year", "dispnums", "escalation") %in% names(EV)))
CH <- D[chosen == 1L, .(ev_id, c1, c2 = as.character(c2), yr, dispnums, disp)]; stopifnot(!anyDuplicated(CH$ev_id), uniqueN(D$ev_id) == nrow(CH))
CH[, dl := parse_dn(dispnums)]
ref_order <- names(sort(table(CH$c2), decreasing = TRUE)); REP <- ref_order[sort(table(CH$c2), decreasing = TRUE) >= 2]
fit_e <- function(Dx) { s1 <- s1_fit_fe(Dx, dump, ref_order); b1 <- coef(s1$m); be <- b1[grepl("^tfe", names(b1))]; names(be) <- sub("^tfe", "", names(be))
  c(setNames(0, levels(s1$dd$tfe)[1]), be) }
clip5 <- function(v) pmin(pmax(v, -5), 5)
bstar_of <- function(e) { b <- e[names(e) %in% REP & is.finite(e)]; b - mean(b) }   # the joint_fe_cell / joint_fe_draw rule before clipping
TSl <- lapply(split(as.character(B$TS$ccode), B$TS$dispnum), unique)
DISP544 <- sort(unique(X$dispnum)); stopifnot(all(as.character(DISP544) %in% names(TSl)))
bbar_rule <- function(b, ds, fill = FALSE) vapply(ds, function(d) { Td <- TSl[[as.character(d)]]; v <- if (fill) mean(ifelse(Td %in% names(b), b[Td], 0)) else mean(b[intersect(Td, names(b))]); if (is.finite(v)) v else NA_real_ }, 0)
NX <- X[, .(n_O = sum(y == "orig"), n_A = sum(y == "A"), n_B = sum(y == "B")), by = dispnum]
DJ <- lapply(S2_REF_DESIGN, c, "bbar"); QN <- c("A:bbar", "B:bbar", "O:bbar", "B:tie_sum_A", "O:tie_sum_A"); QL <- c("A:theta", "B:theta", "O:theta", "B:ties_to_attacker", "O:ties_to_attacker")
s2_est <- function(bt, w = NULL, vc = TRUE, start_b = NULL) { Xj <- merge(X, bt[is.finite(bbar)], by = "dispnum"); ww <- if (is.null(w)) NULL else as.numeric(w[as.character(Xj$dispnum)])
  f <- fit_mnl(Xj, DJ, "loo", vc = vc, w = ww, start_b = start_b); list(f = f, Xj = Xj) }
fit_row <- function(bt, row, sample, rule) { r <- s2_est(bt); f <- r$f; se <- sqrt(diag(f$V))
  data.table(row = row, sample = sample, bbar_rule = rule, quantity = QL, est = unname(f$b[QN]), se_naive = unname(se[QN]),
             n_disputes = uniqueN(r$Xj$dispnum), n_rows = nrow(r$Xj), n_O = sum(r$Xj$y == "orig")) }

## ---- full fit, REP, b*_full, groups, drop sets (L0) ----
e_full <- fit_e(D); bstar <- bstar_of(e_full); b_full <- clip5(bstar)
BF <- data.table(dispnum = DISP544, bbar_full = bbar_rule(b_full, DISP544), bbar_full_3b = bbar_rule(b_full, DISP544, fill = TRUE))
esc <- escal_links(CH, EV)
ALLD <- sort(unique(c(DISP544, unlist(CH$dl), esc$dispnum)))
drops <- drop_sets(CH, ALLD, esc)
G <- dispute_groups(CH, TSl, REP, drops, DISP544)
DISP <- G[group != "not_joint", dispnum]
stopifnot(identical(DISP, BF[is.finite(bbar_full), dispnum]))   # the 511: disputes with a repeat target = finite full bbar
esc_j <- esc[dispnum %in% DISP]
L0TXT <- sprintf("L0 escalation-only links: %d chosen events linked to %d disputes only through escalation rows; %d of those links (%d events, %d disputes) are in the joint sample%s",
                 uniqueN(esc$ev_id), uniqueN(esc$dispnum), nrow(esc_j), uniqueN(esc_j$ev_id), uniqueN(esc_j$dispnum),
                 if (nrow(esc_j)) " -> added to those disputes' drop sets" else "")
say("%s", L0TXT)
G[, n_ev_escal_only := vapply(dispnum, function(d) sum(esc$dispnum == d), 0L)]   # escal_links keeps only links absent from the event's dispnums
G[, n_ev_expected_src := src_counts(EV, CH, dispnum, esc)]
G <- merge(G, NX, by = "dispnum", all.x = TRUE); G <- merge(G, BF, by = "dispnum")
say("full fit: %d repeat targets; %d stage-2 disputes, %d with a repeat target | groups: %s", length(bstar), length(DISP544), length(DISP),
    paste(sprintf("%s %d", names(table(G$group)), table(G$group)), collapse = ", "))
## sibling-MID cluster (A4 narrow): participants from the build's reference rows (as the red-team check chk3.R)
P <- B$X[y %in% c("A", "B", "orig"), .(dispnum, ccode, y)]
onset <- unique(B$row0[, .(dispnum, onset_year)]); stopifnot(!anyDuplicated(onset$dispnum)); onset <- setNames(onset$onset_year, onset$dispnum)
CL <- cluster_events(CH, P, TSl[as.character(DISP544)], onset)
drops_cl <- setNames(lapply(as.character(DISP544), function(dc) sort(unique(c(drops[[dc]], CL[[dc]])))), as.character(DISP544))
G[, n_ev_cluster := vapply(as.character(dispnum), function(dc) length(setdiff(drops_cl[[dc]], drops[[dc]])), 0L)]
## originator rows with a sibling-MID event (a cluster event NOT tagged with d), as chk3.R
G[, sib_orig := vapply(as.character(dispnum), function(dc) { o <- P[dispnum == as.integer(dc) & y == "orig", ccode]
  e <- CH[ev_id %in% CL[[dc]] & c1 %in% o]; as.integer(uniqueN(e[!vapply(dl, function(l) as.integer(dc) %in% l, TRUE), c1])) }, 0L)]
GF <- file.path(OUT, if (MODE == "point") "loo_guard.txt" else sprintf("loo_guard_%s.txt", MODE))
run_guards_pre(G, GF)
cat(L0TXT, "\n", sep = "", file = GF, append = TRUE)
INF <- G[group == "informative", dispnum]
REF <- if (!is.null(CELL)) fread(file.path(CELL, "point.csv")) else NULL
MJ <- NULL
if (!is.null(CELL)) { DRA <- unlist(lapply(sort(list.files(CELL, pattern = "^draws_.*\\.rds$", full.names = TRUE)), function(f) readRDS(f)$draws), recursive = FALSE)
  MJ <- do.call(rbind, lapply(DRA, function(x) if (is.numeric(x) && all(QN[1:3] %in% names(x))) x[QN[1:3]] else rep(NA_real_, 3))); colnames(MJ) <- QN[1:3] }
REFD <- G[group %in% c("informative", "lost_repeat"), dispnum]   # disputes that drop events (the 511 minus no_s1_events)

## one refit per drop set, all leave-out rules; errors are recorded per job (refit failures)
loo_job <- function(ids, Td, Dx, bst) tryCatch({ R <- refit_of(ids, Dx, CH, fit_e); a <- align_of(R, Td, REP, bst); a$err <- NA_character_; a },
  error = function(e) list(err = conditionMessage(e)))

## =========================== point mode ===========================
if (MODE == "point") {
  DL <- if (NTEST > 0L) head(REFD, NTEST) else REFD
  CLD <- G[dispnum %in% (if (NTEST > 0L) DL else DISP) & n_ev_cluster > 0, dispnum]   # disputes whose cluster drop set adds events to the own one
  jobs <- c(lapply(DL, function(d) list(kind = "own", d = d)), lapply(CLD, function(d) list(kind = "cluster", d = d)))
  say("leave-out refits: %d own, %d cluster (cores %d)%s", length(DL), length(CLD), CORES, if (NTEST > 0L) sprintf(" [n_test = %d]", NTEST) else "")
  t1 <- Sys.time()
  RES <- mclapply(jobs, function(j) { dc <- as.character(j$d); ids <- if (j$kind == "own") drops[[dc]] else drops_cl[[dc]]
    c(list(kind = j$kind, d = j$d), loo_job(ids, TSl[[dc]], D, bstar)) }, mc.cores = CORES, mc.preschedule = FALSE)
  say("refits took %.1f min", as.numeric(difftime(Sys.time(), t1, units = "mins")))
  lost <- !vapply(RES, function(x) is.list(x) && !is.null(x$kind), TRUE); if (any(lost)) stop(sum(lost), " refit jobs lost to workers")
  get1 <- function(kind, v) { r <- RES[vapply(RES, function(x) x$kind == kind, TRUE)]; setNames(vapply(r, function(x) if (is.null(x[[v]])) NA_real_ else as.numeric(x[[v]]), 0), vapply(r, function(x) as.character(x$d), "")) }
  errs <- RES[vapply(RES, function(x) !is.na(x$err), TRUE)]
  LB <- copy(G)
  for (v in c("bbar_fixanch", "bbar_fixanch_3b", "bbar_reb3b", "bbar_reb3b_pc", "bbar_reb3b_anch", "n_unident", "n_clipped")) {
    x <- get1("own", v); LB[, (paste0("loo_", v)) := x[as.character(dispnum)]] }
  xc <- get1("cluster", "bbar_fixanch"); LB[, bbar_loo_cluster := xc[as.character(dispnum)]]
  setnames(LB, c("loo_bbar_fixanch", "loo_bbar_fixanch_3b", "loo_bbar_reb3b", "loo_bbar_reb3b_pc", "loo_bbar_reb3b_anch", "loo_n_unident", "loo_n_clipped"),
           c("bbar_loo_fixanch", "bbar_loo_fixanch_3b", "bbar_loo_reb3b", "bbar_loo_reb3b_pc", "bbar_loo_reb3b_anch", "n_targets_unident_fixanch", "n_clipped"))
  LB[, err := NA_character_]
  for (x in errs) LB[dispnum == x$d, err := paste0(if (!is.na(err)) paste0(err, " | ") else "", x$kind, ": ", x$err)]
  ## zero-drop disputes: bbar_loo = bbar_full by definition (A1 ii); REB-3B prototype: the full 3b bbar; the 33 outside the 511: 3b full (all targets 0)
  zd <- LB$group == "no_s1_events"
  LB[zd, `:=`(bbar_loo_fixanch = bbar_full, bbar_loo_fixanch_3b = bbar_full_3b, bbar_loo_reb3b = bbar_full_3b, bbar_loo_reb3b_pc = bbar_full, bbar_loo_reb3b_anch = bbar_full, n_clipped = 0, n_targets_unident_fixanch = 0)]
  LB[group == "not_joint", bbar_loo_fixanch_3b := bbar_full_3b]
  LB[is.na(bbar_loo_cluster) & dispnum %in% DISP & n_ev_cluster == 0, bbar_loo_cluster := bbar_loo_fixanch]   # cluster drop set = own drop set
  tested <- if (NTEST > 0L) c(DL, LB[zd, dispnum]) else DISP544
  LB[, tested := dispnum %in% tested]
  LB <- LB[, .(dispnum, group, n_ev_dropped, n_ev_expected_src, n_ev_escal_only, n_targets, n_targets_rep, n_targets_lost, n_targets_unident, n_clipped, own_share, n_O, n_A, n_B,
               bbar_full, bbar_loo_fixanch, bbar_loo_reb3b, bbar_loo_reb3b_anch, bbar_loo_reb3b_pc, bbar_loo_cluster, err,
               bbar_full_3b, bbar_loo_fixanch_3b, n_targets_unident_fixanch, n_ev_cluster, sib_orig, moves_expected, tested)]
  fwrite(LB, file.path(OUT, "loo_bbar.csv"))
  n_err <- length(errs); say("refit errors: %d of %d jobs", n_err, length(jobs))
  if (n_err > 0.05 * length(jobs)) stop(sprintf("too many leave-out refit errors (%d of %d); first: %s", n_err, length(jobs), errs[[1]]$err))
  run_guards_post(LB[tested == TRUE & dispnum %in% DISP], GF)
  ## ---- stage 2 rows (plan §2.4) ----
  bt <- function(v, ds) LB[dispnum %in% ds, .(dispnum, bbar = get(v))]
  F511 <- fit_row(bt("bbar_full", DISP), "F511", "511", "full")
  if (!is.null(REF)) { pe <- REF[stage == "S2" & axis == "theta", setNames(est, alt)]; d0 <- max(abs(F511[1:3, est] - pe[c("A", "B", "O")]))
    say("F511 vs the main point fit (%s): max |diff| theta %.2e", file.path(CELL, "point.csv"), d0); if (d0 > 1e-6) stop("F511 does not reproduce the main fit") }
  ROWS <- list(F511, fit_row(bt("bbar_full", INF), "F457", "457", "full"), fit_row(bt("bbar_full_3b", DISP544), "F544", "544", "full_3b"))
  if (NTEST == 0L) ROWS <- c(ROWS, list(
    fit_row(bt("bbar_loo_fixanch", DISP), "L511", "511", "fixanch"), fit_row(bt("bbar_loo_reb3b", DISP), "L511a", "511", "reb3b"),
    fit_row(bt("bbar_loo_fixanch", INF), "L457", "457", "fixanch"), fit_row(bt("bbar_loo_reb3b_pc", INF), "L457pc", "457", "reb3b_pc"),
    fit_row(bt("bbar_loo_fixanch_3b", DISP544), "L544", "544", "fixanch_3b"),
    fit_row(bt("bbar_loo_cluster", DISP), "L6_511", "511", "cluster_fixanch"), fit_row(bt("bbar_loo_cluster", INF), "L6_457", "457", "cluster_fixanch")))
  TH <- rbindlist(ROWS); fwrite(TH, file.path(OUT, "loo_theta.csv"))
  print(dcast(TH, quantity ~ row, value.var = "est")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)])
  ## ---- L8: stage-2-only leave-one-dispute-out of theta with the full bbar fixed ----
  L8D <- if (NTEST > 0L) head(DISP, NTEST) else DISP
  B511 <- bt("bbar_full", DISP); f511 <- s2_est(B511, vc = FALSE)$f$b
  L8 <- rbindlist(mclapply(L8D, function(d) { b <- tryCatch(s2_est(B511[dispnum != d], vc = FALSE, start_b = f511)$f$b[QN[1:3]], error = function(e) rep(NA_real_, 3))
    data.table(dispnum = d, A_theta_minus_d = b[[1]], B_theta_minus_d = b[[2]], O_theta_minus_d = b[[3]]) }, mc.cores = CORES, mc.preschedule = FALSE))
  L8 <- merge(LB[, .(dispnum, group, n_O, sib_orig)], L8, by = "dispnum")[, infl_O := f511[["O:bbar"]] - O_theta_minus_d]
  fwrite(L8, file.path(OUT, "loo_O_influence.csv"))
  ## ---- guard / diagnostics file ----
  gd <- function(ds, v) mean(LB[dispnum %in% ds, get(v)], na.rm = TRUE)
  LR <- G[group == "lost_repeat", dispnum]
  txt <- c(sprintf("groups (511): %s; unidentified (lost_repeat subflag): %d disputes, %d targets", paste(sprintf("%s %d", names(table(G[group != "not_joint", group])), table(G[group != "not_joint", group])), collapse = ", "),
                   sum(G$unident), sum(G$n_targets_unident)),
           sprintf("refits: %d own, %d cluster, %d errors%s", length(DL), length(CLD), n_err, if (NTEST > 0L) sprintf(" [TEST MODE n_test = %d: loo rows, L3 and L6 not computed]", NTEST) else ""),
           sprintf("FIX-ANCH: clips binding %d (targets), unidentified targets %d", sum(LB$n_clipped, na.rm = TRUE), sum(LB$n_targets_unident_fixanch, na.rm = TRUE)),
           sprintf("F27/L27 lost_repeat descriptives (no fit): %d disputes, n_O %d, n_A %d, n_B %d, mean bbar_full %.3f, mean bbar_loo_fixanch %.3f, mean bbar_loo_reb3b %.3f",
                   length(LR), sum(LB[dispnum %in% LR, n_O]), sum(LB[dispnum %in% LR, n_A]), sum(LB[dispnum %in% LR, n_B]), gd(LR, "bbar_full"), gd(LR, "bbar_loo_fixanch"), gd(LR, "bbar_loo_reb3b")),
           sprintf("informative: mean (loo - full) %.4f, share lowered %.3f; FIX-ANCH vs anchored REB-3B differ on %d informative disputes",
                   LB[dispnum %in% INF & tested, mean(bbar_loo_fixanch - bbar_full, na.rm = TRUE)], LB[dispnum %in% INF & tested, mean(bbar_loo_fixanch < bbar_full, na.rm = TRUE)],
                   LB[dispnum %in% INF & tested, sum(abs(bbar_loo_fixanch - bbar_loo_reb3b_anch) > 1e-12, na.rm = TRUE)]),
           sprintf("L6 narrow cluster: %d cluster events (%d not in the own drop set) over %d disputes; sibling-MID originator states (originators with a cluster event not tagged d) %d in %d disputes",
                   uniqueN(unlist(CL)), sum(G$n_ev_cluster), sum(G$n_ev_cluster > 0), sum(G$sib_orig), sum(G$sib_orig > 0)),
           { GC <- dispute_groups(CH, TSl, REP, drops_cl, DISP); sprintf("L6 groups recomputed with the cluster drop set (511): %s; unidentified %d disputes (L6_457 is fitted on the main informative set)",
             paste(sprintf("%s %d", names(table(GC$group)), table(GC$group)), collapse = ", "), sum(GC$unident)) })
  if (NTEST == 0L) {
    se_b <- if (!is.null(MJ)) apply(MJ, 2, function(x) sd(x[is.finite(x)])) else NULL
    for (q in c("A:theta", "B:theta", "O:theta")) { a <- TH[row == "L457pc" & quantity == q, est]; b <- TH[row == "L457" & quantity == q, est]
      s <- if (is.null(se_b)) NA_real_ else se_b[[sub(":theta", ":bbar", q)]]
      txt <- c(txt, sprintf("L3 level shift %s: L457pc - L457 = %.4f; 0.25 x full-bbar bootstrap SE = %s%s", q, a - b, if (is.finite(s)) sprintf("%.4f", 0.25 * s) else "NA (no --cell_dir)",
                            if (is.finite(s) && abs(a - b) > 0.25 * s) " -> FAIL (anchoring not harmless)" else "")) }
    for (q in c("A:theta", "B:theta", "O:theta")) txt <- c(txt, sprintf("L6 %s: L6_511 - L511 = %.4f; L6_457 - L457 = %.4f (compare with 0.5 x the L5 SE once L5 has run)", q,
      TH[row == "L6_511" & quantity == q, est] - TH[row == "L511" & quantity == q, est], TH[row == "L6_457" & quantity == q, est] - TH[row == "L457" & quantity == q, est]))
    gap <- F511[quantity == "O:theta", est] - TH[row == "L511" & quantity == "O:theta", est]
    txt <- c(txt, sprintf("L8 O:theta gap F511 - L511 = %.4f; sum of stage-2 leave-one-out influence: lost_repeat %.4f (share %.2f), sibling-MID originator disputes %.4f (share %.2f), all %.4f",
                          gap, sum(L8[group == "lost_repeat", infl_O], na.rm = TRUE), sum(L8[group == "lost_repeat", infl_O], na.rm = TRUE) / gap,
                          sum(L8[sib_orig > 0, infl_O], na.rm = TRUE), sum(L8[sib_orig > 0, infl_O], na.rm = TRUE) / gap, sum(L8$infl_O, na.rm = TRUE)))
  }
  cat(txt, sep = "\n", file = GF, append = TRUE); cat(readLines(GF), sep = "\n")
  write_stamp(); say("LOO_THETA_DONE point %s (%.1f min)", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

## =========================== placebo mode (L4, L7) ===========================
if (MODE == "placebo") {
  C4 <- l4_candidates(INF, TSl, CH, drops, CL); C7 <- l7_candidates(INF, TSl, CH, drops)
  M4 <- lapply(seq_len(REPS4), function(r) placebo_matches(C4$own, C4$cand, 123 + r)); M7 <- lapply(seq_len(REPS7), function(r) placebo_matches(C7$own, C7$cand, 123 + r))
  PL <- rbind(rbindlist(lapply(seq_len(REPS4), function(r) data.table(placebo_type = "L4", rep = r, dispnum = as.integer(names(M4[[r]])), placebo_disp = unname(M4[[r]])))),
              rbindlist(lapply(seq_len(REPS7), function(r) data.table(placebo_type = "L7", rep = r, dispnum = as.integer(names(M7[[r]])), placebo_disp = unname(M7[[r]])))))
  U <- sort(unique(na.omit(PL$placebo_disp)))
  say("placebo: %d informative disputes; L4 %d reps, L7 %d reps; %d distinct placebo disputes to refit (cores %d)", length(INF), REPS4, REPS7, length(U), CORES)
  t1 <- Sys.time()
  RF <- mclapply(U, function(d2) tryCatch(refit_of(drops[[as.character(d2)]], D, CH, fit_e), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)
  names(RF) <- as.character(U); say("placebo refits took %.1f min", as.numeric(difftime(Sys.time(), t1, units = "mins")))
  bad <- U[!vapply(RF, is.list, TRUE)]; if (length(bad) > 0.05 * length(U)) stop(sprintf("too many placebo refit errors (%d of %d)", length(bad), length(U)))
  BFm <- setNames(G$bbar_full, G$dispnum); NCH <- table(CH$c2)
  PL[, `:=`(own_n = ifelse(placebo_type == "L4", vapply(as.character(dispnum), function(dc) C4$own[[dc]], 0L), vapply(as.character(dispnum), function(dc) C7$own[[dc]], 0L)),
            n_ev_dropped = ifelse(is.na(placebo_disp), NA_integer_, vapply(as.character(placebo_disp), function(dc) length(drops[[dc]]), 0L)),
            n_choices_on_Td_dropped = mapply(function(d, d2) if (is.na(d2)) NA_integer_ else as.integer(sum(CH[ev_id %in% drops[[as.character(d2)]], c2] %in% TSl[[as.character(d)]])), dispnum, placebo_disp),
            bbar_full = BFm[as.character(dispnum)])]
  PL[, `:=`(bbar_placebo = mapply(function(d, d2) { if (is.na(d2)) return(BFm[[as.character(d)]]); Rr <- RF[[as.character(d2)]]; if (!is.list(Rr)) return(NA_real_)
    tryCatch(align_of(Rr, TSl[[as.character(d)]], REP, bstar)$bbar_fixanch, error = function(e) NA_real_) }, dispnum, placebo_disp), err = ifelse(placebo_disp %in% bad, "placebo refit failed", NA_character_))]
  fwrite(PL, file.path(OUT, "loo_placebo.csv"))
  F457 <- s2_est(G[dispnum %in% INF, .(dispnum, bbar = bbar_full)], vc = TRUE); f457 <- F457$f$b; se457 <- sqrt(diag(F457$f$V))
  keys <- unique(PL[, .(placebo_type, rep)])
  PT <- rbindlist(mclapply(seq_len(nrow(keys)), function(i) { k <- keys[i]; bt <- PL[placebo_type == k$placebo_type & rep == k$rep, .(dispnum, bbar = bbar_placebo)]
    b <- tryCatch(s2_est(bt, vc = FALSE, start_b = f457)$f$b[QN], error = function(e) setNames(rep(NA_real_, length(QN)), QN))
    data.table(placebo_type = k$placebo_type, rep = k$rep, quantity = QL, est = unname(b), est_F457 = unname(f457[QN]), delta = unname(b - f457[QN]), n_bbar_na = sum(!is.finite(bt$bbar))) },
    mc.cores = CORES, mc.preschedule = FALSE))
  fwrite(PT, file.path(OUT, "loo_placebo_theta.csv"))
  m4 <- PL[placebo_type == "L4"]; m7 <- PL[placebo_type == "L7"]
  txt <- c(sprintf("L4 matching: %d of %d dispute-reps without a candidate; exact match on choices removed %.3f; mean |own - placebo| %.3f; distinct placebo disputes %d",
                   sum(is.na(m4$placebo_disp)), nrow(m4), mean(m4$own_n == m4$n_choices_on_Td_dropped, na.rm = TRUE), mean(abs(m4$own_n - m4$n_choices_on_Td_dropped), na.rm = TRUE), uniqueN(na.omit(m4$placebo_disp))),
           sprintf("L7 matching: %d without a candidate; exact match on events dropped %.3f; mean |own - placebo| %.3f", sum(is.na(m7$placebo_disp)), mean(m7$own_n == m7$n_ev_dropped, na.rm = TRUE),
                   mean(abs(m7$own_n - m7$n_ev_dropped), na.rm = TRUE)),
           sprintf("placebo refit errors: %d of %d", length(bad), length(U)))
  own <- if (file.exists(file.path(OUT, "loo_theta.csv"))) fread(file.path(OUT, "loo_theta.csv")) else NULL
  for (q in c("A:theta", "B:theta", "O:theta")) { x <- PT[placebo_type == "L4" & quantity == q, delta]; bd <- quantile(x, c(.05, .95), na.rm = TRUE)
    dO <- if (!is.null(own) && all(c("L457", "F457") %in% own$row)) own[row == "L457" & quantity == q, est] - own[row == "F457" & quantity == q, est] else NA_real_
    txt <- c(txt, sprintf("L4 %s: placebo delta band (5%%, 95%%) [%.4f, %.4f], median %.4f; own delta (L457 - F457, from loo_theta.csv) %s%s", q, bd[1], bd[2], median(x, na.rm = TRUE),
                          if (is.finite(dO)) sprintf("%.4f", dO) else "NA (run --mode=point into this folder first)", if (is.finite(dO)) if (dO < bd[1] || dO > bd[2]) " -> OUTSIDE the band" else " -> inside the band" else "")) }
  sh7 <- m7[, mean(bbar_placebo - bbar_full, na.rm = TRUE), by = rep]$V1
  txt <- c(txt, sprintf("L7 mean bbar shift on the 457 per rep: range [%.4f, %.4f]%s", min(sh7), max(sh7), if (any(abs(sh7) > 0.02)) " -> FAIL (outside +-0.02)" else ""))
  for (q in c("A:theta", "B:theta", "O:theta")) { x <- PT[placebo_type == "L7" & quantity == q, delta]; s <- se457[[QN[match(q, QL)]]]
    txt <- c(txt, sprintf("L7 %s: max |delta| %.4f vs 0.1 x naive SE %.4f%s", q, max(abs(x), na.rm = TRUE), 0.1 * s, if (max(abs(x), na.rm = TRUE) > 0.1 * s) " -> FAIL" else "")) }
  cat(txt, sep = "\n", file = GF, append = TRUE); cat(readLines(GF), sep = "\n")
  write_stamp(); say("LOO_THETA_DONE placebo %s (%.1f min)", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

## =========================== boot mode (L5) ===========================
if (MODE == "boot") {
  disp_all <- boot_disp_all(dump$D, B$X); MM <- loo_weights(disp_all, BB)
  CKF <- file.path(OUT, "loo_boot_draws.rds"); SIGB <- c(STAMP, sprintf("mode\tboot\tB\t%d", BB))
  DR <- NULL
  if (file.exists(CKF)) { z <- readRDS(CKF); if (!identical(z$sig, SIGB)) stop(CKF, " was made from different inputs, code or B; use a new --out"); DR <- z$rows
    say("resuming: %d draws in %s", nrow(DR), CKF) }
  save_ck <- function() { saveRDS(list(sig = SIGB, rows = DR), paste0(CKF, ".tmp")); if (!file.rename(paste0(CKF, ".tmp"), CKF)) stop("could not write ", CKF) }
  NMAX <- if (PILOT > 0L) min(PILOT, BB) else BB; todo <- setdiff(seq_len(NMAX), DR$draw)
  if (!is.null(DRAWS)) { if (PILOT == 0L && file.exists(CKF)) stop("--draws is a debug flag: refused for an --out that holds a checkpoint (", CKF, ") unless --pilot is set")
    if (any(DRAWS > NMAX)) stop("--draws beyond the run's limit of ", NMAX, " draws"); todo <- setdiff(sort(unique(DRAWS)), DR$draw) }
  COLS <- c("full511", "loo511", "full457", "loo457")
  rss_kb <- function() tryCatch(as.numeric(system2("ps", c("-o", "rss=", "-p", Sys.getpid()), stdout = TRUE)), error = function(e) NA_real_, warning = function(w) NA_real_)
  say("bootstrap: B = %d, draws to run now %d (of %d), %d refits per draw, cores %d", BB, length(todo), NMAX, length(REFD), CORES)
  ## the full stage-1 fit of a draw keeps its coefficients (warm start of the N-007 retry); e is computed exactly as fit_e
  fit_e_coef <- function(Dx) { s1 <- s1_fit_fe(Dx, dump, ref_order); b1 <- coef(s1$m); be <- b1[grepl("^tfe", names(b1))]; names(be) <- sub("^tfe", "", names(be))
    list(e = c(setNames(0, levels(s1$dd$tfe)[1]), be), coef = b1) }
  fit_e_warm <- function(Dx, c0) { s1 <- s1_fit_fe_iter(Dx, dump, ref_order, iter_max = 100L, init = c0); b1 <- coef(s1$m); be <- b1[grepl("^tfe", names(b1))]
    names(be) <- sub("^tfe", "", names(be)); c(setNames(0, levels(s1$dd$tfe)[1]), be) }
  fq <- function(bt, m) tryCatch({ b <- s2_est(bt, w = m, vc = FALSE)$f$b; if (!"A:bbar" %in% names(b)) stop("bbar dropped"); unname(b[QN[1:3]]) }, error = function(e) rep(NA_real_, 3))
  draw_one <- function(b) { m <- MM[[b]]; tb <- Sys.time()
    Db <- copy(D); Db[, w := w * m[as.character(disp)]]; Db <- Db[w > 0]   # stage 1 reweighted by the primary dispute, as joint_fe_draw
    run_refits <- function(e0) { bs <- bstar_of(e0$e)
      RR <- mclapply(REFD, function(d) { dc <- as.character(d)
        c(list(d = d), boot_refit(drops[[dc]], TSl[[dc]], Db, bs, fit_e, function(Dx) fit_e_warm(Dx, e0$coef), CH, REP), list(rss = if (PILOT > 0L) rss_kb() else NA_real_)) },
        mc.cores = CORES, mc.preschedule = FALSE)
      lost <- !vapply(RR, function(x) is.list(x) && !is.null(x$status), TRUE)
      if (any(lost)) stop(sprintf("draw %d: %d leave-out refit jobs lost to workers (not a numerical failure; rerun to resume)", b, sum(lost)))
      RR }
    res <- boot_draw(Db, fit_e_coef, run_refits, function(e0) data.table(dispnum = DISP, bbar = bbar_rule(clip5(bstar_of(e0$e)), DISP)), INF, function(bt) fq(bt, m))
    rss <- if (PILOT > 0L && res$full_fit_ok) suppressWarnings(max(vapply(res$RR, function(x) x$rss, 0), na.rm = TRUE)) else NA_real_
    if (res$full_fit_ok) { bad <- Filter(function(x) x$status != "ok", res$RR)
      for (x in bad) say("  draw %d dispute %d: %s | first: %s%s", b, x$d, x$status, x$err1, if (!is.na(x$err2)) paste0(" | retry: ", x$err2) else "") }
    as.data.table(boot_row(b, res, as.numeric(difftime(Sys.time(), tb, units = "secs")), rss / 1024, COLS, QL[1:3])) }
  for (b in todo) { r <- tryCatch(draw_one(b), error = function(e) { if (!is.null(DR)) save_ck(); stop(e) }); DR <- rbind(DR, r, fill = TRUE)
    say("draw %d: %.0f s, leave-out refits: first-attempt failures %s, rescued %s, dropped %s%s; n disputes full/loo 511 %s / %s; theta A full/loo %.3f / %.3f%s", b, r$sec,
        r$n_refit_fail_first, r$n_retry_ok, r$n_dropped, if (isTRUE(r$n_dropped > 0)) sprintf(" (%s)", r$dropped_disp) else "", r$n_disp_full511, r$n_disp_loo511,
        r[["full511:A:theta"]], r[["loo511:A:theta"]], if (PILOT > 0L) sprintf(", peak worker RSS %.0f MB", r$worker_rss_mb) else "")
    if (b %% 10L == 0L || b == max(todo)) save_ck() }
  setorder(DR, draw)
  if (!is.null(MJ)) { nd0 <- !is.na(DR$n_dropped) & DR$n_dropped == 0L   # a draw with a dropped dispute has a smaller full-511 sample than the main-table draw (N-007)
    k <- DR$draw[DR$draw <= nrow(MJ) & nd0]; A <- as.matrix(DR[match(k, draw), paste0("full511:", QL[1:3]), with = FALSE]); M0 <- MJ[k, , drop = FALSE]
    dd <- abs(A - M0); dd <- dd[is.finite(dd)]; say("full-511 theta vs the main-table draws (%s): %d draws compared (%d with a dropped dispute not comparable), max |diff| %.2e", CELL, length(k),
                                                    sum(DR$draw <= nrow(MJ) & !is.na(DR$n_dropped) & DR$n_dropped > 0L), if (length(dd)) max(dd) else NA)
    if (length(dd) && max(dd) > 1e-6) stop("bootstrap draws do not reproduce the main-table draws") }
  SD <- boot_drop_summary(DR); say("%s", SD$txt); cat(SD$txt, "\n", sep = "", file = GF, append = TRUE)
  if (PILOT > 0L) { say("PILOT: %d draws; mean %.0f s / draw (projected %.1f h for B = %d); draws with a dropped dispute %d; full-fit failures %d; peak worker RSS %.0f MB",
                        nrow(DR), mean(DR$sec), mean(DR$sec) * BB / 3600, BB, SD$n_draws_drop, SD$n_full_fail, suppressWarnings(max(DR$worker_rss_mb, na.rm = TRUE)))
    write_stamp(); say("LOO_THETA_PILOT_DONE %s", OUT); quit(save = "no") }
  if (nrow(DR) < BB) { say("only %d of %d draws present; rerun to finish", nrow(DR), BB); quit(save = "no", status = 3) }
  DR <- DR[draw <= BB]
  ## point estimates of the four columns (unweighted refits, as point mode)
  say("point estimates for the boot table: %d leave-out refits", length(REFD))
  RP <- mclapply(REFD, function(d) loo_job(drops[[as.character(d)]], TSl[[as.character(d)]], D, bstar), mc.cores = CORES, mc.preschedule = FALSE)
  if (any(!vapply(RP, function(x) is.list(x) && is.na(x$err), TRUE))) stop("a point leave-out refit failed")
  bbf <- G[dispnum %in% DISP, .(dispnum, bbar = bbar_full)]; bbl <- copy(bbf); v <- setNames(vapply(RP, function(x) x$bbar_fixanch, 0), REFD); bbl[dispnum %in% REFD, bbar := v[as.character(dispnum)]]
  PE <- list(full511 = s2_est(bbf, vc = FALSE)$f$b, loo511 = s2_est(bbl, vc = FALSE)$f$b, full457 = s2_est(bbf[dispnum %in% INF], vc = FALSE)$f$b, loo457 = s2_est(bbl[dispnum %in% INF], vc = FALSE)$f$b)
  nfail <- sum(!DR$full_fit_ok)   # N-007: only a failed full stage-1 fit fails a draw (leave-out refit failures are retried or dropped, paired)
  qci <- function(x, est, p) { x <- x[is.finite(x)]; if (!is.finite(est) || length(x) < 0.8 * BB) return(c(NA, NA)); unname(quantile(x, p)) }
  bc <- function(x, est) { x <- x[is.finite(x)]; if (!is.finite(est) || length(x) < 0.8 * BB) return(c(NA, NA)); z0 <- qnorm(mean(x < est)); if (!is.finite(z0)) return(c(NA, NA))
    unname(quantile(x, pnorm(2 * z0 + qnorm(c(.025, .975))))) }   # as main_table.R bc_ci
  OUTB <- rbindlist(lapply(COLS, function(cc) rbindlist(lapply(1:3, function(i) { q <- QL[i]; x <- DR[[paste(cc, q, sep = ":")]]; est <- unname(PE[[cc]][QN[i]])
    pc <- qci(x, est, c(.025, .975)); bcv <- bc(x, est)
    df <- if (startsWith(cc, "loo")) { y <- x - DR[[paste(sub("loo", "full", cc), q, sep = ":")]]; qci(y, est, c(.025, .975)) } else c(NA, NA)
    data.table(column = cc, sample = sub("^(full|loo)", "", cc), quantity = q, est = est, boot_median = median(x[is.finite(x)]), pct_lo = pc[1], pct_hi = pc[2], bc_lo = bcv[1], bc_hi = bcv[2],
               diff_lo = df[1], diff_hi = df[2], n_draws = sum(is.finite(x)), n_fail = nfail, n_refit_fail_first = SD$n_first_fail, n_retry_ok = SD$n_retry_ok,
               n_dropped = SD$n_dropped, n_draws_any_drop = SD$n_draws_drop, max_dropped_draw = SD$max_drop, most_dropped = SD$top) }))))
  fwrite(OUTB, file.path(OUT, "loo_theta_boot.csv")); print(OUTB[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  write_stamp(); say("LOO_THETA_DONE boot %s (%.1f min)", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
