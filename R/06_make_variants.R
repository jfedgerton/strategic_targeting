## ============================================================================
## 24_rel_variants.R  --  dump variants for the punishment-vs-selection checks (PI request 2026-11-18)
## Reads a long frame from 10_clogit_roles.R --dump_long=TRUE and writes a modified copy that 22_rel_sweep.R runs unchanged.
##   --variant=aggr    adds aggr_<role> = log(1 + number of distinct MIDs the ALTERNATIVE TARGET originated on side A in the five years before the dispute start)
##                     (GML participant table, peacesciencer gml_part: sidea == 1 & orig == 1) to Z. Rival story: isolation proxies a
##                     target's own aggressive behavior. The current dispute is excluded explicitly (by dispnum), since a dispute that
##                     started before its escalation year t would otherwise fall inside t-5..t-1.
##   --variant=expdef  adds each ALTERNATIVE target's pre-dispute defensibility (ATOP defense partners in the year before the dispute start
##                     with --anchor=onset (default), or before the event with --anchor=entry; initiator excluded; layers
##                     panel from 20_build_layers.R) as type-specific terms def_<role>. Ex-ante replacement for the realized-defender
##                     coding of s22: do choosers avoid defensible targets, and does the relational effect survive it?
##   --variant=dropside drops the joiner strata of the side-reviewed disputes (--level=hard: 200, 1379; --level=reviewed: all 13).
##   --variant=drop    drops the strata of the listed disputes (--disputes=4137,4283) for leave-disputes-out checks.
## Usage: Rscript v2/R/24_rel_variants.R <long_dump.rds> <out.rds> --variant=aggr|expdef|drop|dropside [--level=hard|reviewed] [--layers=<layers_dy.rds>] [--anchor=onset|entry] [--disputes=...]
## ============================================================================
suppressMessages({ library(data.table); library(peacesciencer) })
set.seed(123)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3)
IN <- args[1]; OUT <- args[2]
opt <- function(name, default) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
VAR <- opt("variant", ""); stopifnot(VAR %in% c("aggr", "expdef", "drop", "dropside", "sample", "initiators", "count", "dispwt", "dropcoal", "pool", "leadonly", "leadentry", "lead1", "lead1n", "leadseq"))
logf <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
d <- readRDS(IN); D <- as.data.table(d$D)
stopifnot(all(c("ev_id", "chosen", "type", "c1", "c2", "yr", "disp") %in% names(D)))
n0 <- nrow(D); s0 <- uniqueN(D$ev_id)

## ---- dispute start (GPT full audit 2026-11-19 P1-3): the AUTHORITATIVE dispute-level start year, not the earliest retained event ----------
## GML dispute table (peacesciencer gml_mid_disps styear) for the event's primary dispute; events.rds month bounds only where GML has no row
## (logged). Collapsed events (several source disputes, D$dispnums) are anchored on the primary dispute and counted where the source starts
## differ. A start after the event year is a data conflict: listed, then set to the event year.
disp_start <- function(D) {
  st <- as.data.table(peacesciencer::gml_mid_disps)[, .(disp = as.integer(dispnum), st = as.integer(styear))]; stopifnot(!anyDuplicated(st$disp))
  ev <- as.data.table(readRDS(file.path(d$data_dir, "events.rds")))[, .(disp = as.integer(dispnum), st_ev = as.integer(floor(ev_start_lo / 12)))][, .(st_ev = min(st_ev)), by = disp]
  K <- unique(D[, .(ev_id, disp = as.integer(disp), yr, dispnums = if ("dispnums" %in% names(D)) dispnums else as.character(disp))])
  K <- merge(K, st, by = "disp", all.x = TRUE); K <- merge(K, ev, by = "disp", all.x = TRUE)
  logf("dispute start: GML styear for %d of %d events; events.rds fallback %d; none (event year) %d; GML and the build's earliest event disagree on %d events (GML used)",
       sum(!is.na(K$st)), nrow(K), sum(is.na(K$st) & !is.na(K$st_ev)), sum(is.na(K$st) & is.na(K$st_ev)), sum(!is.na(K$st) & !is.na(K$st_ev) & K$st != K$st_ev))
  K[, st_fallback := is.na(st)]   # delta review: start not from GML (events.rds bound or event year), or a conflicting GML start (below)
  K[is.na(st), st := st_ev]; K[is.na(st), st := yr]
  multi <- K[grepl(";", dispnums)]
  if (nrow(multi)) {
    ms <- vapply(strsplit(multi$dispnums, ";"), function(x) { v <- st$st[match(as.integer(x), st$disp)]; v <- v[!is.na(v)]; if (length(v)) as.integer(diff(range(v))) else 0L }, 0L)
    logf("dispute start: collapsed events %d; whose source disputes start in different years %d (anchored on the primary dispute)", nrow(multi), sum(ms > 0L))
  }
  late <- K[st > yr]
  if (nrow(late)) logf("dispute start: %d events whose dispute start is after the event year (set to the event year): %s", nrow(late),
                       paste(sprintf("disp %d st %d yr %d", late$disp, late$st, late$yr), collapse = "; "))
  K[st > yr, `:=`(st = yr, st_fallback = TRUE)]
  K[, .(ev_id, st, dispnums, st_fallback)]
}

if (VAR == "aggr") {
  ## review P1-1 (2026-11-18): the window is anchored on the DISPUTE START year (st-5..st-1), not the event year, so it never overlaps the
  ## ongoing war; dispute start from disp_start() (GML dispute table, full audit P1-3); GML ends in 2010 (later windows are censored: flagged).
  ## Entered type-specific (aggr_<role>), since defenders' targets are by construction recent originators. Every source dispute of the event
  ## is excluded from the target's history (full audit P2-13).
  gp <- as.data.table(peacesciencer::gml_part)[sidea == 1 & orig == 1, .(dispnum = as.integer(dispnum), ccode = as.integer(ccode), styear = as.integer(styear))]
  gp <- unique(gp)
  S <- disp_start(D)
  K <- unique(merge(D[, .(ev_id, c2, disp = as.integer(disp))], S, by = "ev_id"))
  K[, tgt_aggr_n := mapply(function(c, s0, src) gp[ccode == c & styear >= s0 - 5L & styear <= s0 - 1L & !(dispnum %in% as.integer(strsplit(src, ";")[[1]])), uniqueN(dispnum)], c2, st, dispnums)]
  K[, aggr_censored := st - 1L > 2010L]
  logf("aggr: strata whose window passes the end of GML (2010; flagged aggr_censored, counts are a lower bound) %d; strata with a fallback dispute start %d",
       uniqueN(K[aggr_censored == TRUE, ev_id]), uniqueN(K[st_fallback == TRUE, ev_id]))
  ## delta review P2-11: --window=complete (default) keeps only strata with a complete, GML-reconciled history window; --window=complete_base
  ## keeps the same strata WITHOUT the control (the comparator fit on exactly the same rows); --window=censored keeps every stratum (truncated
  ## counts after 2010 = lower bound; appendix sensitivity)
  WIN <- opt("window", "complete"); stopifnot(WIN %in% c("complete", "complete_base", "censored"))
  if (WIN != "censored") { drop_ev <- unique(K[aggr_censored | st_fallback, ev_id]); K <- K[!ev_id %in% drop_ev]; D <- D[!ev_id %in% drop_ev]; n0 <- nrow(D)
    logf("aggr (%s): dropped %d strata with a censored or fallback window; %d strata kept", WIN, length(drop_ev), uniqueN(D$ev_id)) }
  D <- merge(D, K[, .(ev_id, c2, tgt_aggr_n, aggr_censored)], by = c("ev_id", "c2"), all.x = TRUE, sort = FALSE)
  stopifnot(!anyNA(D$tgt_aggr_n), nrow(D) == n0)
  for (g in seq_along(d$roles)) logf("aggr: type %s, mean originated MIDs chosen %.2f vs alternatives %.2f", d$roles[g],
                                     mean(D[type == g - 1L & chosen == 1, tgt_aggr_n]), mean(D[type == g - 1L & chosen == 0, tgt_aggr_n]))
  if (WIN != "complete_base") { for (g in seq_along(d$roles)) D[, (paste0("aggr_", d$roles[g])) := log1p(tgt_aggr_n) * (type == g - 1L)]
    d$Z_cols <- c(d$Z_cols, paste0("aggr_", d$roles)) }
  d$types <- paste0(d$types, c(complete = "_aggr", complete_base = "_aggrbase", censored = "_aggrcens")[[WIN]])
}

if (VAR == "expdef") {
  ## Pre-dispute defensibility of EVERY alternative target (never of the chosen one only: splitting events by the chosen target's
  ## attribute would define the type from the outcome). n_def = ATOP defense partners of the alternative at t-1, initiator excluded.
  ## Enters as type-specific terms def_<role> = log(1 + n_def) x 1[type == role], so each type has its own response to defensibility.
  ## GPT full audit 2026-11-19 P1-5: --anchor=onset (default) counts partners in the year before the DISPUTE START (disp_start()), so a late
  ## joiner's alternatives are measured before the conflict; --anchor=entry keeps the year before the EVENT (pre-entry defensibility, which the
  ## dispute itself can change: a possible mediator, reported as a separate variant, tag _expdefentry).
  ANCHOR <- opt("anchor", "onset"); stopifnot(ANCHOR %in% c("onset", "entry"))
  L <- as.data.table(readRDS(opt("layers", "")))[def == 1L, .(ccode1, ccode2, year)]
  L2 <- rbind(L[, .(a = ccode1, b = ccode2, year)], L[, .(a = ccode2, b = ccode1, year)])
  cnt <- L2[, .(n_all = uniqueN(b)), by = .(a, year)]
  if (ANCHOR == "onset") {
    S <- disp_start(D); D <- merge(D, S[, .(ev_id, st)], by = "ev_id", sort = FALSE); D[, yr_m1 := st - 1L]
    logf("expdef: anchor = dispute start - 1; events where it differs from event year - 1: %d of %d", uniqueN(D[st != yr, ev_id]), uniqueN(D$ev_id))
    D[, st := NULL]
  } else D[, yr_m1 := yr - 1L]
  D <- merge(D, cnt, by.x = c("c2", "yr_m1"), by.y = c("a", "year"), all.x = TRUE, sort = FALSE)
  D[is.na(n_all), n_all := 0L]
  ## exclude the initiator if it is itself a defense partner of the alternative
  pair <- unique(L2[, .(a, b, year, ally_init = 1L)])
  D <- merge(D, pair, by.x = c("c2", "c1", "yr_m1"), by.y = c("a", "b", "year"), all.x = TRUE, sort = FALSE)
  D[is.na(ally_init), ally_init := 0L]
  D[, n_def := n_all - ally_init]; stopifnot(all(D$n_def >= 0), nrow(D) == n0)
  for (g in seq_along(d$roles)) D[, (paste0("def_", d$roles[g])) := log1p(n_def) * (type == g - 1L)]
  logf("expdef: alternatives with >= 1 defense partner at t-1 %.3f; chosen targets %.3f; mean n_def chosen %.2f vs alternatives %.2f",
       mean(D$n_def > 0), mean(D[chosen == 1, n_def] > 0), mean(D[chosen == 1, n_def]), mean(D[chosen == 0, n_def]))
  D[, c("yr_m1", "n_all", "ally_init") := NULL]
  d$Z_cols <- c(d$Z_cols, paste0("def_", d$roles))
  d$types <- paste0(d$types, if (ANCHOR == "onset") "_expdef" else "_expdefentry")
}

if (VAR == "initiators") {
  ## PI 2026-11-21 stage-1 main specification: initiation decisions only. From a four-type (bcjs) frame keep the strata of bilateral initiators
  ## and coalition originators (originators within the window); joiner strata (both sides) are dropped -- joiners choose a side in stage 2,
  ## not a target. Roles become bil / coal; the frame's types tag becomes "init" so every downstream name carries it.
  stopifnot(identical(d$roles, c("bil", "coal", "joinA", "joinB")), !any(grepl("_(bil|coal|joinA|joinB)$", d$Z_cols)))
  n_before <- tabulate(D[chosen == 1L, type] + 1L, 4L)
  D <- D[ev_id %in% D[chosen == 1L & type %in% 0:1, ev_id]]
  stopifnot(all(D$type %in% 0:1), uniqueN(D$ev_id) == sum(n_before[1:2]))
  d$roles <- c("bil", "coal"); d$types <- "init"
  logf("initiators: kept bilateral %d and coalition-originator %d strata; dropped attack-side joiner %d and target-side joiner %d strata",
       n_before[1], n_before[2], n_before[3], n_before[4])
  ## GPT stage-1 review S2: count retained coalition originators that are window-promoted joiners and carry a case-review side tag
  if ("side_case" %in% names(D)) logf("initiators: retained strata whose chosen row has side_case hard %d / reviewed %d (promoted initiating-side joiners; the dropside_hard/reviewed checks remove them)",
       D[chosen == 1L & side_case %in% "hard", uniqueN(ev_id)], D[chosen == 1L & side_case %in% "reviewed", uniqueN(ev_id)])
}

if (VAR == "sample") {
  ## PI 2026-11-20 intensity samples (fatal-MID dumps only): --keep=jf keeps strata whose chosen event is jointly fatal (both states have
  ## fatalities in the dispute); --keep=fd<k> (k = 2..6) keeps strata whose dispute fatality level is >= k (GML codes: 2 > 25 deaths, 3 > 100,
  ## 4 > 250, 5 > 500, 6 > 999). Strata with an unknown value are dropped and counted.
  KEEP <- opt("keep", ""); stopifnot(KEEP %in% c("jf", paste0("fd", 2:6)), d$sample == "fmid", all(c("fat_level", "jfatal") %in% names(D)))
  ev <- D[chosen == 1, .(ev_id, fat_level, jfatal)]
  val <- if (KEEP == "jf") ev$jfatal == 1L else ev$fat_level >= as.integer(sub("fd", "", KEEP))
  n_unk <- sum(is.na(val)); keep_ev <- ev$ev_id[!is.na(val) & val]
  D <- D[ev_id %in% keep_ev]
  logf("sample %s: kept %d of %d strata (%d unknown dropped); by type %s", KEEP, uniqueN(D$ev_id), s0, n_unk,
       paste(sprintf("%s %d", d$roles, tabulate(D[chosen == 1]$type + 1L, length(d$roles))), collapse = ", "))
  stopifnot(uniqueN(D$ev_id) > 0)
  d$types <- paste0(d$types, "_", KEEP)
}

if (VAR == "drop") {
  dd <- strsplit(opt("disputes", ""), ",")[[1]]; stopifnot(length(dd) > 0)
  ## full audit P2-13: an event is dropped when ANY of its source disputes is listed (not only its primary dispute)
  hit <- if ("dispnums" %in% names(D)) vapply(strsplit(D$dispnums, ";"), function(x) any(x %in% dd), TRUE) else as.character(D$disp) %in% dd
  n_sec <- if ("dispnums" %in% names(D)) uniqueN(D$ev_id[hit & !(as.character(D$disp) %in% dd)]) else 0L
  D <- D[!hit]
  logf("drop: removed disputes %s (%d strata; %d of them only through a secondary source dispute)", paste(dd, collapse = ","), s0 - uniqueN(D$ev_id), n_sec)
  d$types <- paste0(d$types, "_drop", paste(dd, collapse = "-"))   # review P3-11: tag names the disputes
}

if (VAR == "dropside") {
  ## PI 2026-11-19 sensitivity: drop the joiner events whose initiating side needed case review (side_case from 10_clogit_roles.R).
  ## --level=hard drops disputes 200 and 1379 (joiner events); --level=reviewed drops all 13 reviewed disputes (joiner events).
  ## --level=hard|reviewed: joiner strata only (incl. joiners promoted by the window, loop review P2-12);
  ## --level=hard_disp|reviewed_disp: EVERY event any of whose source disputes is one of the listed disputes
  LEV <- opt("level", "hard"); stopifnot(LEV %in% c("hard", "reviewed", "hard_disp", "reviewed_disp"), "side_case" %in% names(D))
  SIDE_HARD <- c("200", "1379"); SIDE_REVIEWED <- c("112", "200", "362", "611", "1035", "1046", "1293", "1363", "1379", "2150", "3098", "3131", "3826")
  drop_ev <- if (LEV %in% c("hard", "reviewed")) unique(D[chosen == 1L & side_case %in% (if (LEV == "hard") "hard" else c("hard", "reviewed")), ev_id]) else {
    dl <- if (LEV == "hard_disp") SIDE_HARD else SIDE_REVIEWED
    unique(D[chosen == 1L & vapply(strsplit(dispnums, ";"), function(x) any(x %in% dl), TRUE), ev_id]) }
  D <- D[!(ev_id %in% drop_ev)]
  logf(paste0("dropside (%s): removed %d strata", if (LEV %in% c("hard", "reviewed")) " (joiner strata incl. window-promoted joiners; under init, promoted coalition originators)" else " (every event of the listed disputes)", "; types left %s"), LEV, length(drop_ev), paste(tabulate(D[chosen == 1L, type] + 1L, length(d$roles)), collapse = "/"))
  d$types <- paste0(d$types, "_dropside", LEV)
}

## ---- PI 2026-12-19: model B, dispute weighting, coalition-concentration drop (docs/consistency_directions.md) ----------------------------
if (VAR == "count") {
  ## Model B: coalition events split by coalition size. Partners of a coalition event = the OTHER distinct coalition initiators of the same
  ## primary dispute in this frame (originators within the window, incl. window-promoted initiating-side joiners). A coalition event whose
  ## partners have no stage-1 event of their own (dropped earlier for missing positions) still has >= 1 partner by definition: floored at 1, counted.
  stopifnot(identical(d$roles, c("bil", "coal")), all(D$type %in% 0:1))
  ch0 <- D[chosen == 1L]; n_type0 <- tabulate(ch0$type + 1L, 2L)
  pc <- ch0[type == 1L, .(n_partner_raw = uniqueN(init) - 1L), by = disp]
  ev <- unique(ch0[, .(ev_id, type, disp)]); ev <- merge(ev, pc, by = "disp", all.x = TRUE, sort = FALSE)
  ev[type == 1L, n_partner := pmax(n_partner_raw, 1L)]
  n_floor <- ev[type == 1L & n_partner_raw < 1L, .N]
  ev[, type_new := ifelse(type == 0L, 0L, ifelse(n_partner == 1L, 1L, 2L))]
  D <- merge(D, ev[, .(ev_id, type_new)], by = "ev_id", all.x = TRUE, sort = FALSE); stopifnot(!anyNA(D$type_new))
  D[, type := type_new][, type_new := NULL]
  n_type1 <- tabulate(D[chosen == 1L, type] + 1L, 3L)
  stopifnot(n_type1[1] == n_type0[1], n_type1[2] + n_type1[3] == n_type0[2], sum(n_type1) == sum(n_type0))   # counts preserved
  d$roles <- c("bil", "coal1", "coal2p"); d$types <- paste0(d$types, "_count")
  logf("count: bilateral %d; coalition with 1 partner %d, with 2+ partners %d (of %d coalition events; %d floored to 1 partner: partner has no stage-1 event)",
       n_type1[1], n_type1[2], n_type1[3], n_type0[2], n_floor)
}

if (VAR == "pool") {
  ## Model C stage 1: one pooled target choice for every initiator (no bilateral / coalition split); roles become "all".
  stopifnot(all(D$type %in% (seq_along(d$roles) - 1L))); n_ev <- uniqueN(D$ev_id)
  D[, type := 0L]; d$roles <- "all"; d$types <- paste0(d$types, "_pool")
  stopifnot(uniqueN(D$ev_id) == n_ev, !any(grepl("_(bil|coal)$", d$Z_cols)))
  logf("pool: %d events in one pooled stage-1 role", n_ev)
}

if (VAR == "dispwt") {
  ## Dispute as the unit: every event's weight is divided by the number of events of its primary dispute, so each dispute's chosen weights sum
  ## to its original per-event weight (1 when unit weights). Only w changes; strata, alternatives and gaps are untouched.
  ch0 <- D[chosen == 1L, .(ev_id, disp, w, type)]; stopifnot(!anyDuplicated(ch0$ev_id))
  ne <- ch0[, .(n_ev = .N, w_mean = mean(w)), by = disp]
  D <- merge(D, ne[, .(disp, n_ev)], by = "disp", all.x = TRUE, sort = FALSE); stopifnot(!anyNA(D$n_ev))
  w0 <- ch0[, sum(w)]; coal0 <- ch0[, sum(w * (type >= 1L)) / sum(w)]
  D[, w := w / n_ev]
  chk <- merge(D[chosen == 1L, .(s = sum(w)), by = disp], ne, by = "disp")
  stopifnot(nrow(chk) == nrow(ne), all(abs(chk$s - chk$w_mean) < 1e-10), all(D$w > 0))   # each dispute's chosen weight = its mean original event weight
  logf("dispwt: %d disputes; events per dispute max %d; chosen weight sum %.1f -> %.1f; coalition share of weight %.3f (was %.3f)",
       nrow(ne), max(ne$n_ev), w0, D[chosen == 1L, sum(w)], D[chosen == 1L, sum(w * (type >= 1L)) / sum(w)], coal0)
  D[, n_ev := NULL]; d$types <- paste0(d$types, "_dispwt")
}

if (VAR == "dropcoal") {
  ## Drop the N disputes contributing the most coalition events (ties broken by dispute number), computed from this frame and logged.
  NDROP <- as.integer(opt("n", "6")); stopifnot(NDROP >= 1L)
  cc <- D[chosen == 1L & type >= 1L, .(coal_ev = uniqueN(ev_id)), by = disp][order(-coal_ev, disp)]
  dd <- as.character(head(cc$disp, NDROP)); n_coal <- sum(cc$coal_ev)
  hit_ev <- unique(D[chosen == 1L & vapply(strsplit(dispnums, ";"), function(x) any(x %in% dd), TRUE), ev_id])
  D <- D[!(ev_id %in% hit_ev)]
  logf("dropcoal: removed the %d disputes with the most coalition events (%s; %d of %d coalition events, %.3f); %d strata removed",
       NDROP, paste(sprintf("%s:%d", head(cc$disp, NDROP), head(cc$coal_ev, NDROP)), collapse = ","), sum(head(cc$coal_ev, NDROP)), n_coal,
       sum(head(cc$coal_ev, NDROP)) / n_coal, length(hit_ev))
  d$types <- paste0(d$types, "_dropcoal", NDROP)
  d$dropped_disputes <- dd   # stage 2 (s2_05_sweep.R) drops the same disputes
}

## ---- PI 2026-12-21: stage-1 counting frames (F3 lead only, F4 lead only + entry weights, F6 one decision per dispute = MAIN) -------------
## A "lead" event is a COW originator's targeting event (orig_joiner == FALSE); window-promoted co-originators (orig_joiner == TRUE) are stage-2
## originator entries and are dropped from stage 1 here (double counting, audit P1/P2). The coalition flag (type) is the dump's own: a partner on
## the initiating side within the dump's window of onset (the onset-window sweep is the windows dimension).
if (VAR %in% c("leadonly", "leadentry", "lead1", "lead1n", "leadseq")) {
  stopifnot("orig_joiner" %in% names(D), identical(d$roles, c("bil", "coal")), all(D$type %in% 0:1))
  ch0 <- unique(D[chosen == 1L, .(ev_id, disp, yr, c1, c2, type, w, orig_joiner)]); stopifnot(!anyDuplicated(ch0$ev_id), !anyNA(ch0$orig_joiner))
  lead <- ch0[orig_joiner == FALSE]
  ## G-037: disputes that lose every stage-1 decision (all their events are window-promoted co-originators) are logged and kept on the dump
  lost <- setdiff(unique(ch0$disp), unique(lead$disp)); d$lead_excluded_disputes <- sort(lost)
  logf("%s: %d dispute(s) have no COW-originator event and leave stage 1 (all events are window-promoted co-originators)%s", VAR, length(lost),
       if (length(lost)) paste0(": ", paste(sort(lost), collapse = " ")) else "")
  if (VAR == "lead1") {
    ## one decision per dispute (G-036): among the dispute's COW-originator events, the earliest by year, ties broken by initiator then target
    ## ccode (explicit and independent of build order; ev_id last only for exact duplicates). COW originators enter at onset, so in practice
    ## the tie-break decides; on output_test5 this picks the same event as the old min-ev_id rule in all 21 multi-lead disputes.
    nml <- lead[, .N, by = disp][N > 1L, .N]
    lead <- lead[order(yr, c1, c2, ev_id)][, .SD[1], by = disp]; stopifnot(!anyDuplicated(lead$disp))
    logf("lead1: %d dispute(s) with several COW-originator events; kept the earliest by (year, initiator, target)", nml)
  }
  if (VAR == "lead1n") {
    ## PI 2026-12-23 (main tie rule T4): the decision belongs to whoever started the war, i.e. the dispute's COW originators in its earliest
    ## year. When several start it together (co-starters), EACH is its own decision with weight w / n (n = co-starters), so the dispute still
    ## counts once in total; an initiator with several first-year events keeps its first by (target, ev_id). Single-starter disputes are
    ## identical to lead1. The other tie rules (lowest ccode = lead1, strongest, weakest, most / least central, co-starter average, random)
    ## are reported by R/s1_tie_rules.R.
    fy <- lead[, .(fy = min(yr)), by = disp]; lead <- merge(lead, fy, by = "disp")[yr == fy][, fy := NULL]
    ## PI 2026-12-24 (--targets): an initiator with first-year events against several targets. "all" (main): one decision per target, weight
    ## 1 / k (k = its first-year targets), the initiator's other onset targets left out of each decision's choice set (they are not targets it
    ## passed over). "lowest" (robustness; the rule before 2026-12-24): only the lowest-ccode target. Combined with co-starters: w / (n x k).
    TGT <- opt("targets", "all"); stopifnot(TGT %in% c("all", "lowest"))
    lead <- if (TGT == "lowest") lead[order(disp, c1, c2, ev_id)][, .SD[1], by = .(disp, c1)] else lead[order(disp, c1, c2, ev_id)][, .SD[1], by = .(disp, c1, c2)]
    lead[, n_tgt := .N, by = .(disp, c1)]; lead[, n_start := uniqueN(c1), by = disp]; stopifnot(all(lead$n_start >= 1L), all(lead$n_tgt >= 1L), TGT == "all" || all(lead$n_tgt == 1L))
    logf("lead1n targets=%s: %d initiator(s) with several first-year targets (%d decisions; %d single-initiator, %d coalition)", TGT, lead[n_tgt > 1L, uniqueN(paste(disp, c1))],
         lead[n_tgt > 1L, .N], lead[n_tgt > 1L & type == 0L, uniqueN(paste(disp, c1))], lead[n_tgt > 1L & type == 1L, uniqueN(paste(disp, c1))])
    logf("lead1n: %d dispute(s) with co-starters (%d decisions; co-starters per dispute %s); weight w / n", lead[n_start > 1L, uniqueN(disp)], lead[n_start > 1L, .N],
         paste(names(table(lead[, .N, by = disp]$N)), table(lead[, .N, by = disp]$N), sep = ":", collapse = " "))
    if (lead[n_start > 1L & type == 0L, .N]) stop("lead1n: a bilateral dispute has several co-starters (", paste(lead[n_start > 1L & type == 0L, unique(disp)], collapse = " "), ")")
  }
  D <- D[ev_id %in% lead$ev_id]
  if (VAR == "lead1n") { D <- merge(D, lead[, .(ev_id, n_start, n_tgt)], by = "ev_id", sort = FALSE); D[, w := w / (n_start * n_tgt)]   # n_start, n_tgt kept: R/lib/s2_cell.R s1_tie_rule()
    ## each decision of a multi-target initiator: drop its other first-year targets from the choice set (unchosen rows only)
    OT <- lead[n_tgt > 1L, .(disp, c1, other = c2)]
    if (nrow(OT)) { n0 <- nrow(D); dk <- merge(D[chosen == 0L, .(ev_id, disp, c1, c2)], OT, by.x = c("disp", "c1", "c2"), by.y = c("disp", "c1", "other"))
      D <- D[!dk, on = .(ev_id, c2)]; logf("lead1n: %d choice-set rows removed (another first-year target of the same initiator)", n0 - nrow(D))
      stopifnot(nrow(dk) == lead[n_tgt > 1L, sum(n_tgt - 1L)], all(D[, sum(chosen), by = ev_id]$V1 == 1L)) }
    stopifnot(all(D[chosen == 1L, sum(w), by = disp]$V1 <= 1 + 1e-9)) }   # each dispute weighs at most 1 in total (as in lead1)
  if (VAR == "leadseq") {
    ## PI 2026-12-24: sequential entry weight. Every COW originator is a stage-1 decision. A state entering the initiating side when E states
    ## are already on it, together with m - 1 others in the same month, gets 1 / (E + m): co-starters at onset 1/n each, a later entrant joining
    ## E states 1/(E + 1), a pair joining E states 1/(E + 2) each. E and m count every initiating-side state in the stage-2 classification at the
    ## dump's window (--classification, --window), as leadentry does. The weight REPLACES the dump's base weight (leadentry multiplies it).
    CLF <- opt("classification", ""); WIN <- as.integer(opt("window", NA)); stopifnot(nzchar(CLF), file.exists(CLF), is.finite(WIN))
    CL <- unique(as.data.table(readRDS(CLF))[W == WIN & side_rel == "A", .(disp = as.integer(dispnum), ccode = as.integer(ccode), m_entry)])
    stopifnot(nrow(CL) > 0, !anyNA(CL$m_entry), !anyDuplicated(CL[, .(disp, ccode)]))
    me <- merge(lead[, .(ev_id, disp = as.integer(disp), c1 = as.integer(c1))], CL, by.x = c("disp", "c1"), by.y = c("disp", "ccode"), all.x = TRUE)
    stopifnot(!anyNA(me$m_entry))   # every lead must be on its dispute's initiating side
    me[, `:=`(E = mapply(function(dd, mm) CL[disp == dd & m_entry < mm, uniqueN(ccode)], disp, m_entry),
              m = mapply(function(dd, mm) CL[disp == dd & m_entry == mm, uniqueN(ccode)], disp, m_entry))]
    stopifnot(all(me$m >= 1L), all(me$E >= 0L)); me[, wseq := 1 / (E + m)]
    D <- merge(D, me[, .(ev_id, wseq)], by = "ev_id", all.x = TRUE, sort = FALSE); stopifnot(!anyNA(D$wseq))
    D[, w := wseq][, wseq := NULL]
    logf("leadseq: window %d; leads entering with 0 / 1 / 2+ states already on the side: %d / %d / %d; sharing a month with others %d; weights %s", WIN,
         me[E == 0L, .N], me[E == 1L, .N], me[E >= 2L, .N], me[m > 1L, .N], paste(names(table(round(me$wseq, 3))), table(round(me$wseq, 3)), sep = " x", collapse = ", "))
  }
  if (VAR == "leadentry") {
    ## entry weight = 1 / (number of distinct initiating-side states that had entered by this lead's entry month), from the stage-2
    ## classification at the dump's window (--classification=<build>/s2_classification_w0_6.rds --window=W)
    CLF <- opt("classification", ""); WIN <- as.integer(opt("window", NA)); stopifnot(nzchar(CLF), file.exists(CLF), is.finite(WIN))
    CL <- as.data.table(readRDS(CLF))[W == WIN & side_rel == "A", .(disp = as.integer(dispnum), ccode = as.integer(ccode), m_entry)]
    stopifnot(nrow(CL) > 0, !anyNA(CL$m_entry))
    me <- merge(lead[, .(ev_id, disp = as.integer(disp), c1 = as.integer(c1))], CL, by.x = c("disp", "c1"), by.y = c("disp", "ccode"), all.x = TRUE)
    stopifnot(!anyNA(me$m_entry))   # every lead must be on its dispute's initiating side
    me[, n_seq := mapply(function(dd, mm) CL[disp == dd & m_entry <= mm, uniqueN(ccode)], disp, m_entry)]; stopifnot(all(me$n_seq >= 1L))
    D <- merge(D, me[, .(ev_id, n_seq)], by = "ev_id", all.x = TRUE, sort = FALSE); stopifnot(!anyNA(D$n_seq))
    D[, w := w / n_seq][, n_seq := NULL]
    logf("leadentry: window %d; side size at entry 1 / 2 / 3+ for %d / %d / %d leads", WIN, me[n_seq == 1L, .N], me[n_seq == 2L, .N], me[n_seq >= 3L, .N])
  }
  logf("%s: kept %d of %d strata (dropped %d window-promoted co-originator events%s); coalition decisions %d in %d disputes; chosen weight %.1f",
       VAR, uniqueN(D$ev_id), s0, ch0[orig_joiner == TRUE, .N], if (VAR %in% c("lead1", "lead1n")) sprintf(" and %d further lead events of multi-lead disputes", nrow(ch0[orig_joiner == FALSE]) - nrow(lead)) else "",
       D[chosen == 1L & type == 1L, .N], D[chosen == 1L & type == 1L, uniqueN(disp)], D[chosen == 1L, sum(w)])
  stopifnot(uniqueN(D$ev_id) == nrow(lead), all(D$w > 0))
  if (VAR == "lead1") stopifnot(!anyDuplicated(D[chosen == 1L, disp]))
  d$types <- paste0(d$types, "_", VAR)
}

stopifnot(all(D[, sum(chosen), by = ev_id]$V1 == 1L))
setorder(D, ev_id, -chosen)
d$D <- as.data.frame(D); d$variant <- VAR
saveRDS(d, paste0(OUT, ".tmp")); stopifnot(file.rename(paste0(OUT, ".tmp"), OUT))   # atomic
logf("wrote %s: %d rows, %d strata (was %d / %d); types %s; Z %s", OUT, nrow(D), uniqueN(D$ev_id), n0, s0, paste(d$roles, collapse = "/"), paste(d$Z_cols, collapse = ","))
