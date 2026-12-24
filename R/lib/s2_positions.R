## R/lib/s2_positions.R -- realized positions (PI 2026-12-24): where each role's chosen opponent sits RELATIVE to the role's own options (rank) and
## in ABSOLUTE terms (capability ratio, share stronger, share more central). Used by R/paper_positions.R (main model) and by every multiverse
## cell (R/s2_05_sweep.R), so both compute the same quantities.
##   Stage 1: the chosen target among the initiator's choice set (D from s1_prepare and the cell's options).
##   Stage 2: the side a joiner fought among every open (dispute, side) option of the same role for that state in the same calendar month and
##     onset year (GPT G-056: gaps are onset-specific, so only same-onset-year options are comparable). Onset dates: GML, COW where GML's year or
##     month is missing or invalid (GPT G-057).
##   Rank = share of the OTHER options weaker (less central) than the chosen opponent; 0.5 = middle of the menu. Unweighted.
##   Joiner menus are small (often 2-5 options), so joiner ranks are coarse and not comparable with stage-1 ranks (about 100 options): pairwise
##   rank differences are reported for coalition vs solo only (PI 2026-12-24); absolute quantities for every pair.

pos_onset_dates <- function() {
  dg <- as.data.table(peacesciencer::gml_mid_disps)[, .(dispnum, styear, stmon)]
  dc <- as.data.table(peacesciencer::cow_mid_disps)[, .(dispnum, styear_c = styear, stmon_c = stmon)]
  stopifnot(!anyDuplicated(dg$dispnum), !anyDuplicated(dc$dispnum))
  ok_ym <- function(y, mo) !is.na(y) & !is.na(mo) & mo >= 1 & mo <= 12
  dd <- merge(dc, dg, by = "dispnum", all = TRUE)
  dd[, gml_ok := ok_ym(styear, stmon)][, cow_ok := ok_ym(styear_c, stmon_c)]
  dd[!gml_ok & cow_ok, `:=`(styear = styear_c, stmon = stmon_c)][!gml_ok & !cow_ok, `:=`(styear = NA, stmon = NA)]
  dd[, .(dispnum, styear, stmon)] }

## stage 1: one row per war decision (D: ev_id, type, chosen, dM, dR; roles in type order)
pos_stage1 <- function(D, S_M, roles = c("bil", "coal")) {
  S1 <- D[, { k <- which(chosen == 1L); if (length(k) != 1L) stop("pos_stage1: decision ", ev_id[1], " has ", length(k), " chosen rows")
    .(disp = disp[k], c1 = c1[k], type = type[k], dM = dM[k], dR = dR[k], pM = mean(dM[-k] > dM[k]), pR = mean(dR[-k] > dR[k]), nopt = .N) }, by = ev_id]
  S1[, `:=`(role = roles[type + 1L], ratio = exp(dM * S_M))][] }

## stage 2: one row per joiner choice. M: monthly design rows with dispnum, ccode, m, y, avail_A, avail_B, avail_orig, likely, sA_dM, sA_dR (gaps to
## side B, fought by A and O joiners), sB_dM, sB_dR (gaps to side A)
pos_stage2 <- function(M, sM, OD = pos_onset_dates()) {
  need <- c("dispnum", "ccode", "m", "y", "avail_A", "avail_B", "avail_orig", "likely", "sA_dM", "sA_dR", "sB_dM", "sB_dR")
  if (!all(need %in% names(M))) stop("pos_stage2: design lacks ", paste(setdiff(need, names(M)), collapse = " "))
  M2 <- merge(M[, ..need], OD, by = "dispnum", all.x = TRUE)
  if (M2[is.na(styear) | is.na(stmon), .N] > 0L) stop("onset year or month unresolved for disputes: ", paste(M2[is.na(styear) | is.na(stmon), unique(dispnum)], collapse = " "))
  M2[, cal := styear * 12L + stmon - 1L + m]
  RD2 <- list(A = list(y = "A", av = quote(avail_A == 1), dM = "sA_dM", dR = "sA_dR"), B = list(y = "B", av = quote(avail_B == 1), dM = "sB_dM", dR = "sB_dR"),
              O = list(y = "orig", av = quote(avail_orig == 1 & likely == 1), dM = "sA_dM", dR = "sA_dR"))
  S2 <- rbindlist(lapply(names(RD2), function(r) { d <- RD2[[r]]
    OPT <- M2[eval(d$av), .(ccode, cal, styear, dispnum.o = dispnum, gM = get(d$dM), gR = get(d$dR))]
    CH <- M2[y == d$y, .(ccode, cal, styear, dispnum, dM = get(d$dM), dR = get(d$dR))]
    if (!nrow(CH)) return(NULL)
    J <- merge(CH, OPT, by = c("ccode", "cal", "styear"), allow.cartesian = TRUE)
    if (J[dispnum == dispnum.o, .N] != nrow(CH)) stop("pos_stage2: a chosen ", r, " option is missing from its own option set")
    RK <- J[, .(nopt = .N, pM = if (.N > 1) mean(gM[dispnum.o != dispnum] > dM[1]) else NA_real_, pR = if (.N > 1) mean(gR[dispnum.o != dispnum] > dR[1]) else NA_real_),
            by = .(ccode, cal, dispnum)]
    merge(CH, RK, by = c("ccode", "cal", "dispnum"))[, role := r][] }))
  S2[, ratio := exp(dM * sM)][] }

## summaries in the cells' long format: stage POS (per role) and POSP (per pair, first minus second; log_ratio = log of the ratio of medians)
POS_PAIRS <- list(c("coal", "bil"), c("B", "A"), c("O", "A"), c("O", "B"), c("bil", "A"), c("bil", "B"), c("bil", "O"), c("coal", "A"), c("coal", "B"), c("coal", "O"))
pos_summary <- function(ALL) {
  m1 <- function(d) c(n = nrow(d), n_ranked = sum(!is.na(d$pM)), rank_strength = mean(d$pM, na.rm = TRUE), rank_central = mean(d$pR, na.rm = TRUE),
                      log_ratio = median(log(d$ratio)), share_stronger = mean(d$dM > 0), share_more_central = mean(d$dR > 0))
  roles <- intersect(c("bil", "coal", "A", "B", "O"), unique(ALL$role))
  V <- lapply(setNames(roles, roles), function(r) m1(ALL[role == r]))
  P1 <- rbindlist(lapply(roles, function(r) data.table(stage = "POS", alt = r, axis = names(V[[r]]), gap = NA_real_, est = unname(V[[r]]), se = NA_real_)))
  P2 <- rbindlist(lapply(POS_PAIRS, function(p) { if (!all(p %in% roles)) return(NULL)
    ax <- c("log_ratio", "share_stronger", "share_more_central", if (identical(p, c("coal", "bil"))) c("rank_strength", "rank_central"))
    data.table(stage = "POSP", alt = paste(p, collapse = "-"), axis = ax, gap = NA_real_, est = unname(V[[p[1]]][ax] - V[[p[2]]][ax]), se = NA_real_) }))
  rbind(P1, P2) }
