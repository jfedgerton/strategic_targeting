## R/paper_positions.R -- paper results, part 3-4 (PI 2026-12-24): where each role's realized choice sits, RELATIVE to its own choice set and in
## ABSOLUTE terms, by war goal coarsened to territorial or not.
##   Stage 1 (main frame, every first-year target): the chosen target among the initiator's choice set (R/lib/s2_cell.R s1_prepare).
##   Stage 2 (R/s2_monthly_main.R --save_design=1): the side a joiner fought; options = every (dispute, side) option of the same role open to
##     that state in the same calendar month, among disputes with the same onset year (GPT G-056; GML onset date, COW where GML's is missing). Co-originators rarely have more than one.
##   Rank (relative): share of the OTHER options that are weaker (strength) / less central (centrality) than the chosen one; 0.5 = middle.
##   Absolute: capability ratio attacker (joiner) / target (side fought, summed capability) = exp(dM * scale); stronger = dM > 0.
##   Goal: territorial = the originators' GML 2.2.1 revisionist claim is territory (stage 1: the initiator's own claim; stage 2: any originator
##     of the war); everything else, unmatched included, is not territorial (as the --goal_shift=terr fit). Coded after the fact.
##   Intervals: 95% percentile bootstrap over choices (2,000 draws, seed 123). Unweighted.
## Usage: Rscript R/paper_positions.R --dump=FILE --positions=FILE --spec=ID --s2=<monthly main out with s2_design_gaps.rds> --out=DIR
suppressPackageStartupMessages({ library(data.table); library(peacesciencer) })
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); RD <- dirname(normalizePath(this_file))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path(RD, "lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); S2D <- opt("s2"); OUT <- opt("out")
stopifnot(!is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(S2D), !is.null(OUT), file.exists(file.path(S2D, "s2_design_gaps.rds")))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- 1. stage 1: chosen target within the choice set ------------------------------------------------------------------------------------
dump <- readRDS(DUMPF); pz <- readRDS(POSF); D <- s1_prepare(dump, as.data.table(pz$key), pz$R[, SPEC])
S_M <- readRDS(file.path(S2D, "s2_design_gaps.rds"))$sM   # the build's pooled material gap scale, shared by both stages (staying-out log: S_M 3.2682)
stopifnot(is.finite(S_M), abs(S_M - 3.2682) < 1e-3)
g <- as.data.table(gml_dirdisp)
GP <- unique(rbind(g[, .(dispnum, ccode = ccode1, rev = revstate1, rt = revtype11)], g[, .(dispnum, ccode = ccode2, rev = revstate2, rt = revtype21)]))
GP <- GP[, .(terr = as.integer(any(rev == 1 & rt == 1, na.rm = TRUE))), by = .(dispnum, ccode)]
S1 <- D[, { k <- which(chosen == 1L); stopifnot(length(k) == 1L)
  .(disp = disp[k], c1 = c1[k], type = type[k], dM = dM[k], dR = dR[k], pM = mean(dM[-k] > dM[k]), pR = mean(dR[-k] > dR[k]), nopt = .N) }, by = ev_id]
S1 <- merge(S1, GP[, .(disp = dispnum, c1 = ccode, terr)], by = c("disp", "c1"), all.x = TRUE); S1[is.na(terr), terr := 0L]
stopifnot(nrow(S1) == D[chosen == 1L, .N])
S1[, `:=`(role = ifelse(type == 1L, "coal", "bil"), ratio = exp(dM * S_M))]
## the war's goal for stage 2: territorial when any of its stage-1 originators made a territorial claim
WG <- S1[, .(terr_war = as.integer(any(terr == 1L))), by = .(dispnum = disp)]

## ---- 2. stage 2: side fought within the joiner's options that month ----------------------------------------------------------------------
G2 <- readRDS(file.path(S2D, "s2_design_gaps.rds")); M2 <- copy(G2$M); sM2 <- G2$sM
dg <- as.data.table(gml_mid_disps)[, .(dispnum, styear, stmon)]; dc <- as.data.table(cow_mid_disps)[, .(dispnum, styear_c = styear, stmon_c = stmon)]
## GPT G-057: year and month validated together; GML first, COW where GML's year or month is missing or out of range; unresolved dates stop the run
ok_ym <- function(y, mo) !is.na(y) & !is.na(mo) & mo >= 1 & mo <= 12
dd <- merge(dc, dg, by = "dispnum", all = TRUE)
dd[, gml_ok := ok_ym(styear, stmon)][, cow_ok := ok_ym(styear_c, stmon_c)]
dd[!gml_ok & cow_ok, `:=`(styear = styear_c, stmon = stmon_c)][!gml_ok & !cow_ok, `:=`(styear = NA, stmon = NA)]
M2 <- merge(M2, dd[, .(dispnum, styear, stmon)], by = "dispnum", all.x = TRUE)
if (M2[is.na(styear) | is.na(stmon), .N] > 0L) stop("onset year or month unresolved for disputes: ", paste(M2[is.na(styear) | is.na(stmon), unique(dispnum)], collapse = " "))
M2[, cal := styear * 12L + stmon - 1L + m]
RD2 <- list(A = list(y = "A", av = quote(avail_A == 1), dM = "dM_kB", dR = "dR_kB"), B = list(y = "B", av = quote(avail_B == 1), dM = "dM_kA", dR = "dR_kA"),
            O = list(y = "orig", av = quote(avail_orig == 1 & likely == 1), dM = "dM_kB", dR = "dR_kB"))
S2 <- rbindlist(lapply(names(RD2), function(r) { d <- RD2[[r]]
  ## GPT G-056: gaps are onset-specific (the joiner's own capability and centrality, and the relational scale, at the dispute's onset year - 1),
  ## so options are compared only within disputes of the SAME onset year: the joiner's own terms are then constant and the ordering of the gaps is
  ## the ordering of the sides' strength and centrality.
  OPT <- M2[eval(d$av), .(ccode, cal, styear, dispnum.o = dispnum, gM = get(d$dM), gR = get(d$dR))]
  CH <- M2[y == d$y, .(ccode, cal, styear, dispnum, dM = get(d$dM), dR = get(d$dR))]
  J0 <- merge(CH, OPT[, -"styear"], by = c("ccode", "cal"), allow.cartesian = TRUE)
  J <- merge(CH, OPT, by = c("ccode", "cal", "styear"), allow.cartesian = TRUE); stopifnot(J[dispnum == dispnum.o, .N] == nrow(CH))
  cat(sprintf("role %s: %d choices; options %d in the same calendar month, %d also of the same onset year\n", r, nrow(CH), nrow(J0), nrow(J)))
  RK <- J[, .(nopt = .N, pM = if (.N > 1) mean(gM[dispnum.o != dispnum] > dM[1]) else NA_real_, pR = if (.N > 1) mean(gR[dispnum.o != dispnum] > dR[1]) else NA_real_),
          by = .(ccode, cal, dispnum)]
  merge(CH, RK, by = c("ccode", "cal", "dispnum"))[, role := r][] }))
S2 <- merge(S2, WG, by = "dispnum", all.x = TRUE); S2[is.na(terr_war), terr_war := 0L]; S2[, ratio := exp(dM * sM2)]
stopifnot(S2[role == "A", .N] == M2[y == "A", .N], S2[role == "B", .N] == M2[y == "B", .N], S2[role == "O", .N] == M2[y == "orig", .N])

## ---- 3. one table of choices, summaries with bootstrap intervals -------------------------------------------------------------------------
RL <- c(bil = "Solo initiators", coal = "Coalition initiators", A = "Attacker-side joiners", B = "Defender-side joiners", O = "Co-originators")
ALL <- rbind(S1[, .(role, dM, dR, pM, pR, nopt, ratio, terr)], S2[, .(role, dM, dR, pM, pR, nopt, ratio, terr = terr_war)])
ALL[, role_lab := factor(RL[role], RL)][, goal := factor(ifelse(terr == 1L, "Territorial", "Not territorial"), c("Territorial", "Not territorial"))]
fwrite(ALL, file.path(OUT, "positions_choices.csv"))
set.seed(123)
bci <- function(x, f, B = 2000L) { x <- x[!is.na(x)]; if (length(x) < 3) return(c(NA_real_, NA_real_)); quantile(replicate(B, f(sample(x, replace = TRUE))), c(.025, .975), names = FALSE) }
summ <- function(d) { r1 <- bci(d$pM, mean); r2 <- bci(d$pR, mean); r3 <- bci(log(d$ratio), median); r4 <- bci(as.numeric(d$dM > 0), mean); r5 <- bci(as.numeric(d$dR > 0), mean)
  data.table(n = nrow(d), n_ranked = sum(!is.na(d$pM)), rank_strength = mean(d$pM, na.rm = TRUE), rank_strength_lo = r1[1], rank_strength_hi = r1[2],
             rank_central = mean(d$pR, na.rm = TRUE), rank_central_lo = r2[1], rank_central_hi = r2[2],
             ratio = exp(median(log(d$ratio))), ratio_lo = exp(r3[1]), ratio_hi = exp(r3[2]),
             share_stronger = mean(d$dM > 0), share_stronger_lo = r4[1], share_stronger_hi = r4[2],
             share_more_central = mean(d$dR > 0), share_more_central_lo = r5[1], share_more_central_hi = r5[2]) }
RT <- rbind(ALL[, summ(.SD), by = role_lab][, goal := "All"], ALL[, summ(.SD), by = .(role_lab, goal)])
RT[, goal := factor(goal, c("All", "Territorial", "Not territorial"))]; setorder(RT, role_lab, goal)
fwrite(RT, file.path(OUT, "positions_role_goal.csv"))
print(RT[, .(role_lab, goal, n, n_ranked, rank_strength = sprintf("%.2f [%.2f, %.2f]", rank_strength, rank_strength_lo, rank_strength_hi),
             ratio = sprintf("%.2f [%.2f, %.2f]", ratio, ratio_lo, ratio_hi), stronger = sprintf("%.2f", share_stronger),
             rank_central = sprintf("%.2f [%.2f, %.2f]", rank_central, rank_central_lo, rank_central_hi), more_central = sprintf("%.2f", share_more_central))])
cat("PAPER_POSITIONS_DONE", OUT, "\n")
