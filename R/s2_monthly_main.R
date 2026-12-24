## R/s2_monthly_main.R -- MAIN two-stage model of the paper (PI 2026-12-21), point fit and dispute Bayesian bootstrap.
##   Stage 1: between-target conditional logit (S1NF) on the main frame (--dump = the lead1 frame: one decision per dispute, the dispute's
##            earliest COW originator; coalition flag = partner within the build's window of onset). Reported: coalition / bilateral attack-surface
##            contrasts and the coalition - bilateral differences (M at dM = -1, R at dR = -1, diagonal S1_DIAG), three-way clustered SEs.
##   theta:   stage-1 target FE (s1_fit_fe), repeat targets, centred, clipped at +-5; bbar = mean over the target side at onset (as joint_fe_cell).
##   Stage 2: MONTHLY multinomial logit (stay out / join attacker A / join target B / co-originate O) on the build's monthly rows, sides updated
##            every month from the carried rosters: mean tie to each side (main edges of the build), log side sizes, combined capability share of
##            the side joined, duration pieces, the onset dyadic design (S2_REF_DESIGN without the frozen one-shot tie / share / size terms),
##            plus bbar. Availability from the build's monthly masks; originator entry only for likely-tier candidates (R/lib/s2_cell.R mnl_avail_monthly).
##   Inference: two-way (candidate x dispute) SEs for the point fit; dispute Bayesian bootstrap (boot_weights, Exp(1) dispute weights, seed 123)
##            that refits stage 1 (S1NF and the target FE), rebuilds bbar and refits stage 2 in every draw. Percentile 95% intervals and
##            bootstrap two-sided p (2 x min share on either side of 0); marks *** .001, ** .01, * .05, dagger .1.
## The monthly ties come from the build's main edges, so --spec must be the build's main measure (checked against the build meta).
##   Two-way (PI 2026-12-23, --twoway=1): stage 1 also carries anticipated recruitment (LAz) and defence (LBz) of every candidate target, from the
##            monthly stage 2's onset joining probabilities on the counterfactual onset design (R/lib/s2_cf.R, checked exactly against the build);
##            stage 2 carries the target's theta (bbar) from stage 1; iterated to a fixed point (coalition - bilateral contrasts move < 0.01,
##            at most 10 rounds), in the point fit and inside every bootstrap draw (warm start from the point solution). Two-way quantities are
##            named TW:*; one-way quantities are unchanged. Draws whose loop does not converge are excluded from the TW:* summaries and counted.
##   Measures: the monthly ties are recomputed from --spec's own edges (s2_ties, as the build); for the build's own measure they must equal the
##            build's ties exactly (checked), so any measure with the build's state-year coverage can be run (e.g. the IGO-hyperedge measure).
## Usage: Rscript R/s2_monthly_main.R --build=DIR --dump=FILE --positions=FILE --spec=ID --edges_dir=DIR --out=DIR [--B=2000] [--cores=8] [--block=50]
##        [--twoway=1 --layers=<OUT>/layers_dy.rds]   (--B=0: point fit only)
suppressPackageStartupMessages({ library(data.table); library(parallel); library(survival) })
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); RD <- dirname(normalizePath(this_file))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R", "s2_pairwise.R")) source(file.path(RD, "lib", f))
setwd(dirname(RD))   # repo root: s2_spec_edges sources R/lib/grid.R by a relative path for grid measures
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
BUILD <- opt("build"); DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); EDIR <- opt("edges_dir"); OUT <- opt("out")
NB <- as.integer(opt("B", "2000")); CORES <- as.integer(opt("cores", "8")); BLOCK <- as.integer(opt("block", "50"))
TIE <- opt("tie", "each"); TIE_SEED <- as.integer(opt("tie_seed", "123"))   # PI 2026-12-23: co-starter tie rule (R/lib/s2_cell.R s1_tie_rule; main "each")
RIV <- opt("rivalry", "1"); stopifnot(RIV %in% c("0", "1"))   # PI 2026-12-24: strategic rivalry in the main stage-1 controls
GAPS <- opt("gaps", "raw"); stopifnot(GAPS %in% c("raw", "capped"))   # PI 2026-12-24: capped = 1st / 99th percentile gap cap (R/lib/s2_cell.R s1_cap_gaps / s2_cap_gaps)
TWOWAY <- as.integer(opt("twoway", "0")); LAYF <- opt("layers"); TW_TOL <- 0.01; TW_MAX <- 10L
UNITW <- as.integer(opt("unit_weights_test", "0"))   # TEST ONLY (plan test 3): every bootstrap weight 1, so each draw must equal the point fit
if (UNITW == 1L && grepl("monthly_main|multiverse|/paper/", OUT)) stop("--unit_weights_test=1 is for tests only and may not write into a paper or multiverse output folder")
stopifnot(!is.null(BUILD), !is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(EDIR), !is.null(OUT), NB >= 0L, BLOCK >= 1L, TWOWAY %in% 0:1)
if (TWOWAY == 1L) { stopifnot(!is.null(LAYF), file.exists(LAYF)); source(file.path(RD, "lib", "s2_cf.R")) }
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); t0 <- Sys.time()
say <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); cat(s, "\n"); cat(s, "\n", file = file.path(OUT, "monthly_main.log"), append = TRUE) }

## ---- 1. inputs -------------------------------------------------------------------------------------------------------------------------
B <- s2_base(BUILD); W_REF <- B$window; dump <- readRDS(DUMPF); ROLES <- dump$roles
stopifnot(identical(ROLES, c("bil", "coal")), dump$variant %in% c("lead1n", "lead1"))   # the main frame (06_make_variants.R --variant=lead1n; lead1 = lowest-ccode tie rule)
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
mp <- B$meta; SAME_M <- !is.null(mp$poscol) && identical(mp$poscol, SPEC)   # the build's own measure: recomputed monthly ties must equal the build's
E <- s2_spec_edges("core", SPEC, EDIR); X <- s2_prepare(B, key, R, E); D <- s1_prepare(dump, key, R)
if (RIV == "1") { D <- add_rival_tm1(D); dump$Z_cols <- c(dump$Z_cols, "rival_tm1") }
if (identical(dump$variant, "lead1n")) { n0 <- D[chosen == 1L, .N]; D <- s1_tie_rule(D, TIE, key, R, as.data.table(B$SI$PV)[, .(ccode, year, M)], ROLES, TIE_SEED)
  say("tie rule %s%s: %d -> %d stage-1 decisions", TIE, if (TIE == "rand") sprintf(" (seed %d)", TIE_SEED) else "", n0, D[chosen == 1L, .N]) } else stopifnot(TIE == "each")
if (GAPS == "capped") { stopifnot(TWOWAY == 0L); D <- s1_cap_gaps(D, ROLES); X <- s2_cap_gaps(X)   # the two-way counterfactual grid is built from raw gaps: not with --gaps=capped
  say("gaps capped at the 1st / 99th percentiles: stage 1 %s; stage 2 rows capped %s", paste(sprintf("%s %.3g", names(attr(D, "caps")), attr(D, "caps")), collapse = " "), paste(sprintf("%s %d", names(attr(X, "caps")), attr(X, "caps")), collapse = " ")) }
ref_order <- names(sort(table(D[chosen == 1L, c2]), decreasing = TRUE))
say("build %s (W %d) | main frame %s: %d decisions, %d coalition | spec %s", BUILD, W_REF, basename(DUMPF), D[chosen == 1L, .N], D[chosen == 1L & type == 1L, .N], SPEC)
## F-02 (PI-approved plan 2026-12-23, Fable audit): stage-1 gaps from the initiating side at onset for coalition decisions (summed / tie-weighted
## capability and PageRank of the lead and its onset partners), partners out of their own coalition's choice set; robustness columns, one-way,
## bootstrapped with the rest (R/lib/s2_cell.R s1_side_gaps, S1_SIDE_COLS). The main model (lead gaps, full choice set) is unchanged.
CLF <- file.path(BUILD, "s2_classification_w0_6.rds"); stopifnot(file.exists(CLF))
CL1 <- as.data.table(readRDS(CLF))[W == W_REF]; stopifnot(nrow(CL1) > 0L)
## the side-gap columns are robustness for the attacker's OWN gaps; under --tie=avg the gaps are already co-starter averages, so they are skipped
if (GAPS == "capped") { DSC <- list(); say("F-02 side-gap columns skipped under --gaps=capped (built from raw gaps)") } else if (TIE == "avg") { DSC <- list(); say("F-02 side-gap columns skipped under --tie=avg (gaps are co-starter averages)") } else {
SG <- s1_side_gaps(D, CL1, key, R, as.data.table(B$SI$PV)[, .(ccode, year, M)], E)
DSC <- lapply(S1_SIDE_COLS, function(v) s1_regap(SG$D[is_partner == FALSE], v[1], v[2], ROLES))
fwrite(SG$PT, file.path(OUT, "f02_partners.csv"))
say("F-02: %d onset partners over %d coalition decisions (1 to %d each; %d partner rows left their coalition's choice set); median coalition gap shift: M sum %.2f tw %.2f, R sum %.2f tw %.2f",
    nrow(SG$PT), uniqueN(SG$PT$ev_id), max(SG$PT[, .N, by = ev_id]$N), SG$D[is_partner == TRUE, .N],
    SG$D[chosen == 1L & type == 1L, median(dM_sum - dM_lead)], SG$D[chosen == 1L & type == 1L, median(dM_tw - dM_lead)],
    SG$D[chosen == 1L & type == 1L, median(dR_sum - dR_lead)], SG$D[chosen == 1L & type == 1L, median(dR_tw - dR_lead)]) }
## F-04/05 rows for one stage-1 fit: the surface pieces (s1_f45) and the five coal - bil coefficient differences (for the bootstrap Wald)
f45_fit <- function(Dx, m, vc) { if (!is.null(m)) { Dx <- copy(Dx); Dx[, w := w * m[as.character(disp)]]; Dx <- Dx[w > 0] }
  mm <- s1_fit_nofe(Dx, dump); b <- coef(mm); k <- names(b) %in% s1_terms(dump); V <- if (vc) s1_vc3w(mm, Dx)[k, k] else NULL
  list(r = s1_f45(b[k], V, ROLES), d = s1_f45_dcoef(b[k], ROLES)) }
f45_q <- function(F, tag) { r <- F$r[!axis %in% c("W_curv", "W_surf")]
  c(setNames(r$est, paste("F45", tag, r$alt, r$axis, r$gap, sep = ".")), setNames(F$d, paste("F45", tag, "dcoef", names(F$d), sep = "."))) }
f45_pt <- function(F, tag, pre = "") rbind(F$r[!axis %in% c("W_curv", "W_surf"), .(quantity = paste0(pre, paste("F45", tag, alt, axis, gap, sep = ".")), est, se)],
                                           data.table(quantity = paste0(pre, paste("F45", tag, "dcoef", names(F$d), sep = ".")), est = unname(F$d), se = NA_real_))
f45_wald <- function(F, tag, pre = "") F$r[axis %in% c("W_curv", "W_surf"), .(quantity = paste0(pre, paste("F45", tag, alt, axis, sep = ".")), stat = est, df = se,
                                                                              p = pchisq(est, se, lower.tail = FALSE), source = "analytic (three-way clustered)")]

## ---- 2. monthly stage-2 rows with live sides (PI 2026-12-24: built by the shared library, R/lib/s2_cell.R s2_monthly_design, so every sweep
## cell fits this same stage 2; the code moved there unchanged and was checked to reproduce this script's point fit exactly) -----------------
MD <- s2_monthly_design(B, X, E, same_measure = SAME_M)
if (SAME_M) say("monthly ties recomputed from the spec's edges equal the build's (build's own measure)") else say("monthly ties recomputed from the edges of %s (not the build's measure)", SPEC)
## PI 2026-12-24 (paper roles plan, appendix): --goal_shift=terr adds a territorial-war shift to every joiner surface: terr_war = 1 when the
## dispute's stage-1 originators made a territorial revisionist claim (GML 2.2.1 via peacesciencer gml_dirdisp; unmatched disputes 0).
## The goal is coded after the fact; descriptive appendix fit, point estimate only.
GOAL <- opt("goal_shift", "none"); stopifnot(GOAL %in% c("none", "terr"))
if (GOAL == "terr") { stopifnot(NB == 0L, TWOWAY == 0L)
  g <- as.data.table(peacesciencer::gml_dirdisp)
  GP <- unique(rbind(g[, .(dispnum, ccode = ccode1, rev = revstate1, rt = revtype11)], g[, .(dispnum, ccode = ccode2, rev = revstate2, rt = revtype21)]))
  GP <- GP[, .(terr = as.integer(any(rev == 1 & rt == 1, na.rm = TRUE))), by = .(dispnum, ccode)]
  OR <- unique(D[chosen == 1L, .(dispnum = disp, ccode = c1)])
  TW <- merge(OR, GP, by = c("dispnum", "ccode"), all.x = TRUE)[, .(terr_war = as.integer(any(terr == 1L, na.rm = TRUE))), by = dispnum]
  MD$M <- merge(MD$M, TW, by = "dispnum", all.x = TRUE); MD$M[is.na(terr_war), terr_war := 0L]
  for (v in c("dM", "dM2", "dR", "dR2", "dMR")) for (sd in c("sA_", "sB_")) MD$M[, paste0(sd, v, "_terr") := get(paste0(sd, v)) * terr_war]
  MD$DSN$A <- c(MD$DSN$A, paste0("sA_", c("dM", "dM2", "dR", "dR2", "dMR"), "_terr")); MD$DSN$O <- c(MD$DSN$O, paste0("sA_", c("dM", "dM2", "dR", "dR2", "dMR"), "_terr"))
  MD$DSN$B <- c(MD$DSN$B, paste0("sB_", c("dM", "dM2", "dR", "dR2", "dMR"), "_terr"))
  say("goal shift: territorial wars %d of %d disputes; joiner choices in territorial wars A %d B %d O %d", TW[terr_war == 1L, .N], uniqueN(MD$M$dispnum),
      MD$M[y == "A" & terr_war == 1L, .N], MD$M[y == "B" & terr_war == 1L, .N], MD$M[y == "orig" & terr_war == 1L, .N]) }
M <- MD$M; DSN <- MD$DSN; n_zero <- MD$n_zero
if (opt("save_design", "0") == "1") { need <- c("y", "avail_A", "avail_B", "avail_orig", "likely", "sA_dM", "sA_dR", "sB_dM", "sB_dR"); stopifnot(all(need %in% names(M)))   # PI 2026-12-24 (paper roles plan): realized joiner positions
  saveRDS(list(M = M[, .(dispnum, ccode, m, y, avail_A, avail_B, avail_orig, likely, dM_kB = sA_dM, dR_kB = sA_dR, dM_kA = sB_dM, dR_kA = sB_dR)], sM = B$SI$sM), file.path(OUT, "s2_design_gaps.rds")) }   # sA_ = gaps to side B (fought by A and O joiners), sB_ = gaps to side A
say("monthly rows %d (dropped %d with an empty side capability sum); outcomes %s; disputes %d", nrow(M), n_zero, paste(names(table(M$y)), table(M$y), collapse = " "), uniqueN(M$dispnum))

## ---- 3. one fit (point or a bootstrap draw): stage 1 between targets, theta, monthly stage 2 ------------------------------------------
REP <- { n <- table(D[chosen == 1L, c2]); names(n)[n >= 2] }
## PI 2026-12-23: every stage-2 dispute is kept. A target side with no repeat target (no theta) gets bbar = 0 and bbar_none = 1, the
## counterfactual design (R/lib/s2_cf.R) treats a non-repeat candidate the same way; before this the 38 such disputes (of 544) were dropped
## bbar per dispute: bbar_table (R/lib/s2_cell.R), inside s2_monthly_fit
fit_all <- function(m = NULL, vc = FALSE, start_b = NULL) {
  Db <- copy(D); if (!is.null(m)) { Db[, w := w * m[as.character(disp)]]; Db <- Db[w > 0] }
  m1 <- s1_fit_nofe(Db, dump); b1 <- coef(m1); k1 <- names(b1) %in% s1_terms(dump)
  V1 <- if (vc) s1_vc3w(m1, Db)[k1, k1] else NULL
  c1 <- rbind(s1_contrasts(b1[k1], V1, ROLES), s1_diff_contrasts(b1[k1], V1, ROLES))
  c1 <- c1[(axis == "M" & gap == -1) | (axis == "R" & gap == -1) | (axis == "MR" & gap == 1)]
  s1 <- s1_fit_fe(Db, dump, ref_order); bb <- coef(s1$m); be <- bb[grepl("^tfe", names(bb))]; names(be) <- sub("^tfe", "", names(be))
  ## PI 2026-12-23 robustness, bootstrapped with the rest: (FE) the coalition - bilateral contrasts net of each target's overall attractiveness
  ## (repeat-target FE fit; the choice set is the ever-chosen targets); (NFR) the no-FE fit on that same restricted sample, so the FE - NF gap
  ## splits into a choice-set part (NF vs NFR) and an attractiveness part (NFR vs FE)
  kf <- names(bb) %in% s1_terms(dump); Vf <- if (vc) s1_vc3w(s1$m, s1$dd)[kf, kf] else NULL
  cf <- rbind(s1_contrasts(bb[kf], Vf, ROLES), s1_diff_contrasts(bb[kf], Vf, ROLES)); cf <- cf[(axis == "M" & gap == -1) | (axis == "R" & gap == -1) | (axis == "MR" & gap == 1)]
  mr <- s1_fit_nofe(s1$dd, dump); br <- coef(mr); kr <- names(br) %in% s1_terms(dump); Vr <- if (vc) s1_vc3w(mr, s1$dd)[kr, kr] else NULL
  cr <- rbind(s1_contrasts(br[kr], Vr, ROLES), s1_diff_contrasts(br[kr], Vr, ROLES)); cr <- cr[(axis == "M" & gap == -1) | (axis == "R" & gap == -1) | (axis == "MR" & gap == 1)]
  refb <- setdiff(intersect(ref_order, as.character(unique(Db[chosen == 1L, c2]))), names(be))[1]; be <- c(setNames(0, refb), be)
  b <- be[names(be) %in% REP & is.finite(be)]; b <- pmin(pmax(b - mean(b), -5), 5)
  f2 <- s2_monthly_fit(MD, B$TS, b, m, vc = vc, start_b = start_b, label = if (is.null(m)) "monthly_point" else "monthly_boot")
  ## F-02 / F-04/05: lead_nodrop = the main fit above; side columns refit; a failed side-column fit in a draw leaves only its rows NA
  f45 <- list(lead_nodrop = list(r = s1_f45(b1[k1], V1, ROLES), d = s1_f45_dcoef(b1[k1], ROLES)))
  for (cn in names(DSC)) f45[[cn]] <- if (is.null(m)) f45_fit(DSC[[cn]], m, vc) else tryCatch(f45_fit(DSC[[cn]], m, vc), error = function(e) NULL)
  qf <- unlist(lapply(names(f45), function(cn) if (!is.null(f45[[cn]])) f45_q(f45[[cn]], cn)))
  q1 <- c(setNames(c1$est, paste("S1NF", c1$alt, c1$axis, c1$gap, sep = ".")), setNames(cf$est, paste("S1FE", cf$alt, cf$axis, cf$gap, sep = ".")),
          setNames(cr$est, paste("S1NFR", cr$alt, cr$axis, cr$gap, sep = ".")))
  list(q = c(q1, qf, f2$b[grepl(":", names(f2$b)) & !grepl("int@mean", names(f2$b))]), c1 = c1, cf = cf, cr = cr, f2 = f2, f45 = f45, n_disp2 = f2$n_disp, n_rows2 = f2$n,
       n_fe = c(rows = nrow(s1$dd), targets = uniqueN(s1$dd$c2)), m1 = if (vc) m1 else NULL, D1 = if (vc) Db else NULL, b1k = b1[k1], V1 = V1) }

## ---- 3b. two-way loop (PI 2026-12-23): stage 1 <-> anticipated joining to a fixed point -----------------------------------------------
## Round r: stage 1 (S1NF + LAz, LBz of round r - 1; none at the start of the point fit), theta (target FE on the same terms), monthly stage 2
## with bbar, then LA / LB of every candidate target from the stage-2 fit (cf_anticip). Converged when the coalition - bilateral contrasts move
## < TW_TOL between consecutive rounds; the reported fit is the last round's. start = an LA / LB table (warm start: bootstrap draws).
if (TWOWAY == 1L) {
  LAY <- readRDS(LAYF); CFI <- cf_inputs(B, key, R, E, LAY); rm(LAY)
  DTs <- as.data.table(readRDS(file.path(BUILD, "s2_disputes.rds")))
  GRID <- cf_grid(D, DTs, CFI, W_REF, unique(unlist(DSN))); rm(CFI); invisible(gc())
  say("two-way: counterfactual onset grid %s rows over %d candidate targets of %d decisions (%d rows dropped for a missing term; %d candidates without a t - 1 capability share get LA = LB = 0)",
      format(nrow(GRID$G), big.mark = ","), uniqueN(GRID$G$id), uniqueN(GRID$G$ev_id), GRID$n_na, GRID$n_nocap)
  say("two-way: %d stage-1 decisions without a stage-2 dispute record and %d candidates without grid rows get LA = LB = 0", GRID$n_nodisp, GRID$n_nogrid) }
tw_fit <- function(m = NULL, vc = FALSE, start = NULL, start_b = NULL) {
  Db <- copy(D); if (!is.null(m)) { Db[, w := w * m[as.character(disp)]]; Db <- Db[w > 0] }
  LL <- start; prev <- NULL; rounds <- 0L; conv <- FALSE
  for (r in 0:TW_MAX) {
    extra <- character(0)
    if (!is.null(LL)) { rmc <- intersect(c("LA", "LB", "LAz", "LBz"), names(Db)); if (length(rmc)) Db[, (rmc) := NULL]; Db[LL, on = .(ev_id, c2 = j), `:=`(LA = i.LA, LB = i.LB)]
      Db[is.na(LA), LA := 0]; Db[is.na(LB), LB := 0]; stopifnot(sd(Db$LA) > 0, sd(Db$LB) > 0)
      Db[, `:=`(LAz = (LA - mean(LA)) / sd(LA), LBz = (LB - mean(LB)) / sd(LB))]; extra <- c("LAz", "LBz") }
    m1 <- s1_fit_nofe(Db, dump, extra); b1 <- coef(m1); k1 <- names(b1) %in% s1_terms(dump)
    V1 <- if (vc) s1_vc3w(m1, Db) else NULL
    c1 <- rbind(s1_contrasts(b1[k1], if (vc) V1[k1, k1] else NULL, ROLES), s1_diff_contrasts(b1[k1], if (vc) V1[k1, k1] else NULL, ROLES))
    c1 <- c1[(axis == "M" & gap == -1) | (axis == "R" & gap == -1) | (axis == "MR" & gap == 1)]
    s1 <- s1_fit_fe(Db, dump, ref_order, terms = c(s1_terms(dump), extra, dump$Z_cols)); bb <- coef(s1$m)
    kf <- names(bb) %in% s1_terms(dump); Vf3 <- if (vc) s1_vc3w(s1$m, s1$dd) else NULL; Vf <- if (vc) Vf3[kf, kf] else NULL
    cf <- rbind(s1_contrasts(bb[kf], Vf, ROLES), s1_diff_contrasts(bb[kf], Vf, ROLES)); cf <- cf[(axis == "M" & gap == -1) | (axis == "R" & gap == -1) | (axis == "MR" & gap == 1)]
    mr <- s1_fit_nofe(s1$dd, dump, extra); br <- coef(mr); kr <- names(br) %in% s1_terms(dump); Vr <- if (vc) s1_vc3w(mr, s1$dd)[kr, kr] else NULL
    cr <- rbind(s1_contrasts(br[kr], Vr, ROLES), s1_diff_contrasts(br[kr], Vr, ROLES)); cr <- cr[(axis == "M" & gap == -1) | (axis == "R" & gap == -1) | (axis == "MR" & gap == 1)]
    bfe <- if (length(extra)) bb[extra] else NULL; sfe <- if (length(extra) && vc) sqrt(diag(Vf3))[extra] else NULL   # three-way clustered   # PI 2026-12-23: LAz/LBz with repeat-target FE (reported, diagnostic)
    be <- bb[grepl("^tfe", names(bb))]; names(be) <- sub("^tfe", "", names(be))
    refb <- setdiff(intersect(ref_order, as.character(unique(Db[chosen == 1L, c2]))), names(be))[1]; be <- c(setNames(0, refb), be)
    th <- be[names(be) %in% REP & is.finite(be)]; th <- pmin(pmax(th - mean(th), -5), 5)
    f2 <- s2_monthly_fit(MD, B$TS, th, m, vc = vc, start_b = start_b, label = if (is.null(m)) "twoway_point" else "twoway_boot")
    cur <- setNames(c1$est, paste(c1$alt, c1$axis, c1$gap, sep = "."))
    if (!is.null(prev) && max(abs(cur - prev)) < TW_TOL) { conv <- TRUE; break }
    if (r == TW_MAX) break
    LL <- cf_anticip(f2, GRID, th); prev <- cur; rounds <- r + 1L; start_b <- f2$b }
  ex <- if (length(extra)) c(b1[extra], if (vc) sqrt(diag(V1))[extra] else NULL) else NULL
  f45 <- list(r = s1_f45(b1[k1], if (vc) V1[k1, k1] else NULL, ROLES), d = s1_f45_dcoef(b1[k1], ROLES))   # F-04/05 rows of the two-way (lead) model
  q <- c(setNames(c1$est, paste("TW:S1NF", c1$alt, c1$axis, c1$gap, sep = ".")), setNames(b1[extra], paste0("TW:S1.", extra)), if (length(bfe)) setNames(bfe, paste0("TW:S1FE.", extra)),
         setNames(cf$est, paste("TW:S1FE", cf$alt, cf$axis, cf$gap, sep = ".")), setNames(cr$est, paste("TW:S1NFR", cr$alt, cr$axis, cr$gap, sep = ".")),
         setNames(f45_q(f45, "lead"), paste0("TW:", names(f45_q(f45, "lead")))),
         setNames(f2$b[grepl(":", names(f2$b)) & !grepl("int@mean", names(f2$b))], paste0("TW:", names(f2$b)[grepl(":", names(f2$b)) & !grepl("int@mean", names(f2$b))])))
  list(q = q, c1 = c1, f2 = f2, f45 = f45, b1 = b1, V1 = V1, extra = extra, LL = LL, rounds = rounds, converged = conv, bfe = bfe, sfe = sfe, cf = cf, cr = cr) }

## ---- 4. point fit ------------------------------------------------------------------------------------------------------------------------
P0 <- fit_all(vc = TRUE)
se2 <- sqrt(diag(P0$f2$V)); nm2 <- names(P0$f2$b)
PT <- rbind(P0$c1[, .(quantity = paste("S1NF", alt, axis, gap, sep = "."), est, se)],
            P0$cf[, .(quantity = paste("S1FE", alt, axis, gap, sep = "."), est, se)], P0$cr[, .(quantity = paste("S1NFR", alt, axis, gap, sep = "."), est, se)],
            rbindlist(lapply(names(P0$f45), function(cn) f45_pt(P0$f45[[cn]], cn))),
            data.table(quantity = nm2, est = unname(P0$f2$b), se = unname(se2[nm2])))
WALD <- rbindlist(lapply(names(P0$f45), function(cn) f45_wald(P0$f45[[cn]], cn)))
if (TWOWAY == 1L) {
  T0 <- tw_fit(vc = TRUE)
  if (!T0$converged) { PT[, z := est / se]; fwrite(PT, file.path(OUT, "monthly_main_point.csv"))   # audit A-04: keep the one-way point fit
    stop(sprintf("two-way point fit did not converge in %d rounds (one-way point fit written)", TW_MAX)) }
  se2t <- sqrt(diag(T0$f2$V)); nmt <- names(T0$f2$b); se1t <- sqrt(diag(T0$V1))
  PT <- rbind(PT, T0$c1[, .(quantity = paste("TW:S1NF", alt, axis, gap, sep = "."), est, se)],
              data.table(quantity = paste0("TW:S1.", T0$extra), est = unname(T0$b1[T0$extra]), se = unname(se1t[T0$extra])),
              data.table(quantity = paste0("TW:S1FE.", T0$extra), est = unname(T0$bfe), se = unname(T0$sfe)),   # three-way clustered
              T0$cf[, .(quantity = paste("TW:S1FE", alt, axis, gap, sep = "."), est, se)], T0$cr[, .(quantity = paste("TW:S1NFR", alt, axis, gap, sep = "."), est, se)],
              f45_pt(T0$f45, "lead", "TW:"),
              data.table(quantity = paste0("TW:", nmt), est = unname(T0$f2$b), se = unname(se2t[nmt])))
  WALD <- rbind(WALD, f45_wald(T0$f45, "lead", "TW:"))
  say("two-way point: converged in %d rounds | coal-bil M %.2f R %.2f diagonal %.2f | LAz %.2f (%.2f) LBz %.2f (%.2f) | stage-2 bbar A %.2f B %.2f",
      T0$rounds, T0$c1[alt == "coal-bil" & axis == "M", est], T0$c1[alt == "coal-bil" & axis == "R", est], T0$c1[alt == "coal-bil" & axis == "MR", est],
      T0$b1[["LAz"]], se1t[["LAz"]], T0$b1[["LBz"]], se1t[["LBz"]], T0$f2$b[["A:bbar"]], T0$f2$b[["B:bbar"]])
  saveRDS(list(LL = T0$LL, rounds = T0$rounds), file.path(OUT, "twoway_point_anticipation.rds")) }
## PI 2026-12-24 pairwise surface comparisons (R/lib/s2_pairwise.R), point fit: within stage 1 (coal - bil, three-way V), within stage 2
## (B - A, O - A, O - B, two-way V) and across stages (6 shape tests, stacked dispute-level influence); tests and the full difference maps
PW1 <- s1_pairs(P0$b1k, P0$V1, ROLES, map = TRUE); PW2 <- s2_pairs(P0$f2, map = TRUE); PWX <- pairs_cross(P0$m1, P0$D1, P0$f2, ROLES, map = TRUE)
PWT <- rbind(PW1$tests, PW2$tests, PWX$tests); PWT[, p := fifelse(grepl("PW$", stage), pchisq(est, se, lower.tail = FALSE), fifelse(grepl("P$", stage) & is.finite(se), 2 * pnorm(-abs(est / se)), NA_real_))]
fwrite(PWT, file.path(OUT, "pairwise_tests.csv")); fwrite(rbind(PW1$map, PW2$map, PWX$map), file.path(OUT, "pairwise_maps.csv")); saveRDS(PWX$bv, file.path(OUT, "pairwise_cross_inputs.rds"))   # surfaces and stacked V of each cross pair
saveRDS(list(I = s2_infl(P0$f2), b = P0$f2$b, V = P0$f2$V), file.path(OUT, "s2_influence.rds"))   # PI 2026-12-24 (paper roles plan): stage-2 dispute-level influence, for cross-stage tests against the staying-out stage 1
say("pairwise: %s | cross-stage shape tests: %s (max |stacked cross-covariance| %.2g)",
    paste(PWT[stage %in% c("S1PW", "S2PW") & axis == "whole", sprintf("%s whole chi2 %.1f p %.3f", alt, est, p)], collapse = "; "),
    paste(PWT[stage == "XSPW", sprintf("%s %.1f p %.3f", alt, est, p)], collapse = "; "), PWX$V12_max)
P0$m1 <- NULL; P0$D1 <- NULL
PT[, z := est / se]
fwrite(PT, file.path(OUT, "monthly_main_point.csv")); fwrite(WALD, file.path(OUT, "monthly_main_f45_wald.csv"))
say("F-02 / F-04/05 point (coal-bil, analytic): %s", paste(sprintf("%s M %.2f R+1 %.2f diag %.2f dMR %.2f", names(P0$f45),
    sapply(P0$f45, function(F) F$r[alt == "coal-bil" & axis == "M", est]), sapply(P0$f45, function(F) F$r[alt == "coal-bil" & axis == "R" & gap == 1, est]),
    sapply(P0$f45, function(F) F$r[alt == "coal-bil" & axis == "MR", est]), sapply(P0$f45, function(F) F$r[alt == "coal-bil" & axis == "int", est])), collapse = " | "))
say("point: stage 1 coal-bil M %.2f R %.2f diagonal %.2f | stage 2 on %d disputes, %d rows | join target: tie to target %.2f, tie to attacker %.2f, bbar %.2f",
    PT[quantity == "S1NF.coal-bil.M.-1", est], PT[quantity == "S1NF.coal-bil.R.-1", est], PT[quantity == "S1NF.coal-bil.MR.1", est], P0$n_disp2, P0$n_rows2,
    PT[quantity == "B:mean_tie_B", est], PT[quantity == "B:mean_tie_A", est], PT[quantity == "B:bbar", est])

## ---- 5. dispute Bayesian bootstrap (resumable in blocks; draws identical across reruns: boot_weights seed 123) ------------------------
if (NB == 0L) { say("MONTHLY_MAIN_DONE %s (point fit only, --B=0; %.1f min)", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins"))); quit(save = "no") }
disp_all <- sort(unique(c(as.integer(D$disp), M$dispnum))); WTS <- boot_weights(disp_all, NB)
if (UNITW == 1L) { WTS <- lapply(WTS, function(m) { m[] <- 1; m }); say("TEST: unit bootstrap weights (--unit_weights_test=1); not for results") }
## G-035: the signature covers every build file the model reads (rosters, disputes, monthly rows, surface inputs, classification, one-shot rows),
## the spec's edge file, the dump, the positions and the code
EF <- s2_edge_file(SPEC, EDIR)
SIG <- paste(c(SPEC, NB, TWOWAY, UNITW, TIE, TIE_SEED, GAPS, RIV, tools::md5sum(c(DUMPF, POSF, EF, unname(s2_build_files(BUILD, "build")), normalizePath(this_file),
                                           file.path(RD, "lib", c("s2.R", "s2_fit.R", "s2_cell.R", "s2_pairwise.R", "sry.R", if (TWOWAY == 1L) "s2_cf.R")), if (TWOWAY == 1L) LAYF))), collapse = ",")
DRF <- file.path(OUT, "monthly_main_draws.rds"); QN <- c(names(P0$q), if (TWOWAY == 1L) c(names(T0$q), "TW:rounds", "TW:converged"))
DR <- if (file.exists(DRF)) { z <- readRDS(DRF); if (identical(z$sig, SIG)) z$M else { say("inputs changed: draws restarted"); NULL } } else NULL
if (is.null(DR)) DR <- matrix(NA_real_, NB, length(QN), dimnames = list(NULL, QN))
todo <- which(rowSums(!is.na(DR)) == 0)   # draws not yet run (a failed draw stays all-NA and is retried on a rerun)
if (length(todo)) for (st in seq(1, length(todo), by = BLOCK)) {   # G-034: a finished run resumes without building an empty sequence
  ii <- todo[st:min(st + BLOCK - 1L, length(todo))]
  L <- mclapply(ii, function(i) tryCatch({ q <- fit_all(WTS[[i]], start_b = P0$f2$b)$q
    if (TWOWAY == 1L) { tq <- tryCatch({ T <- tw_fit(WTS[[i]], start = T0$LL, start_b = T0$f2$b)
        c(if (T$converged) T$q else setNames(rep(NA_real_, length(T0$q)), names(T0$q)), "TW:rounds" = T$rounds, "TW:converged" = as.numeric(T$converged)) },
        error = function(e) c(setNames(rep(NA_real_, length(T0$q)), names(T0$q)), "TW:rounds" = NA_real_, "TW:converged" = 0))
      q <- c(q, tq) }
    q[QN] }, error = function(e) rep(NA_real_, length(QN))), mc.cores = CORES, mc.preschedule = FALSE)
  ## a worker killed by the OS (e.g. out of memory) returns NULL or a try-error from mclapply: that draw stays all-NA (retried on a rerun) and is counted
  bad <- 0L; for (j in seq_along(ii)) { r <- L[[j]]; if (is.numeric(r) && length(r) == length(QN)) DR[ii[j], ] <- r else bad <- bad + 1L }
  if (bad) say("WARNING: %d draw(s) in this block returned no result (worker died, often out of memory: lower --cores); left NA, retried on a rerun", bad)
  saveRDS(list(M = DR, sig = SIG), paste0(DRF, ".tmp")); stopifnot(file.rename(paste0(DRF, ".tmp"), DRF))
  say("bootstrap: %d of %d draws done (%d failed so far)", sum(rowSums(!is.na(DR)) > 0), NB, sum(rowSums(!is.na(DR)) == 0 & seq_len(NB) %in% todo[seq_len(st + length(ii) - 1L)])) }
one <- !grepl("^TW:", QN); ok <- rowSums(is.na(DR[, one & !grepl("^O:", QN) & !grepl("^F45\\.", QN), drop = FALSE])) == 0
for (cn in names(DSC)) say("F-02 column %s: %d of %d usable draws fit", cn, sum(ok & is.finite(DR[, paste0("F45.", cn, ".coal-bil.M.-1")])), sum(ok))
say("bootstrap: %d of %d draws usable (one-way)", sum(ok), NB); if (sum(ok) < 0.9 * NB) stop(sprintf("only %d of %d bootstrap draws usable", sum(ok), NB))
okT <- rep(TRUE, NB); TWFAIL <- FALSE
if (TWOWAY == 1L) { okT <- ok & DR[, "TW:converged"] %in% 1 & rowSums(is.na(DR[, grepl("^TW:", QN) & !grepl("^TW:O:", QN) & !grepl("^TW:F45\\.", QN), drop = FALSE])) == 0
  fwrite(data.table(draw = seq_len(NB), rounds = DR[, "TW:rounds"], converged = DR[, "TW:converged"], usable = okT), file.path(OUT, "twoway_convergence.csv"))
  say("two-way bootstrap: %d of %d draws converged and usable; rounds median %.0f (max %.0f)", sum(okT), NB, median(DR[okT, "TW:rounds"]), max(DR[okT, "TW:rounds"]))
  TWFAIL <- sum(okT) < 0.9 * NB }   # audit A-04: the one-way table is still written; the run stops after it

## ---- 6. summary table ------------------------------------------------------------------------------------------------------------------
## G-033: two-sided bootstrap p with the finite-draw correction, p = min(1, 2 min((#{x <= 0} + 1) / (n + 1), (#{x >= 0} + 1) / (n + 1))), so
## p >= 2 / (n + 1) > 0; significance marks are printed only with at least MIN_MARK_DRAWS valid draws for that quantity (my pick: 200; a
## smoke test with B = 4 printed *** on intervals that excluded the point). Below it the table keeps p_boot but leaves sig empty.
MIN_MARK_DRAWS <- 200L
mark <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ifelse(p < .1, "\u2020", ""))))
if (sum(ok) < MIN_MARK_DRAWS) say("WARNING: %d usable draws (< %d): no significance marks will be printed", sum(ok), MIN_MARK_DRAWS)
QS <- setdiff(QN, c("TW:rounds", "TW:converged")); if (TWFAIL) QS <- QS[!startsWith(QS, "TW:")]
SM <- rbindlist(lapply(QS, function(q) { x <- DR[if (startsWith(q, "TW:")) okT else ok, q]; x <- x[is.finite(x)]; n <- length(x)
  p <- if (n) min(1, 2 * min((sum(x <= 0) + 1) / (n + 1), (sum(x >= 0) + 1) / (n + 1))) else NA_real_
  data.table(quantity = q, point = PT[quantity == q, est], analytic_se = PT[quantity == q, se], boot_median = median(x),
             lo95 = unname(quantile(x, .025)), hi95 = unname(quantile(x, .975)), p_boot = p, sig = if (n >= MIN_MARK_DRAWS) mark(p) else "", n_draws = n) }))
fwrite(SM, file.path(OUT, "monthly_main_table.csv"))
## F-04/05 joint tests with the draws' covariance: W = d' S^-1 d over the coal - bil differences (surface: 5 terms; curvature: dM2, dR2, dMR)
bw <- rbindlist(lapply(unique(sub("\\.dcoef\\..*$", "", grep("F45\\.[^.]+\\.dcoef\\.", QS, value = TRUE))), function(pfx) {
  cols <- paste0(pfx, ".dcoef.coal-bil.", c("dM", "dM2", "dR", "dR2", "dMR")); X <- DR[if (startsWith(pfx, "TW:")) okT else ok, cols, drop = FALSE]
  X <- X[rowSums(!is.finite(X)) == 0, , drop = FALSE]; d <- PT[match(cols, quantity), est]
  rbindlist(lapply(list(W_surf = 1:5, W_curv = 3:5), function(ix) { S <- cov(X[, ix, drop = FALSE]); W <- if (nrow(X) < 10L || min(diag(S)) < 1e-12) NA_real_ else drop(t(d[ix]) %*% MASS::ginv(S) %*% d[ix])   # degenerate (few or identical draws): NA
    data.table(quantity = paste0(pfx, ".coal-bil.", if (length(ix) == 5) "W_surf" else "W_curv"), stat = W, df = length(ix), p = pchisq(W, length(ix), lower.tail = FALSE),
               source = sprintf("bootstrap covariance (%d draws)", nrow(X))) })) }))
fwrite(rbind(WALD, bw), file.path(OUT, "monthly_main_f45_wald.csv"))
print(SM[, .(quantity, point = round(point, 2), lo95 = round(lo95, 2), hi95 = round(hi95, 2), sig)], nrows = 200)
if (TWFAIL) stop(sprintf("only %d of %d two-way draws converged and usable: table written WITHOUT the two-way rows", sum(okT), NB))
say("MONTHLY_MAIN_DONE %s (%.1f min)", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins")))
