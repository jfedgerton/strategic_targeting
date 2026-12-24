## R/s1_stayout.R -- stage 1 with STAYING OUT as the reference (PI 2026-12-23). Rebuild of the Dec 21 non-initiation fit on the current main frame.
## Every state-year chooses among: no attack (reference, utility 0) | attack target j alone (bil) | attack target j in a coalition (coal).
##   U(g, j) = k_g + initiator terms_g (M_i, R_i z-scored by year, major, democracy, any MID at t-1, log system size)
##             + surface_g(dM, dM^2, dR, dR^2, dM*dR) + nine dyadic controls (shared by the two types)
## Initiation decisions are the main frame's (--dump = lead1n: whoever started the war, co-starters each a decision with weight 1/n); each is
## its own stratum. State-years that start no war are sampled at --none_rate (default 0.25, seed 123) and weighted 1 / rate (WESML), so the
## intercepts stay consistent; sampling on the "no attack" outcome alone leaves the slopes consistent either way (Manski-Lerman).
## Gaps exactly as stage 1: dM = (M_i - M_j) / S_M (S_M recovered from the dump), dR = (R_i - R_j) / gap scale of year t, positions at t - 1.
## Dyadic controls from the dyad-year file (--dyads, built Dec 21): land contiguity, log capital distance (z), target democracy, joint democracy,
## defence / offence pact, target major power, joint major power, MID at t - 1, log(1 + prior MIDs in 10 years) (z); all at t - 1.
## SEs: three-way clustered (initiator, dispute or state-year, target; "none" rows target 0), as s1_vc3w.
## Bootstrap (--B > 0; PI 2026-12-23): resample INITIATOR STATES with replacement (seed --boot_seed, default 123), so each state's war decisions and
##   sampled no-war years move together; a state drawn k times has its strata weighted k (equal to duplicating them: weights are constant within a
##   stratum). The no-war sample and the gap scales stay those of the point fit. Draw 0 uses unit counts and must equal the point fit (checked).
##   Writes s1_stayout_boot_draws.csv (every draw's s1_f45 rows, status) and s1_stayout_boot.csv (percentile 95% intervals; share of draws with the
##   point estimate's sign; for the Wald rows, the share of draws with p < .05). Count vectors are drawn up front, so results do not depend on --cores.
## Usage: Rscript R/s1_stayout.R --dump=<lead1n dump> --positions=<positions rds> --spec=<measure> --build=<stage-2 build (capability shares)>
##          --dyads=<DY.rds> --out=<folder> [--none_rate=0.25] [--seed=123] [--tie=each] [--tie_seed=123] [--B=0] [--boot_seed=123] [--cores=1]
suppressPackageStartupMessages({ library(data.table); library(survival) })
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); RD <- dirname(normalizePath(this_file))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path(RD, "lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); BUILD <- opt("build"); DYF <- opt("dyads"); OUT <- opt("out")
RATE <- as.numeric(opt("none_rate", "0.25")); SEED <- as.integer(opt("seed", "123"))
CSW <- opt("costart_weight", "1n"); stopifnot(CSW %in% c("1n", "unit"))   # PI 2026-12-23: unit = each co-starter's state-year decision at full weight
TIE <- opt("tie", "each"); TIE_SEED <- as.integer(opt("tie_seed", "123"))   # PI 2026-12-23: co-starter tie rule; avg has no single initiator state, so not here
NB <- as.integer(opt("B", "0")); BSEED <- as.integer(opt("boot_seed", "123")); CORES <- as.integer(opt("cores", "1")); stopifnot(NB >= 0L, CORES >= 1L)
stopifnot(!is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(BUILD), !is.null(DYF), !is.null(OUT), RATE > 0, RATE <= 1)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
say <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); cat(s, "\n"); cat(s, "\n", file = file.path(OUT, "s1_stayout.log"), append = TRUE) }

## ---- 1. inputs -------------------------------------------------------------------------------------------------------------------------
dump <- readRDS(DUMPF); stopifnot(dump$variant %in% c("lead1n", "lead1"), identical(dump$roles, c("bil", "coal")))
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
B <- s2_base(BUILD); PV <- as.data.table(B$SI$PV)[, .(ccode, year, M)]
DY <- as.data.table(readRDS(DYF)$DY); stopifnot(all(DY$ty == DY$yr - 1L), !anyDuplicated(DY[, .(c1, c2, yr)]))
D0 <- s1_prepare(dump, key, R)
stopifnot(TIE %in% setdiff(TIE_RULES, "avg"), TIE == "each" || dump$variant == "lead1n")
D0 <- s1_tie_rule(D0, TIE, key, R, PV, dump$roles, TIE_SEED)
if (CSW == "unit") { stopifnot(TIE == "each"); D0[, w := w * n_start] }   # undo the 1/n of the lead1n frame
pk <- paste(PV$ccode, PV$year); kk <- paste(key$ccode, key$year)
Mof <- function(c, y) PV$M[match(paste(c, y), pk)]; Rof <- function(c, y) R[match(paste(c, y), kk)]
sMv <- D0[abs(dM) > 0.05, (Mof(c1, yr - 1L) - Mof(c2, yr - 1L)) / dM]; S_M <- median(sMv); stopifnot(max(abs(sMv - S_M)) < 1e-6)
sc <- tapply(R, key$year, s2_gap_scale)
CH <- unique(D0[chosen == 1L, .(ev_id, c1, c2, yr, type, w, disp)]); stopifnot(!anyDuplicated(CH$ev_id))
say("co-starter weight %s", CSW); say("tie rule %s%s", TIE, if (TIE == "rand") sprintf(" (seed %d)", TIE_SEED) else "")
say("main frame %s: %d initiation decisions (%d coalition); S_M %.4f", basename(DUMPF), nrow(CH), CH[type == 1L, .N], S_M)

## ---- 2. dyad-year rows with gaps and controls --------------------------------------------------------------------------------------------
DY[, `:=`(Mi = Mof(c1, ty), Mj = Mof(c2, ty), Ri = Rof(c1, ty), Rj = Rof(c2, ty))]
n0 <- nrow(DY); DY <- DY[is.finite(Mi) & is.finite(Mj) & is.finite(Ri) & is.finite(Rj) & as.character(yr) %in% names(sc)]
say("dyad-years %d -> %d with capability shares and positions at t - 1", n0, nrow(DY))
DY[, `:=`(dM = (Mi - Mj) / S_M, dR = (Ri - Rj) / sc[as.character(yr)])]
DY[, `:=`(contig = contig_tm1, lcap = as.numeric(scale(lcapdist_raw)), tdem = dem_j, demx = dem_i * dem_j, ally = ally_tm1, tmaj = maj_j,
          majx = maj_i * maj_j, mid1 = mid_tm1, lprior = as.numeric(scale(log1p(n10))))]
ZC <- c("contig", "lcap", "tdem", "demx", "ally", "tmaj", "majx", "mid1", "lprior")
## initiator-level terms (state-year)
SY <- DY[, .(Mi = Mi[1], Ri = Ri[1], maj_i = maj_i[1], dem_i = dem_i[1], mid_any = as.integer(any(mid_tm1 == 1L))), by = .(c1, yr)]
SY[, `:=`(Rz = (Ri - mean(Ri)) / sd(Ri), lnsys = log(.N)), by = yr]
stopifnot(!anyNA(SY))
## every chosen dyad must survive the filters
mch <- merge(CH, DY[, .(c1, c2, yr, ok = 1L)], by = c("c1", "c2", "yr"), all.x = TRUE)
if (anyNA(mch$ok)) stop(sprintf("%d chosen dyads lost (no capability share or position at t - 1)", sum(is.na(mch$ok))))

## ---- 3. strata: each initiation decision, plus a sample of state-years that start no war -------------------------------------------------
init_sy <- unique(CH[, .(c1, yr)])
NONE <- SY[!init_sy, on = .(c1, yr)][, .(c1, yr)]; set.seed(SEED); NONE <- NONE[sort(sample.int(.N, round(RATE * .N)))]
say("state-years: %d in all, %d start at least one war, %d sampled of the rest (rate %.2f, weight %.1f)", nrow(SY), nrow(init_sy), nrow(NONE), RATE, 1 / RATE)
STR <- rbind(CH[, .(sid = paste0("e", ev_id), c1, yr, ch_c2 = c2, ch_type = type, wt = w, clus = as.character(disp))],
             NONE[, .(sid = paste0("n", c1, "_", yr), c1, yr, ch_c2 = NA_integer_, ch_type = NA_integer_, wt = 1 / RATE, clus = paste0("n", c1, "_", yr))])
build <- function(S) {
  X <- merge(S, DY[, c("c1", "c2", "yr", "dM", "dR", ZC), with = FALSE], by = c("c1", "yr"), allow.cartesian = TRUE)
  X <- rbind(X[, alt := 1L], copy(X)[, alt := 2L])          # 1 = attack alone, 2 = attack in a coalition
  N <- S[, .(sid, c1, yr, ch_c2, ch_type, wt, clus, c2 = 0L, dM = 0, dR = 0, alt = 0L)]; for (z in ZC) N[, (z) := 0]
  X <- rbind(X, N, use.names = TRUE)
  X[, chosen := as.integer((alt == 0L & is.na(ch_type)) | (alt >= 1L & !is.na(ch_type) & c2 == ch_c2 & alt == ch_type + 1L))]
  X }
X <- build(STR); stopifnot(all(X[, sum(chosen), by = sid]$V1 == 1L))
X <- merge(X, SY[, .(c1, yr, Mi, Rz, maj_i, dem_i, mid_any, lnsys)], by = c("c1", "yr"))
for (g in c("bil", "coal")) { a <- if (g == "bil") 1L else 2L; on <- as.numeric(X$alt == a)
  X[, paste0("k_", g) := on]
  for (v in c("Mi", "Rz", "maj_i", "dem_i", "mid_any", "lnsys")) X[, paste0(v, "_", g) := get(v) * on]
  X[, paste0("dM_", g) := dM * on][, paste0("dM2_", g) := dM^2 * on][, paste0("dR_", g) := dR * on][, paste0("dR2_", g) := dR^2 * on][, paste0("dMR_", g) := dM * dR * on] }
say("rows %s in %d strata (%d initiation, %d none)", format(nrow(X), big.mark = ","), uniqueN(X$sid), nrow(CH), nrow(NONE))

## ---- 4. fit ------------------------------------------------------------------------------------------------------------------------------
SURF <- as.vector(outer(c("dM", "dM2", "dR", "dR2", "dMR"), c("bil", "coal"), paste, sep = "_"))
INIT <- as.vector(outer(c("k", "Mi", "Rz", "maj_i", "dem_i", "mid_any", "lnsys"), c("bil", "coal"), paste, sep = "_"))
setorder(X, sid, alt, c2)
f <- as.formula(paste("Surv(rep(1, nrow(X)), chosen) ~", paste(c(SURF, ZC, INIT), collapse = " + "), "+ strata(sid)"))
w_ <- character(0)
m <- withCallingHandlers(coxph(f, data = X, weights = wt, method = "breslow", control = coxph.control(iter.max = 60)),
                         warning = function(e) { w_ <<- c(w_, conditionMessage(e)); invokeRestart("muffleWarning") })
if (length(w_)) say("fit warnings: %s", paste(unique(w_), collapse = " | "))
stopifnot(all(is.finite(coef(m))), m$iter < 60)
X[, `:=`(init = c1, disp = clus, c2c = c2)]
V <- s1_vc3w(m, X[, .(init, disp, c2 = c2c)])
b <- coef(m); se <- sqrt(diag(V))
fwrite(data.table(term = names(b), est = b, se = se), file.path(OUT, "s1_stayout_coef.csv"))
fwrite(as.data.table(V, keep.rownames = "term"), file.path(OUT, "s1_stayout_vcov.csv"))
## typical initiator for the level against staying out: medians over state-years (binary terms at 0)
TYP <- SY[, .(Mi = median(Mi), Rz = 0, maj_i = 0, dem_i = 0, mid_any = 0, lnsys = median(lnsys))]; fwrite(TYP, file.path(OUT, "s1_stayout_typical.csv"))
r <- s1_f45_p(s1_f45(b[SURF], V[SURF, SURF], dump$roles)); fwrite(r, file.path(OUT, "s1_stayout_f45.csv"))
say("coal-bil: M %.2f (%.2f) | R-1 %.2f | R+1 %.2f | diagonal %.2f (%.2f) | interaction %.2f (%.2f) | curvature p %.3g | surface p %.3g",
    r[alt == "coal-bil" & axis == "M", est], r[alt == "coal-bil" & axis == "M", se], r[alt == "coal-bil" & axis == "R" & gap == -1, est], r[alt == "coal-bil" & axis == "R" & gap == 1, est],
    r[alt == "coal-bil" & axis == "MR", est], r[alt == "coal-bil" & axis == "MR", se], r[alt == "coal-bil" & axis == "int", est], r[alt == "coal-bil" & axis == "int", se],
    r[alt == "coal-bil" & axis == "W_curv", p], r[alt == "coal-bil" & axis == "W_surf", p])

## ---- 5. bootstrap over initiator states (--B > 0) --------------------------------------------------------------------------------------
if (NB > 0L) {
  st <- sort(unique(X$c1)); set.seed(BSEED)
  CNT <- cbind(rep(1L, length(st)), vapply(seq_len(NB), function(i) tabulate(match(sample(st, length(st), replace = TRUE), st), length(st)), integer(length(st))))
  dimnames(CNT) <- list(as.character(st), as.character(0:NB))
  ix <- match(X$c1, st); wt0 <- X$wt
  fb <- as.formula(paste("Surv(tt, chosen) ~", paste(c(SURF, ZC, INIT), collapse = " + "), "+ strata(sid)"))
  one <- function(j) tryCatch({
    k <- CNT[ix, j]; keep <- k > 0L
    Xb <- X[keep]; Xb[, `:=`(wtb = wt0[keep] * k[keep], tt = 1)]
    fl <- fb; environment(fl) <- environment()   # s1_vc3w re-evaluates the model frame in the formula's environment
    mb <- suppressWarnings(coxph(fl, data = Xb, weights = wtb, method = "breslow", init = b, control = coxph.control(iter.max = 60)))
    if (!all(is.finite(coef(mb))) || mb$iter >= 60) stop("no convergence")
    bb <- coef(mb); Vb <- s1_vc3w(mb, Xb[, .(init = c1, disp = clus, c2 = c2)])   # the draw's own clustered V, for its Wald rows
    s1_f45(bb[SURF], Vb[SURF, SURF], dump$roles)[, `:=`(draw = j - 1L, status = "OK")][] },
    error = function(e) data.table(draw = j - 1L, status = paste("FAILED:", conditionMessage(e))))
  t0 <- proc.time()[[3]]
  DR <- rbindlist(parallel::mclapply(seq_len(NB + 1L), one, mc.cores = CORES, mc.preschedule = FALSE), fill = TRUE)
  d0 <- DR[draw == 0L & status == "OK"]; if (!nrow(d0)) stop("bootstrap draw 0 (unit counts) failed: ", paste(unique(DR[draw == 0L, status]), collapse = " / "))
  pt <- r[!axis %in% c("W_curv", "W_surf"), .(alt, axis, gap, est)]
  chk <- merge(pt, d0[!axis %in% c("W_curv", "W_surf"), .(alt, axis, gap, e0 = est)], by = c("alt", "axis", "gap"))
  stopifnot(nrow(chk) == nrow(pt), max(abs(chk$est - chk$e0)) < 1e-6)
  fwrite(DR, file.path(OUT, "s1_stayout_boot_draws.csv"))
  ok <- DR[draw > 0L & status == "OK"]; nok <- uniqueN(ok$draw)
  BS <- merge(r[, .(alt, axis, gap, point = est, p_analytic = p)],
              ok[, .(n_draws = .N, lo = quantile(est, 0.025), hi = quantile(est, 0.975),
                     share_point_sign = if (axis[1] %in% c("W_curv", "W_surf")) mean(pchisq(est, se, lower.tail = FALSE) < 0.05) else NA_real_), by = .(alt, axis, gap)],
              by = c("alt", "axis", "gap"))
  sg <- merge(ok[!axis %in% c("W_curv", "W_surf"), .(alt, axis, gap, est)], r[, .(alt, axis, gap, pe = est)], by = c("alt", "axis", "gap"))[, .(s = mean(sign(est) == sign(pe))), by = .(alt, axis, gap)]
  BS[sg, share_point_sign := i.s, on = .(alt, axis, gap)]; BS[, `:=`(draws_ok = nok, draws_failed = NB - nok)]
  fwrite(BS, file.path(OUT, "s1_stayout_boot.csv"))
  say("bootstrap: %d of %d draws OK (%.1f min, %d cores; draw 0 equals the point fit); coal-bil diagonal [%.2f, %.2f], interaction [%.2f, %.2f], M [%.2f, %.2f]",
      nok, NB, (proc.time()[[3]] - t0) / 60, CORES, BS[alt == "coal-bil" & axis == "MR", lo], BS[alt == "coal-bil" & axis == "MR", hi],
      BS[alt == "coal-bil" & axis == "int", lo], BS[alt == "coal-bil" & axis == "int", hi], BS[alt == "coal-bil" & axis == "M", lo], BS[alt == "coal-bil" & axis == "M", hi])
}
say("S1_STAYOUT_DONE %s", OUT)
