## R/s1_stayout.R -- stage 1 with STAYING OUT as the reference (PI 2026-12-23; audit fixes PI 2026-12-24, Fable audit F03-F08, F10-F14).
## Every decision chooses among: no attack (reference, utility 0) | attack target j alone (bil) | attack target j in a coalition (coal).
##   U(g, j) = k_g + initiator terms_g (M_i, R_i z-scored by year, major, democracy, any MID at t-1, log system size)
##             + surface_g(dM, dM^2, dR, dR^2, dM*dR) + nine dyadic controls (shared by the two types; --controls=none drops them)
## Stage 2 (PI 2026-12-24): the staying-out model shares stage 2 with the between-target model (its target effects theta); a target-FE
##   staying-out fit did not converge. Frames: lead1n (main) and leadseq (sequential entry weight, tie rule each only).
## Strata. Each war decision of the main frame (--dump = lead1n) is a stratum; its targets are EXACTLY the main frame's choice set for that
##   decision (system member at t, already-fighting targets cut; audit F08). The unit is the decision, not the state-year: a state that starts
##   two wars in a year has two strata (audit F10). State-years that start no war are sampled at --none_rate (seed --seed) and weighted
##   1 / rate (WESML); their targets are system members at t not in a MID continuing from t - 1 (sys_i_t, sys_j_t, mid_cont of R/s1_dyads.R).
## The no-war pool is built BEFORE any decision option (audit F06): every state-year with a decision in the 1/n frame, and (--exclude_dump) every
##   state-year with an onset event in the per-event dump (window-promoted co-originators, audit F11), is out of the pool. So the sample is the
##   same under every tie rule, weight and dropped dispute.
## Decision options (shared with the sweep, R/lib/s2_cell.R s1_tie_rule / s1_options): --tie (not avg: no single state), --costart_weight
##   (1n = the frame's weights; unit = every decision weight 1, audit F04), --drop_disp (comma-separated dispute ids), --controls (full | none).
##   Under 1n the type constants k_g are not interpretable as levels against staying out (audit F07); the coefficient file flags them.
## Gaps exactly as stage 1: dM = (M_i - M_j) / S_M (S_M recovered from the dump), dR = (R_i - R_j) / gap scale of year t, positions at t - 1.
## SEs: three-way clustered (initiator, dispute or no-war stratum, target), as s1_vc3w (main); dispute-clustered (s1_vc1w; audit F02); and
##   dispute + target two-way (s1_vc_dt, PI 2026-12-24). All three are written for every coefficient, contrast and Wald test (f45 file: se / p
##   three-way, se_disp / p_disp dispute, se_dt / p_dt dispute + target).
## Validity: the fit is refused on any convergence / infinite / singular warning, the sweep's rule (s1_fit_nofe; audit F13).
## Bootstrap (--B > 0; PI 2026-12-24, audit F03): war strata resample by DISPUTE (co-starters move together), no-war strata by STATE; a unit
##   drawn k times has its strata weighted k (equal to duplicating them, weights being constant within a stratum). The no-war sample and the gap
##   scales stay those of the point fit. Count vectors are drawn up front (seed --boot_seed), so results do not depend on --cores. Draw 0 uses
##   unit counts and must equal the point fit. Each draw's Wald rows use that draw's dispute-clustered V. Draws refused by the validity rule are
##   FAILED and counted. Writes s1_stayout_boot_draws.csv and s1_stayout_boot.csv (percentile 95% intervals; share_point_sign for contrasts;
##   share_wald_p05 for Wald rows).
## Usage: Rscript R/s1_stayout.R --dump=<lead1n dump> --positions=<positions rds> --spec=<measure> --build=<stage-2 build (capability shares)>
##          --dyads=<DY.rds> --out=<folder> [--exclude_dump=<per-event onset dump>] [--none_rate=0.25] [--seed=123] [--tie=each] [--tie_seed=123]
##          [--costart_weight=1n|unit] [--drop_disp=31] [--controls=full|none] [--export=<rds> [--export_k=20]] [--B=0] [--boot_seed=123] [--cores=1]
suppressPackageStartupMessages({ library(data.table); library(survival) })
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); RD <- dirname(normalizePath(this_file))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R", "s2_pairwise.R")) source(file.path(RD, "lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
known <- c("dump", "positions", "spec", "build", "dyads", "out", "exclude_dump", "export", "export_k", "none_rate", "seed", "tie", "tie_seed", "costart_weight", "drop_disp", "controls", "gaps", "rivalry", "B", "boot_seed", "cores", "infl")
fl <- sub("^--([A-Za-z0-9_]+)=.*$", "\\1", args); if (any(!fl %in% known) || anyDuplicated(fl)) stop("unknown or duplicated option: ", paste(fl, collapse = " "))
DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); BUILD <- opt("build"); DYF <- opt("dyads"); OUT <- opt("out"); EXF <- opt("exclude_dump"); EXPF <- opt("export"); EXK <- as.integer(opt("export_k", "20"))
RATE <- as.numeric(opt("none_rate", "0.25")); SEED <- as.integer(opt("seed", "123"))
TIE <- opt("tie", "each"); TIE_SEED <- as.integer(opt("tie_seed", "123"))
CSW <- opt("costart_weight", "1n"); DROPX <- if (is.null(opt("drop_disp"))) character(0) else strsplit(opt("drop_disp"), ",")[[1]]; CTRL <- opt("controls", "full")
RIV <- opt("rivalry", "1")   # PI 2026-12-24: strategic rivalry among the dyadic controls (R/lib/s2_cell.R add_rival_tm1)
GAPS <- opt("gaps", "raw")   # PI 2026-12-24: capped = dM, dR capped at their 1st / 99th percentiles over the design rows (war and sampled no-war), before squares and products
NB <- as.integer(opt("B", "0")); BSEED <- as.integer(opt("boot_seed", "123")); CORES <- as.integer(opt("cores", "1"))
stopifnot(!is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(BUILD), !is.null(DYF), !is.null(OUT), RATE > 0, RATE <= 1,
          TIE %in% setdiff(TIE_RULES, "avg"), CSW %in% c("1n", "unit"), CTRL %in% c("full", "none"), GAPS %in% c("raw", "capped"), RIV %in% c("0", "1"), NB >= 0L, CORES >= 1L, is.null(EXF) || file.exists(EXF))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
say <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); cat(s, "\n"); cat(s, "\n", file = file.path(OUT, "s1_stayout.log"), append = TRUE) }
OPTS <- data.table(tie = if (TIE == "rand") paste0("rand", TIE_SEED) else TIE, costart_weight = CSW, drop_disp = if (length(DROPX)) paste(DROPX, collapse = ",") else "none",
                   controls = CTRL, gaps = GAPS, rivalry = RIV, none_rate = RATE, seed = SEED, exclude_dump = !is.null(EXF))
say("options: %s", paste(names(OPTS), unlist(OPTS), sep = "=", collapse = " | "))

## ---- 1. inputs and decisions ---------------------------------------------------------------------------------------------------------
dump <- readRDS(DUMPF); stopifnot(dump$variant %in% c("lead1n", "lead1", "leadseq"), identical(dump$roles, c("bil", "coal")), TIE == "each" || dump$variant == "lead1n")
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
B <- s2_base(BUILD); PV <- as.data.table(B$SI$PV)[, .(ccode, year, M)]
DY <- as.data.table(readRDS(DYF)$DY); stopifnot(all(DY$ty == DY$yr - 1L), !anyDuplicated(DY[, .(c1, c2, yr)]), all(c("sys_i_t", "sys_j_t", "mid_cont") %in% names(DY)))
DE <- s1_prepare(dump, key, R)                                     # the 1/n frame: every co-starter its own decision
war_sy <- unique(DE[chosen == 1L, .(c1, yr)])                      # out of the no-war pool under every option
ex_sy <- if (is.null(EXF)) war_sy[0] else unique(as.data.table(readRDS(EXF)$D)[chosen == 1L, .(c1, yr)])
D0 <- s1_options(s1_tie_rule(DE, TIE, key, R, PV, dump$roles, TIE_SEED), CSW, DROPX)
pk <- paste(PV$ccode, PV$year); kk <- paste(key$ccode, key$year)
Mof <- function(c, y) PV$M[match(paste(c, y), pk)]; Rof <- function(c, y) R[match(paste(c, y), kk)]
sMv <- D0[abs(dM) > 0.05, (Mof(c1, yr - 1L) - Mof(c2, yr - 1L)) / dM]; S_M <- median(sMv); stopifnot(max(abs(sMv - S_M)) < 1e-6)
sc <- tapply(R, key$year, s2_gap_scale)
CH <- unique(D0[chosen == 1L, .(ev_id, c1, c2, yr, type, w, disp)]); stopifnot(!anyDuplicated(CH$ev_id))
CS <- unique(D0[, .(ev_id, c2)])                                   # the main frame's choice set of each decision
say("main frame %s: %d decisions (%d coalition, %d disputes); weights: %s; S_M %.4f", basename(DUMPF), nrow(CH), CH[type == 1L, .N], uniqueN(CH$disp),
    paste(names(table(round(CH$w, 3))), table(round(CH$w, 3)), sep = " x", collapse = ", "), S_M)

## ---- 2. dyad-year rows with gaps and controls ----------------------------------------------------------------------------------------
DY[, `:=`(Mi = Mof(c1, ty), Mj = Mof(c2, ty), Ri = Rof(c1, ty), Rj = Rof(c2, ty))]
n0 <- nrow(DY); DY <- DY[is.finite(Mi) & is.finite(Mj) & is.finite(Ri) & is.finite(Rj) & as.character(yr) %in% names(sc)]
say("dyad-years %d -> %d with capability shares and positions at t - 1", n0, nrow(DY))
DY[, `:=`(dM = (Mi - Mj) / S_M, dR = (Ri - Rj) / sc[as.character(yr)])]
DY[, `:=`(contig = contig_tm1, lcap = as.numeric(scale(lcapdist_raw)), tdem = dem_j, demx = dem_i * dem_j, ally = ally_tm1, tmaj = maj_j,
          majx = maj_i * maj_j, mid1 = mid_tm1, lprior = as.numeric(scale(log1p(n10))))]
ZC <- c("contig", "lcap", "tdem", "demx", "ally", "tmaj", "majx", "mid1", "lprior")
## PI 2026-12-24: strategic rivalry with the target at t - 1 (rival_tm1) as one shared dyadic control, as in the between-target model; dropped with --controls=none or --rivalry=0
RVC <- character(0); RVM <- character(0); if (RIV == "1" && CTRL == "full") { DY <- add_rival_tm1(DY, ty = "ty"); RVC <- "rival_tm1"; ZC <- c(ZC, "rival_tm1") }   # PI 2026-12-24: rivalry as one shared control (not by mode or type)
ZF <- if (CTRL == "full") ZC else character(0)
SY <- DY[, .(Mi = Mi[1], Ri = Ri[1], maj_i = maj_i[1], dem_i = dem_i[1], mid_any = as.integer(any(mid_tm1 == 1L)), sys_t = sys_i_t[1]), by = .(c1, yr)]
SY[, `:=`(Rz = (Ri - mean(Ri)) / sd(Ri), lnsys = log(.N)), by = yr]
stopifnot(!anyNA(SY))
## war strata: the main frame's choice set, every row must be in the dyad file
WX <- merge(CH[, .(ev_id, c1, yr)], CS, by = "ev_id")
miss <- WX[!DY, on = .(c1, c2, yr)]; if (nrow(miss)) stop(sprintf("%d war-decision alternatives (%d decisions) have no dyad-year row", nrow(miss), uniqueN(miss$ev_id)))
say("war strata: %d alternatives over %d decisions (main frame's choice sets)", nrow(WX), nrow(CH))

## ---- 3. no-war sample (independent of every decision option) ----------------------------------------------------------------------------
pool <- SY[sys_t == 1L][!war_sy, on = .(c1, yr)]; n_pool0 <- nrow(pool); pool <- pool[!ex_sy, on = .(c1, yr)]
pool <- pool[order(c1, yr), .(c1, yr)]; set.seed(SEED); NONE <- pool[sort(sample.int(.N, round(RATE * .N)))]
say("no-war pool: %d state-years in the system at t without a decision; %d more removed as onset-dump state-years (window-promoted co-originators); %d sampled (rate %.2f, weight %.1f)",
    n_pool0, n_pool0 - nrow(pool), nrow(NONE), RATE, 1 / RATE)
DYN <- DY[sys_i_t == 1L & sys_j_t == 1L & mid_cont == 0L]

## ---- 4. design --------------------------------------------------------------------------------------------------------------------------
cols <- c("c1", "c2", "yr", "dM", "dR", ZC, setdiff(RVC, ZC))
XW <- merge(merge(CH[, .(sid = paste0("e", ev_id), ev_id, c1, yr, ch_c2 = c2, ch_type = type, wt = w, clus = as.character(disp), bunit = paste0("d", disp))], CS, by = "ev_id"),
            DY[, ..cols], by = c("c1", "c2", "yr"))[, ev_id := NULL]
XN <- merge(NONE[, .(sid = paste0("n", c1, "_", yr), c1, yr, ch_c2 = NA_integer_, ch_type = NA_integer_, wt = 1 / RATE, clus = paste0("n", c1, "_", yr), bunit = paste0("s", c1))],
            DYN[, ..cols], by = c("c1", "yr"), allow.cartesian = TRUE)
X <- rbind(XW, XN, use.names = TRUE)
if (GAPS == "capped") { qM <- quantile(X$dM, GAP_CAP_P, names = FALSE); qR <- quantile(X$dR, GAP_CAP_P, names = FALSE)
  say("gaps capped at the 1st / 99th percentiles of the design rows: dM [%.3f, %.3f] (%d rows), dR [%.3f, %.3f] (%d rows)", qM[1], qM[2], X[dM < qM[1] | dM > qM[2], .N], qR[1], qR[2], X[dR < qR[1] | dR > qR[2], .N])
  X[, `:=`(dM = cap_vec(dM, qM), dR = cap_vec(dR, qR))] }
X <- rbind(copy(X)[, alt := 1L], copy(X)[, alt := 2L])          # 1 = attack alone, 2 = attack in a coalition
S0 <- unique(X[, .(sid, c1, yr, ch_c2, ch_type, wt, clus, bunit)])[, `:=`(c2 = 0L, dM = 0, dR = 0, alt = 0L)]; for (z in unique(c(ZC, RVC))) S0[, (z) := 0]
X <- rbind(X, S0, use.names = TRUE)
X[, chosen := as.integer((alt == 0L & is.na(ch_type)) | (alt >= 1L & !is.na(ch_type) & c2 == ch_c2 & alt == ch_type + 1L))]
stopifnot(all(X[, sum(chosen), by = sid]$V1 == 1L), X[, uniqueN(wt), by = sid][, all(V1 == 1L)])
X <- merge(X, SY[, .(c1, yr, Mi, Rz, maj_i, dem_i, mid_any, lnsys)], by = c("c1", "yr"))
for (g in c("bil", "coal")) { a <- if (g == "bil") 1L else 2L; on <- as.numeric(X$alt == a)
  X[, paste0("k_", g) := on]
  for (v in c("Mi", "Rz", "maj_i", "dem_i", "mid_any", "lnsys")) X[, paste0(v, "_", g) := get(v) * on]
  for (v in RVM) X[, paste0(sub("^rival_", "riv", v), "_", g) := get(v) * on]
  X[, paste0("dM_", g) := dM * on][, paste0("dM2_", g) := dM^2 * on][, paste0("dR_", g) := dR * on][, paste0("dR2_", g) := dR^2 * on][, paste0("dMR_", g) := dM * dR * on] }
setorder(X, sid, alt, c2); X[, tt := 1]
say("rows %s in %d strata (%d war decisions, %d no-war)", format(nrow(X), big.mark = ","), uniqueN(X$sid), nrow(CH), nrow(NONE))

## ---- 5. fit (refused on the sweep's validity rule) ---------------------------------------------------------------------------------------
SURF <- as.vector(outer(c("dM", "dM2", "dR", "dR2", "dMR"), c("bil", "coal"), paste, sep = "_"))
INIT <- as.vector(outer(c("k", "Mi", "Rz", "maj_i", "dem_i", "mid_any", "lnsys", if (length(RVM)) sub("^rival_", "riv", RVM)), c("bil", "coal"), paste, sep = "_"))
f <- as.formula(paste("Surv(tt, chosen) ~", paste(c(SURF, ZF, INIT), collapse = " + "), "+ strata(sid)"))
## ---- 4b. export for the joint Bayesian model (--export; PI 2026-12-24, plan "Joint Bayesian ladder") ----------------------------------------
## Alternative sampling within each stratum and attack type: EXACTLY K target rows per type (K = --export_k, default 20; all rows when fewer),
## the chosen target counted among them when it is of that type; the stay-out row always kept. The set size then never depends on which
## alternative was chosen, so McFadden's positive-conditioning property holds, and the correction is log(J_g / K_g) on every target row of
## type g (J_g = the stratum's candidate targets, K_g = rows kept), 0 on the stay-out row. Seed --seed. The full-design fit below is unchanged.
if (!is.null(EXPF)) {
  set.seed(SEED); XE <- copy(X)
  XE[alt > 0L, `:=`(Jg = .N, kg = min(EXK, .N)), by = .(sid, alt)]
  XE[alt > 0L, keep := { k <- logical(.N); ch <- which(chosen == 1L); oth <- which(chosen == 0L); need <- kg[1] - length(ch)
    k[ch] <- TRUE; if (need > 0L) k[oth[if (length(oth) <= need) seq_along(oth) else sort(sample.int(length(oth), need))]] <- TRUE; k }, by = .(sid, alt)]
  XE[alt == 0L, `:=`(keep = TRUE, Jg = 1L, kg = 1L)]
  XE <- XE[keep == TRUE][, samp_off := log(Jg / kg)][, keep := NULL]
  stopifnot(XE[, sum(chosen), by = sid][, all(V1 == 1L)], XE[alt > 0L, .N, by = .(sid, alt)][, all(N == pmin(EXK, N))],
            XE[alt > 0L & chosen == 1L, all(kg >= 1L)], all(is.finite(XE$samp_off)))
  ## check: the sampled design with the correction recovers the full-design fit of the surface terms (to sampling noise)
  fE <- as.formula(paste("Surv(tt, chosen) ~", paste(c(SURF, ZF, INIT), collapse = " + "), "+ offset(samp_off) + strata(sid)"))
  mE <- coxph(fE, data = XE, weights = wt, method = "breslow", control = coxph.control(iter.max = 300))
  saveRDS(list(X = XE[, c("sid", "c1", "c2", "yr", "alt", "chosen", "wt", "clus", "samp_off", SURF, ZF, INIT), with = FALSE], SURF = SURF, ZC = ZF, INIT = INIT,
               K = EXK, opts = OPTS, b_sampled = coef(mE), spec = SPEC, dump = basename(DUMPF)), EXPF)
  say("export: %d of %d rows kept (%d per type and stratum), %s; sampled-design fit, coal-bil diagonal %.2f (full design below)", nrow(XE), nrow(X), EXK, EXPF,
      s1_f45(coef(mE)[SURF], NULL, dump$roles)[alt == "coal-bil" & axis == "MR", est])
}

fit <- function(dat, wv, init = NULL, fo = f) { w_ <- character(0); fl <- fo; environment(fl) <- environment()
  m <- withCallingHandlers(if (is.null(init)) coxph(fl, data = dat, weights = wv, method = "breslow", control = coxph.control(iter.max = 300))
                           else coxph(fl, data = dat, weights = wv, method = "breslow", init = init, control = coxph.control(iter.max = 300)),
                           warning = function(e) { w_ <<- c(w_, conditionMessage(e)); invokeRestart("muffleWarning") })
  bad <- c(if (any(grepl("converge|infinite|singular", w_, ignore.case = TRUE))) paste(unique(sub(" variable.*$", "", w_)), collapse = " | "),
           if (!all(is.finite(coef(m)))) "non-finite coefficients", if (m$iter >= 300L) "iteration limit")
  if (length(bad)) stop("staying-out fit invalid: ", paste(bad, collapse = "; "))
  m }
vcs <- function(m, dat) list(V3 = s1_vc3w(m, dat[, .(init = c1, disp = clus, c2 = c2)]), VD = s1_vc1w(m, dat$clus), VT = s1_vc_dt(m, dat$clus, dat$c2))
m <- fit(X, X$wt); vv <- vcs(m, X); b <- coef(m)
k_note <- if (CSW == "1n") "type constant under 1/n weights: not a level against staying out" else ""
fwrite(cbind(data.table(term = names(b), est = b, se = sqrt(pmax(diag(vv$V3), 0)), se_disp = sqrt(pmax(diag(vv$VD), 0)), se_dt = sqrt(pmax(diag(vv$VT), 0)),
                        note = fifelse(grepl("^k_", names(b)), k_note, "")), OPTS), file.path(OUT, "s1_stayout_coef.csv"))
fwrite(as.data.table(vv$V3, keep.rownames = "term"), file.path(OUT, "s1_stayout_vcov.csv"))
fwrite(as.data.table(vv$VD, keep.rownames = "term"), file.path(OUT, "s1_stayout_vcov_disp.csv"))
if (opt("infl", "0") == "1") { iu <- fifelse(grepl("^n", X$clus), paste0("s", X$c1), X$clus)   # GPT G-055: no-war state-years clustered by state (as the bootstrap units)
  saveRDS(list(I = s1_infl(m, iu), b = b, V3 = vv$V3, VU = s1_vc1w(m, iu)), file.path(OUT, "s1_stayout_influence.rds")) }   # PI 2026-12-24 (paper roles plan): influence by dispute / no-war stratum, for cross-stage tests
TYP <- SY[, .(Mi = median(Mi), Rz = 0, maj_i = 0, dem_i = 0, mid_any = 0, lnsys = median(lnsys))]; fwrite(TYP, file.path(OUT, "s1_stayout_typical.csv"))
f45 <- function(bb, V3, VD, VT) { r3 <- s1_f45_p(s1_f45(bb[SURF], V3[SURF, SURF], dump$roles)); rd <- s1_f45_p(s1_f45(bb[SURF], VD[SURF, SURF], dump$roles))
  rt <- s1_f45_p(s1_f45(bb[SURF], VT[SURF, SURF], dump$roles))
  r3[, rk := paste(alt, axis, gap)]; rd[, rk := paste(alt, axis, gap)]; rt[, rk := paste(alt, axis, gap)]; stopifnot(identical(r3$rk, rd$rk), identical(r3$rk, rt$rk))
  r3[, `:=`(se_disp = rd$se, p_disp = rd$p, est_disp = rd$est, se_dt = rt$se, p_dt = rt$p, est_dt = rt$est)][, rk := NULL][] }
r <- f45(b, vv$V3, vv$VD, vv$VT); r[axis %in% c("W_curv", "W_surf"), `:=`(wald_disp = est_disp, wald_dt = est_dt)][, c("est_disp", "est_dt") := NULL]
fwrite(cbind(r, OPTS), file.path(OUT, "s1_stayout_f45.csv"))
g1 <- function(ax, gp = NA) r[alt == "coal-bil" & axis == ax & (is.na(gp) | gap == gp)]
say("coal-bil: M %.2f (%.2f; disp %.2f) | R+1 %.2f (%.2f; disp %.2f) | diagonal %.2f (%.2f; disp %.2f) | interaction %.2f (%.2f; disp %.2f) | curvature p %.3g (disp %.3g) | surface p %.3g (disp %.3g)",
    g1("M", -1)$est, g1("M", -1)$se, g1("M", -1)$se_disp, g1("R", 1)$est, g1("R", 1)$se, g1("R", 1)$se_disp, g1("MR", 1)$est, g1("MR", 1)$se, g1("MR", 1)$se_disp,
    g1("int")$est, g1("int")$se, g1("int")$se_disp, g1("W_curv")$p, g1("W_curv")$p_disp, g1("W_surf")$p, g1("W_surf")$p_disp)

## ---- 6. bootstrap: war strata by dispute, no-war strata by state (--B > 0) -------------------------------------------------------------------
if (NB > 0L) {
  units <- unique(X[, .(bunit, kind = substr(bunit, 1, 1))]); ud <- sort(units[kind == "d", bunit]); us <- sort(units[kind == "s", bunit]); set.seed(BSEED)
  drawn <- function(u) tabulate(match(sample(u, length(u), replace = TRUE), u), length(u))
  CNT <- cbind(rep(1L, length(ud) + length(us)), vapply(seq_len(NB), function(i) c(drawn(ud), drawn(us)), integer(length(ud) + length(us))))
  dimnames(CNT) <- list(c(ud, us), as.character(0:NB))
  ix <- match(X$bunit, rownames(CNT)); stopifnot(!anyNA(ix)); wt0 <- X$wt
  one <- function(j) tryCatch({
    k <- CNT[ix, j]; keep <- k > 0L; Xb <- X[keep]; wb <- wt0[keep] * k[keep]
    mb <- fit(Xb, wb, init = b); vb <- vcs(mb, Xb)
    s1_f45(coef(mb)[SURF], vb$VD[SURF, SURF], dump$roles)[, `:=`(draw = j - 1L, status = "OK")][] },
    error = function(e) data.table(draw = j - 1L, status = paste("FAILED:", conditionMessage(e))))
  t0 <- proc.time()[[3]]
  DR <- rbindlist(parallel::mclapply(seq_len(NB + 1L), one, mc.cores = CORES, mc.preschedule = FALSE), fill = TRUE)
  d0 <- DR[draw == 0L & status == "OK"]; if (!nrow(d0)) stop("bootstrap draw 0 (unit counts) failed: ", paste(unique(DR[draw == 0L, status]), collapse = " / "))
  chk <- merge(r[!axis %in% c("W_curv", "W_surf"), .(alt, axis, gap, est)], d0[!axis %in% c("W_curv", "W_surf"), .(alt, axis, gap, e0 = est)], by = c("alt", "axis", "gap"))
  stopifnot(nrow(chk) == nrow(r[!axis %in% c("W_curv", "W_surf")]), max(abs(chk$est - chk$e0)) < 1e-6)
  fwrite(cbind(DR, OPTS), file.path(OUT, "s1_stayout_boot_draws.csv"))
  ok <- DR[draw > 0L & status == "OK"]; nok <- uniqueN(ok$draw)
  BS <- merge(r[, .(alt, axis, gap, point = est, p_analytic = p, p_analytic_disp = p_disp)],
              ok[, .(n_draws = .N, lo = quantile(est, 0.025), hi = quantile(est, 0.975),
                     share_wald_p05 = if (axis[1] %in% c("W_curv", "W_surf")) mean(pchisq(est, se, lower.tail = FALSE) < 0.05) else NA_real_), by = .(alt, axis, gap)],
              by = c("alt", "axis", "gap"))
  sg <- merge(ok[!axis %in% c("W_curv", "W_surf"), .(alt, axis, gap, est)], r[, .(alt, axis, gap, pe = est)], by = c("alt", "axis", "gap"))[, .(s = mean(sign(est) == sign(pe))), by = .(alt, axis, gap)]
  BS[, share_point_sign := NA_real_]; BS[sg, share_point_sign := i.s, on = .(alt, axis, gap)]; BS[, `:=`(draws_ok = nok, draws_failed = NB - nok)]
  fwrite(cbind(BS, OPTS), file.path(OUT, "s1_stayout_boot.csv"))
  say("bootstrap (disputes x states): %d of %d draws OK (%.1f min, %d cores; draw 0 equals the point fit); coal-bil diagonal [%.2f, %.2f], interaction [%.2f, %.2f], M [%.2f, %.2f]",
      nok, NB, (proc.time()[[3]] - t0) / 60, CORES, BS[alt == "coal-bil" & axis == "MR", lo], BS[alt == "coal-bil" & axis == "MR", hi],
      BS[alt == "coal-bil" & axis == "int", lo], BS[alt == "coal-bil" & axis == "int", hi], BS[alt == "coal-bil" & axis == "M", lo], BS[alt == "coal-bil" & axis == "M", hi])
}
say("S1_STAYOUT_DONE %s", OUT)
