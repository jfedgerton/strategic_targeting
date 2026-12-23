## R/lib/s2_cf.R -- counterfactual onset design and the two-way anticipation loop (PI 2026-12-23).
## For a hypothetical dispute with side A = {i} (the initiator) and side B = {j} (a candidate target) starting in the real dispute's onset
## month, every monthly stage-2 term of a potential joiner k at month 0, built exactly as R/s2_01_build_riskset.R and R/s2_monthly_main.R
## build them (t - 1 = onset year - 1; strict side aggregation; COW MID histories; polity2 >= 6; majors at Dec t - 1; s2_tiers relevance rule).
## Checked against the build: on output_test5 w1 fmid, the 525 disputes with one state on each side at month 0, all 38 terms on 59,770 rows
## agree exactly (scripts/cf_check.R; max |diff| 1.8e-15).
## cf_inputs(B, key, R, E, LAY): lookups (LAY = the run's layers_dy.rds). cf_build(P, K, I, W): P one row per hypothetical dispute
## (id, dref = real dispnum excluded from MID histories, i, j, onset_year, onset_lo); K joiners per id (id, ccode).
## cf_grid(D, DT, I, W, vars): every candidate target of every stage-1 decision x every system member at t - 1 (rows with a missing term dropped).
## cf_anticip(f2, G, CS, theta): onset joining probabilities under a stage-2 fit; LA = log(1 + sum_k (pA + pO) cs_k / cs_i),
## LB = log(1 + sum_k pB cs_k / cs_j) per (ev_id, candidate); bbar of a candidate = its theta (0 when it is not a repeat target).
suppressPackageStartupMessages(library(peacesciencer))
cf_inputs <- function(B, key, R, E, LAY) {
  L <- as.data.table(LAY); stopifnot(all(c("ccode1", "ccode2", "year", "conttype", "capdist", "ally", "def", "off") %in% names(L)))
  DYk <- rbind(L[, .(k = ccode1, j = ccode2, year, conttype, capdist, ally, defoff = as.integer(def > 0 | off > 0))],
               L[, .(k = ccode2, j = ccode1, year, conttype, capdist, ally, defoff = as.integer(def > 0 | off > 0))])
  DYk <- unique(DYk, by = c("k", "j", "year")); setkey(DYk, k, j, year)
  DEMY <- unique(as.data.table(ccode_democracy)[, .(ccode, year, dem = as.integer(!is.na(polity2) & polity2 >= 6))], by = c("ccode", "year"))
  MJ <- as.data.table(cow_majors)[, .(ccode, st_mk = s2_mk(styear, stmonth), end_mk = s2_mk(endyear, endmonth))]
  CDY <- as.data.table(cow_mid_ddydisps); CD <- as.data.table(cow_mid_disps)
  MIDY <- unique(CDY[, .(pdisp = dispnum, k = ccode1, j = ccode2, year)])
  PM <- unique(merge(CDY[, .(pdisp = dispnum, k = ccode1, j = ccode2)], CD[, .(pdisp = dispnum, styear)], by = "pdisp"))
  KL <- data.table(ccode = key$ccode, year = key$year, R = R)
  PV <- merge(as.data.table(B$SI$PV)[, .(ccode, year, M)], KL, by = c("ccode", "year"), all = TRUE); setkey(PV, ccode, year)
  sR <- vapply(split(R, key$year), function(v) if (sd(v) >= 1e-8) s2_gap_scale(v) else NA_real_, 0); sR <- sR[is.finite(sR)]
  EE <- as.data.table(E); EE <- rbind(EE[, .(k = a, j = b, year, w)], EE[, .(k = b, j = a, year, w)]); setkey(EE, k, j, year)
  list(DYk = DYk, DEMY = DEMY, MJ = MJ, MIDY = MIDY, PM = PM, PV = PV, sR = sR, sM = B$SI$sM, EE = EE, cover = B$cover) }

cf_build <- function(P, K, I, W) {
  P <- as.data.table(P)[, `:=`(ty = onset_year - 1L, t = onset_year, dec_mk = s2_mk(onset_year - 1L, 12L))]
  X <- merge(as.data.table(K), P, by = "id")[ccode != i & ccode != j]
  dy <- function(o, yr) { r <- I$DYk[.(X$ccode, X[[o]], X[[yr]]), on = .(k, j, year)]; stopifnot(nrow(r) == nrow(X)); r }
  dA <- dy("i", "ty"); dB <- dy("j", "ty"); cA0 <- dy("i", "onset_year")$conttype; cB0 <- dy("j", "onset_year")$conttype
  dem_of <- function(cc, yy) { r <- I$DEMY[.(cc, yy), on = .(ccode, year), dem]; r[is.na(r)] <- 0L; r }
  maj_of <- function(cc, mk) { h <- I$MJ[data.table(ccode = cc, mk = mk, r = seq_along(cc)), on = .(ccode, st_mk <= mk, end_mk >= mk), nomatch = 0L, unique(r)]
    v <- rep(0L, length(cc)); v[h] <- 1L; v }
  mid_of <- function(o) { q <- data.table(r = seq_len(nrow(X)), k = X$ccode, j = X[[o]], year = X$ty, dref = X$dref)
    h <- I$MIDY[q, on = .(k, j, year), nomatch = 0L][pdisp != dref, unique(r)]; v <- rep(0L, nrow(X)); v[h] <- 1L; v }
  prior_of <- function(o) { q <- data.table(r = seq_len(nrow(X)), k = X$ccode, j = X[[o]], ty = X$ty, dref = X$dref)
    h <- I$PM[q, on = .(k, j), allow.cartesian = TRUE, nomatch = 0L][pdisp != dref & styear <= ty, .(n = uniqueN(pdisp)), by = r]
    v <- rep(0, nrow(X)); v[h$r] <- h$n; log1p(v) }
  sany <- function(x) ifelse(is.na(x), NA_integer_, as.integer(x))
  dem_k <- dem_of(X$ccode, X$ty); maj_k <- maj_of(X$ccode, X$dec_mk)
  dem_i <- dem_of(X$i, X$ty); dem_j <- dem_of(X$j, X$ty); maj_i <- maj_of(X$i, X$dec_mk); maj_j <- maj_of(X$j, X$dec_mk)
  X[, `:=`(land_side_A = sany(dA$conttype == 1L), land_side_B = sany(dB$conttype == 1L), lcap_A = log1p(dA$capdist), lcap_B = log1p(dB$capdist),
           dem_side_A = as.numeric(dem_i), dem_side_B = as.numeric(dem_j), dem_x_A = dem_k * dem_i, dem_x_B = dem_k * dem_j,
           defoff_side_A = sany(dA$defoff > 0), defoff_side_B = sany(dB$defoff > 0),
           major_side_A = maj_i, major_side_B = maj_j, major_x_A = maj_k * maj_i, major_x_B = maj_k * maj_j,
           mid_tm1_side_A = mid_of("i"), mid_tm1_side_B = mid_of("j"), prior_side_A = prior_of("i"), prior_side_B = prior_of("j"),
           ally_side_A = sany(dA$ally > 0), ally_side_B = sany(dB$ally > 0))]
  X[, likely := as.integer((!is.na(cA0) & cA0 %in% 1:5) | (!is.na(cB0) & cB0 %in% 1:5) | s2_region(ccode) == s2_region(i) | s2_region(ccode) == s2_region(j) |
                           maj_of(ccode, onset_lo) == 1L | (!is.na(dA$ally) & dA$ally > 0) | (!is.na(dB$ally) & dB$ally > 0))]
  pv <- function(cc) { r <- I$PV[.(cc, X$ty), on = .(ccode, year)]; stopifnot(nrow(r) == nrow(X)); r }
  pk <- pv(X$ccode); pi_ <- pv(X$i); pj <- pv(X$j); s_r <- unname(I$sR[as.character(X$t)])
  X[, `:=`(dM_kA = (pk$M - pi_$M) / I$sM, dR_kA = (pk$R - pi_$R) / s_r, dM_kB = (pk$M - pj$M) / I$sM, dR_kB = (pk$R - pj$R) / s_r)]
  add_surface(X)
  X[, year_tie := s2_mk_year(onset_lo) - 1L]
  tw <- function(o) { r <- I$EE[.(X$ccode, X[[o]], X$year_tie), on = .(k, j, year), w]; r[is.na(r)] <- 0; r[!(X$year_tie %in% I$cover)] <- NA_real_; r }
  X[, `:=`(mean_tie_A = tw("i"), mean_tie_B = tw("j"))]
  csi <- exp(pi_$M); csj <- exp(pj$M)
  X[, `:=`(share_A_m = csi / (csi + csj), share_B_m = csj / (csi + csj), log_n_A = 0, log_n_B = 0, dur0 = 1, dur1_3 = 0, dur4_12 = 0)]
  mk <- s2_mask(0L, W); X[, `:=`(avail_A = as.integer(mk$avail_A), avail_B = as.integer(mk$avail_B), avail_orig = as.integer(mk$avail_orig))]
  X[] }

cf_grid <- function(D, DT, I, W, vars, block = 40L) {
  DEC <- unique(D[chosen == 1L, .(ev_id, disp, i = c1)]); stopifnot(!anyDuplicated(DEC$ev_id))
  n_dec <- nrow(DEC); DEC <- merge(DEC, DT[, .(disp = dispnum, onset_year, onset_lo)], by = "disp")
  ## audit A-03: a stage-1 decision whose dispute has no stage-2 record (outside the build's selected disputes) has no onset design, so its
  ## candidates get LA = LB = 0 (no anticipated joining), counted in n_nodisp; more than 5% of decisions is a stop (my pick)
  n_nodisp <- n_dec - nrow(DEC); if (n_nodisp > 0.05 * n_dec) stop(sprintf("cf_grid: %d of %d stage-1 decisions have no stage-2 dispute record", n_nodisp, n_dec))
  CAND <- merge(unique(D[, .(ev_id, j = c2)]), DEC, by = "ev_id")[j != i]; CAND[, id := .I]
  SYS <- I$PV[is.finite(M) & is.finite(R), .(ccode, ty = year)]
  keep <- c("id", "ccode", vars, "avail_A", "avail_B", "avail_orig"); out <- list(); n_na <- 0L
  evs <- unique(CAND$ev_id)
  for (blk in split(evs, ceiling(seq_along(evs) / block))) {
    Pb <- CAND[ev_id %in% blk, .(id, dref = disp, i, j, onset_year, onset_lo)]
    Kb <- merge(Pb[, .(id, ty = onset_year - 1L)], SYS, by = "ty", allow.cartesian = TRUE)[, .(id, ccode)]
    Cb <- cf_build(Pb, Kb, I, W)[, ..keep]; nb <- nrow(Cb); Cb <- Cb[complete.cases(Cb)]; n_na <- n_na + (nb - nrow(Cb)); out[[length(out) + 1L]] <- Cb }
  G <- rbindlist(out); rm(out)
  G <- merge(G, CAND[, .(id, ev_id, j, ty = onset_year - 1L)], by = "id")
  G[, cs_k := exp(I$PV[.(G$ccode, G$ty), on = .(ccode, year), M])]; stopifnot(!anyNA(G$cs_k))
  CS <- CAND[, .(id, ev_id, j, cs_i = exp(I$PV[.(i, onset_year - 1L), on = .(ccode, year), M]), cs_j = exp(I$PV[.(j, onset_year - 1L), on = .(ccode, year), M]))]
  stopifnot(!anyNA(CS$cs_i))   # every initiator has a capability share at t - 1
  ## a candidate target without a capability share at t - 1 has no counterfactual rows (its surface and share are undefined): LA = LB = 0,
  ## i.e. no anticipated joining (the scripts/anticip_*.R rule), counted in n_nocap
  list(G = G, CS = CS, n_na = n_na, n_nocap = sum(is.na(CS$cs_j)), n_nodisp = n_nodisp, n_nogrid = nrow(CAND) - uniqueN(G$id)) }

## onset joining under a stage-2 fit (fit_mnl object); G is read-only (no columns added), predictions in blocks of 1e6 rows
cf_anticip <- function(f2, GR, theta) {
  G <- GR$G; alts <- names(f2$design); thj <- theta[as.character(G$j)]; nonej <- as.numeric(is.na(thj)); thj[is.na(thj)] <- 0; thj <- unname(thj)
  pAt <- numeric(nrow(G)); pB <- numeric(nrow(G))
  for (rr in split(seq_len(nrow(G)), ceiling(seq_len(nrow(G)) / 1e6))) {
    U <- sapply(alts, function(al) { vs <- f2$design[[al]]; bb <- f2$b[paste0(al, ":", vs)]
      Xm <- as.matrix(G[rr, setdiff(vs, c("bbar", "bbar_none")), with = FALSE]); if ("bbar" %in% vs) Xm <- cbind(Xm, bbar = thj[rr])
      if ("bbar_none" %in% vs) Xm <- cbind(Xm, bbar_none = nonej[rr]); Xm <- Xm[, vs, drop = FALSE]   # a non-repeat candidate: bbar 0, bbar_none 1 (as the fit)
      f2$b[[paste0(al, ":(int@mean)")]] + drop(sweep(Xm, 2, f2$center[vs]) %*% bb) })
    if (!is.matrix(U)) U <- matrix(U, ncol = length(alts), dimnames = list(NULL, alts))
    AV <- cbind(A = G$avail_A[rr] == 1, B = G$avail_B[rr] == 1, O = G$avail_orig[rr] == 1 & G$likely[rr] == 1)[, alts, drop = FALSE]
    U[!AV] <- -Inf; mx <- pmax(0, apply(U, 1, max)); E <- exp(U - mx); P <- E / (exp(-mx) + rowSums(E))
    pAt[rr] <- P[, "A"] + if ("O" %in% alts) P[, "O"] else 0; pB[rr] <- P[, "B"] }
  S <- data.table(id = G$id, sA = pAt * G$cs_k, sB = pB * G$cs_k)[, .(SA = sum(sA), SB = sum(sB)), by = id]
  L <- merge(GR$CS, S, by = "id", all.x = TRUE); L[is.na(SA), SA := 0]; L[is.na(SB), SB := 0]
  L <- L[, .(ev_id, j, LA = log1p(SA / cs_i), LB = ifelse(is.finite(cs_j), log1p(SB / cs_j), 0))]; stopifnot(!anyNA(L$LA), !anyNA(L$LB)); L }
