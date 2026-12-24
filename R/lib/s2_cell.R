## R/lib/s2_cell.R -- one cell of the stage-2 parallel multiverse (PI 2026-11-22): the joint two-stage FE model for a given relational measure,
## window and sample, with the measure's OWN positions (stage-1 dR, stage-2 surface) and OWN edges (stage-2 ties). Shared by R/s2_05_sweep.R
## and its tests; mirrors R/s2_03_joint_fe.R exactly for the main measure (checked by tests/test_s2_cell.R).
## Requires R/lib/s2.R, R/lib/s2_fit.R, R/lib/sry.R and W_REF set by the caller.
suppressPackageStartupMessages(library(survival))

## ---- edges of any measure from the per-layer edge files written by R/02_build_positions.R --edges_out ---------------------------------
.edge_cache <- new.env()
s2_spec_edges <- function(arm, spec_id, edges_dir) {
  p <- strsplit(spec_id, "|", fixed = TRUE)[[1]]
  if (startsWith(p[1], "G")) {   # grid measures (R/lib/grid.R, PI 2026-11-24): edges rebuilt from grid_layers.rds by the same function as the positions
    f <- file.path(edges_dir, "grid_layers.rds"); if (is.null(.edge_cache[[f]])) { if (!file.exists(f)) stop("missing edge file ", basename(f)); g <- readRDS(f); setDT(g); setorder(g, year, ccode1, ccode2); .edge_cache[[f]] <- g }
    if (!exists("grid_edges", mode = "function")) source("R/lib/grid.R")
    return(grid_edges(.edge_cache[[f]], spec_id))
  }
  if (startsWith(p[1], "BOOKc12_") || startsWith(p[1], "BOOKraw_")) {   # book measures (R/book_measure_c12.R weighted; R/book_measure_raw.R unweighted = main, PI 2026-11-24): edges stored per spec
    f <- file.path(edges_dir, if (startsWith(p[1], "BOOKraw_")) "edges_book_raw.rds" else "edges_book_c12.rds"); if (is.null(.edge_cache[[f]])) { if (!file.exists(f)) stop("missing edge file ", basename(f)); .edge_cache[[f]] <- readRDS(f) }
    E <- .edge_cache[[f]]$edges[[spec_id]]; if (is.null(E)) stop("no book-measure edges for ", spec_id)
    stopifnot(all(E$w > 0 & E$w <= 1 + 1e-12)); return(E[, .(a, b, year, w = pmin(w, 1))])
  }
  if (arm == "igo") { f <- file.path(edges_dir, "edges_igo_arm.rds"); key <- f
    if (is.null(.edge_cache[[key]])) .edge_cache[[key]] <- readRDS(f); e <- .edge_cache[[key]]
    E <- e$E[, p[2]]; dy <- e$dy
    if (p[2] %in% c("raw_count", "bip_newman")) { yr <- split(seq_len(nrow(dy)), dy$year); En <- numeric(length(E)); for (ix in yr) { m <- max(E[ix]); if (m > 0) En[ix] <- E[ix] / m }; E <- En }   # raw_count and bip_newman (sum of 1/(k_g - 1), can exceed 1) are scaled by the year maximum for ties; cosine is already in [0,1]
  } else {
    wt <- sub("_pta.*$", "", p[1]); tag <- sub("^.*_(pta[a-z]+)$", "\\1", p[1]); L <- strsplit(p[2], "+", fixed = TRUE)[[1]]
    f <- file.path(edges_dir, sprintf("edges_%s_%s_%s.rds", arm, wt, tag)); key <- f
    if (is.null(.edge_cache[[key]])) { if (!file.exists(f)) stop("missing edge file ", basename(f)); .edge_cache[[key]] <- readRDS(f) }
    e <- .edge_cache[[key]]; stopifnot(all(L %in% colnames(e$EL))); dy <- e$dy
    yr <- split(seq_len(nrow(dy)), dy$year)
    if (wt %in% c("W6srybook", "W7sryyear", "W6srybookmm", "W7sryyearmm")) E <- as.numeric(sry_combo(e$EL[, L, drop = FALSE], yr, edge = if (grepl("mm$", wt)) "minmax" else "clip"))
    else if (wt == "W1raw") { S <- rowSums(e$EL[, L, drop = FALSE]); E <- numeric(length(S)); for (ix in yr) { m <- max(S[ix]); if (m > 0) E[ix] <- S[ix] / m } }
    else { S <- sqrt(rowSums(e$EL[, L, drop = FALSE]^2)); E <- numeric(length(S)); for (ix in yr) { r <- range(S[ix]); if (r[2] - r[1] >= 1e-12) E[ix] <- (S[ix] - r[1]) / (r[2] - r[1]) } }
  }
  stopifnot(all(E >= -1e-12 & E <= 1 + 1e-12))
  data.table(a = dy$ccode1, b = dy$ccode2, year = dy$year, w = pmin(pmax(E, 0), 1))[w > 0]
}

## ---- stage 1 (as R/07 and R/s2_03): dR from the measure's positions at t-1, scaled by the gap scale of year t; quadratic gap terms by type
s1_prepare <- function(dump, key, R) {
  D <- as.data.table(dump$D); ROLES <- dump$roles; kk <- paste(key$ccode, key$year)
  sc <- tapply(R, key$year, s2_gap_scale)
  i <- match(paste(D$c1, D$yr - 1L), kk); j <- match(paste(D$c2, D$yr - 1L), kk)
  if (anyNA(i) || anyNA(j)) stop("stage 1: positions missing for event rows")
  D[, dR := (R[i] - R[j]) / sc[as.character(yr)]]
  ## constant positions (GPT P2-5): the R/07 rule, sd < 1e-8 in any year the fit uses (positions at t-1, scale of year t)
  uy <- sort(unique(c(D$yr, D$yr - 1L))); uy <- uy[uy >= min(key$year)]; sds <- vapply(split(R, key$year)[as.character(uy)], sd, 0)
  if (any(!(sds >= 1e-8))) stop(sprintf("position constant in stage-1 year(s) %s", paste(uy[!(sds >= 1e-8)], collapse = " ")))
  if (any(!is.finite(D$dR))) stop("stage 1: non-finite dR")
  D[, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]
  stopifnot(all(D$type %in% (seq_along(ROLES) - 1L)))   # PI 2026-12-19: any number of roles (model B: 3; pooled model C: 1)
  for (g in seq_along(ROLES) - 1L) for (v in c("dM", "dM2", "dR", "dR2", "dMR")) D[, paste0(v, "_", ROLES[g + 1]) := get(v) * (type == g)]
  D[]
}
## robustness term (PI 2026-11-23): the initiator-target composite tie from the measure's OWN edges at t-1 (the year of the positions),
## by initiator type (tie_bil, tie_coal); a pair with no positive edge has tie 0. Used only by the S1NFT variant (between targets + tie).
s1_add_tie <- function(D, EDGE, roles) {
  D <- copy(D); E <- EDGE[, .(k = paste(pmin(a, b), pmax(a, b), year), w)]; stopifnot(!anyDuplicated(E$k))
  D[, tie_it := E$w[match(paste(pmin(c1, c2), pmax(c1, c2), yr - 1L), E$k)]][is.na(tie_it), tie_it := 0]
  for (g in seq_along(roles) - 1L) D[, paste0("tie_", roles[g + 1]) := tie_it * (type == g)]
  D[]
}
s1_terms <- function(dump) as.vector(outer(c("dM", "dM2", "dR", "dR2", "dMR"), dump$roles, paste, sep = "_"))
## main-text ladder (PI 2026-12-11): stage-1 terms of the five joint models. L1 linear gaps; L2-L3 the gap surface; L4-L5 surface + the stage-1 controls (dump$Z_cols).
## L5 is the full model (= the default term set of s1_fit_fe). Stage-2 designs: S2_LADDER in R/lib/s2.R.
s1_ladder_terms <- function(dump, L) { lin <- as.vector(outer(c("dM", "dR"), dump$roles, paste, sep = "_"))
  switch(L, L1 = lin, L2 = s1_terms(dump), L3 = s1_terms(dump), L4 = c(s1_terms(dump), dump$Z_cols), L5 = c(s1_terms(dump), dump$Z_cols), stop("unknown ladder model ", L)) }
s1_fit_fe <- function(D, dump, ref_order, terms = c(s1_terms(dump), dump$Z_cols)) {   # target FE on the rows of chosen targets only (exact limit; never-chosen FE -> -Inf); terms: ladder models (default = full model)
  tgb <- unique(D[chosen == 1L, c2]); dd <- D[c2 %in% tgb]; dd <- dd[dd[, .(k = .N), by = ev_id][k > 1L], on = "ev_id"]
  dd[, tfe := droplevels(factor(as.character(c2), levels = intersect(ref_order, as.character(tgb))))]
  f <- as.formula(paste("Surv(rep(1, nrow(dd)), chosen) ~", paste(c(terms, "tfe"), collapse = " + "), "+ strata(ev_id)"))
  ## validity (GPT P1-1), the R/07 policy: a convergence / infinite / singular warning, a non-finite coefficient or the iteration limit makes
  ## the fit INVALID; callers stop with "stage-1 fit invalid" (cell status INVALID; a bootstrap draw counts as a numerical failure)
  w_ <- character(0)
  m <- withCallingHandlers(coxph(f, data = dd, weights = w, method = "breslow", control = coxph.control(iter.max = 50)),
                           warning = function(e) { w_ <<- c(w_, conditionMessage(e)); invokeRestart("muffleWarning") })
  bad <- c(if (any(grepl("converge|infinite|singular", w_, ignore.case = TRUE))) paste(unique(sub(" variable.*$", "", w_)), collapse = " | "),
           if (!all(is.finite(coef(m)))) "non-finite coefficients", if (m$iter >= 50L) "iteration limit")
  if (length(bad)) stop("stage-1 fit invalid: ", paste(bad, collapse = "; "))
  list(m = m, dd = dd, warnings = w_)
}
## stage 1 WITHOUT target FE (PI 2026-11-23: the between-target comparison is the main stage-1 question; the target-FE fit is the
## within-target appendix test and supplies bbar). Same validity policy as s1_fit_fe. Inference: three-way clustered covariance over
## initiator, dispute and target (inclusion-exclusion; repeated targets make target clustering the honest between-target choice)
s1_fit_nofe <- function(D, dump, extra = character(0)) {
  f <- as.formula(paste("Surv(rep(1, nrow(D)), chosen) ~", paste(c(s1_terms(dump), extra, dump$Z_cols), collapse = " + "), "+ strata(ev_id)"))
  w_ <- character(0)
  m <- withCallingHandlers(coxph(f, data = D, weights = w, method = "breslow", control = coxph.control(iter.max = 50)),
                           warning = function(e) { w_ <<- c(w_, conditionMessage(e)); invokeRestart("muffleWarning") })
  bad <- c(if (any(grepl("converge|infinite|singular", w_, ignore.case = TRUE))) paste(unique(sub(" variable.*$", "", w_)), collapse = " | "),
           if (!all(is.finite(coef(m)))) "non-finite coefficients", if (m$iter >= 50L) "iteration limit")
  if (length(bad)) stop("stage-1 fit invalid (no target FE): ", paste(bad, collapse = "; "))
  m
}
s1_vc3w <- function(m, dd) { cl <- function(g) { Dd <- rowsum(residuals(m, type = "dfbeta", weighted = TRUE), g, reorder = FALSE); crossprod(Dd) }
  V <- cl(dd$init) + cl(dd$disp) + cl(dd$c2) - cl(paste(dd$init, dd$disp)) - cl(paste(dd$init, dd$c2)) - cl(paste(dd$disp, dd$c2)) + cl(paste(dd$init, dd$disp, dd$c2))
  e <- eigen(V, symmetric = TRUE); if (any(e$values < 0)) V <- e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors)
  dimnames(V) <- list(names(coef(m)), names(coef(m))); V }
## PI 2026-12-24 (Fable audit F02): one-way clustered V (dispute), reported beside the three-way V in every cell
s1_vc1w <- function(m, g) { Dd <- rowsum(residuals(m, type = "dfbeta", weighted = TRUE), g, reorder = FALSE); V <- crossprod(Dd)
  dimnames(V) <- list(names(coef(m)), names(coef(m))); V }
## PI 2026-12-24: two-way clustered V on dispute and target, no initiator dimension (inclusion-exclusion, negative eigenvalues set to 0)
s1_vc_dt <- function(m, disp, tgt) { cl <- function(g) { Dd <- rowsum(residuals(m, type = "dfbeta", weighted = TRUE), g, reorder = FALSE); crossprod(Dd) }
  V <- cl(disp) + cl(tgt) - cl(paste(disp, tgt)); e <- eigen(V, symmetric = TRUE)
  if (any(e$values < 0)) V <- e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors); dimnames(V) <- list(names(coef(m)), names(coef(m))); V }
## PI 2026-12-24 decision options, shared by the sweep, the main script and the staying-out model (applied after s1_tie_rule):
##   csw = "1n" keeps the frame's weights; "unit" sets every decision to weight 1 (audit F04: 14 single-starter decisions carry 0.5 or 0.125)
##   drop = dispute ids whose decisions leave stage 1 (the caller drops them from stage 2 too)
s1_options <- function(D, csw = "1n", drop = character(0)) { stopifnot(csw %in% c("1n", "unit")); D <- copy(D)
  if (length(drop)) { stopifnot(all(drop %in% as.character(D$disp))); D <- D[!as.character(disp) %in% drop] }
  if (csw == "unit") D[, w := 1]
  D[] }
s1_vc2w <- function(m, dd) { cl <- function(g) { Dd <- rowsum(residuals(m, type = "dfbeta", weighted = TRUE), g, reorder = FALSE); crossprod(Dd) }
  V <- cl(dd$init) + cl(dd$disp) - cl(dd$init_disp); e <- eigen(V, symmetric = TRUE)
  if (any(e$values < 0)) V <- e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors); dimnames(V) <- list(names(coef(m)), names(coef(m))); V }
## diagonal contrast (PI 2026-12-19, H3d/H3e): utility of a target that is stronger (dM = -1) AND less central (dR = +1) vs a peer (gap 0);
## the only contrast that carries the dM x dR interaction: -b_dM + b_dM2 + b_dR + b_dR2 - b_dMR. Axis label "MR", gap 1.
S1_DIAG <- c(dM = -1, dM2 = 1, dR = 1, dR2 = 1, dMR = -1)
## role differences (PI 2026-12-19, H3c / H2 differences): each non-bilateral role minus "bil", same contrasts as s1_contrasts; alt = "<role>-bil"
s1_diff_contrasts <- function(b, V, roles) { out <- list(); if (!("bil" %in% roles)) return(NULL)
  for (r in setdiff(roles, "bil")) for (ax in c("M", "R")) for (sg in c(1, -1)) { a <- setNames(numeric(length(b)), names(b))
    for (rr in c(r, "bil")) { w <- if (rr == "bil") -1 else 1; a[paste0("d", ax, "_", rr)] <- w * sg; if (paste0("d", ax, "2_", rr) %in% names(b)) a[paste0("d", ax, "2_", rr)] <- w }
    out[[length(out) + 1L]] <- data.table(stage = "S1", alt = paste0(r, "-bil"), axis = ax, gap = sg, est = sum(a * b), se = if (is.null(V)) NA_real_ else sqrt(max(drop(t(a) %*% V %*% a), 0))) }
  for (r in setdiff(roles, "bil")) { a <- setNames(numeric(length(b)), names(b)); dw <- S1_DIAG   # diagonal (axis "MR", gap 1): role minus bil
    if (!all(paste0(names(dw), "_", r) %in% names(b))) next
    for (rr in c(r, "bil")) a[paste0(names(dw), "_", rr)] <- dw * (if (rr == "bil") -1 else 1)
    out[[length(out) + 1L]] <- data.table(stage = "S1", alt = paste0(r, "-bil"), axis = "MR", gap = 1, est = sum(a * b), se = if (is.null(V)) NA_real_ else sqrt(max(drop(t(a) %*% V %*% a), 0))) }
  rbindlist(out) }
s1_contrasts <- function(b, V, roles) { out <- list()
  for (r in roles) for (ax in c("M", "R")) for (sg in c(1, -1)) { a <- setNames(numeric(length(b)), names(b)); stopifnot(paste0("d", ax, "_", r) %in% names(b))
    a[paste0("d", ax, "_", r)] <- sg; if (paste0("d", ax, "2_", r) %in% names(b)) a[paste0("d", ax, "2_", r)] <- 1   # linear-gap model (ladder L1): no squared term, contrast = +/- the slope
    out[[length(out) + 1L]] <- data.table(stage = "S1", alt = r, axis = ax, gap = sg, est = sum(a * b), se = if (is.null(V)) NA_real_ else sqrt(max(drop(t(a) %*% V %*% a), 0))) }
  for (r in roles) { dw <- S1_DIAG; if (!all(paste0(names(dw), "_", r) %in% names(b))) next   # linear-gap models (no dMR) have no diagonal row
    a <- setNames(numeric(length(b)), names(b)); a[paste0(names(dw), "_", r)] <- dw
    out[[length(out) + 1L]] <- data.table(stage = "S1", alt = r, axis = "MR", gap = 1, est = sum(a * b), se = if (is.null(V)) NA_real_ else sqrt(max(drop(t(a) %*% V %*% a), 0))) }
  rbindlist(out) }

## ---- F-04/05 (PI 2026-12-23, Fable design audit): pieces of the surface that the diagonal mixes, by role and as role - bil.
## The diagonal (S1_DIAG) is identically  M(-1) + R(+1) - b_dMR,  with M(-1) = -b_dM + b_dM2 and R(+1) = b_dR + b_dR2. Rows (axis, gap):
##   M -1, R -1, R +1, MR 1 (diagonal), "int" NA (b_dMR alone: the interaction coefficient), "int_neg" NA (-b_dMR, its contribution to the diagonal).
## Joint Wald tests (role - bil only, chi-square): "W_curv" (dM2, dR2, dMR; 3 df) and "W_surf" (all five gap terms; 5 df); est = statistic, se = df.
S1_F45 <- list(`M.-1` = c(dM = -1, dM2 = 1), `R.-1` = c(dR = -1, dR2 = 1), `R.1` = c(dR = 1, dR2 = 1), `MR.1` = S1_DIAG, `int.NA` = c(dMR = 1), `int_neg.NA` = c(dMR = -1))
s1_f45 <- function(b, V, roles) { out <- list(); qf <- function(a) if (is.null(V)) NA_real_ else sqrt(max(drop(t(a) %*% V %*% a), 0))
  alts <-c(roles, if ("bil" %in% roles) paste0(setdiff(roles, "bil"), "-bil"))
  for (al in alts) { pos <- sub("-bil$", "", al); dif <- grepl("-bil$", al)
    for (nm in names(S1_F45)) { dw <- S1_F45[[nm]]; a <- setNames(numeric(length(b)), names(b))
      if (!all(paste0(names(dw), "_", pos) %in% names(b))) next
      a[paste0(names(dw), "_", pos)] <- dw; if (dif) a[paste0(names(dw), "_bil")] <- a[paste0(names(dw), "_bil")] - dw
      ax <- sub("\\..*$", "", nm); g <- suppressWarnings(as.numeric(sub("^.*\\.", "", nm)))
      out[[length(out) + 1L]] <- data.table(stage = "S1", alt = al, axis = ax, gap = g, est = sum(a * b), se = qf(a)) }
    WT <- list(W_curv = c("dM2", "dR2", "dMR"), W_surf = c("dM", "dM2", "dR", "dR2", "dMR"))
    if (dif && !is.null(V)) for (wn in names(WT)) { tst <- WT[[wn]]
      A <-matrix(0, length(tst), length(b), dimnames = list(tst, names(b)))
      for (t_ in tst) { A[t_, paste0(t_, "_", pos)] <- 1; A[t_, paste0(t_, "_bil")] <- -1 }
      d <- drop(A %*% b); S <- A %*% V %*% t(A); W <- drop(t(d) %*% MASS::ginv(S) %*% d)
      out[[length(out) + 1L]] <- data.table(stage = "S1", alt = al, axis = wn, gap = NA_real_, est = W, se = length(tst)) } }
  r <- rbindlist(out)
  ## identity check: diagonal = M(-1) + R(+1) - b_dMR for every alt
  for (al in unique(r$alt)) { x <- r[alt == al]; if (all(c("M", "R", "MR", "int") %in% x$axis))
    stopifnot(abs(x[axis == "MR", est] - (x[axis == "M" & gap == -1, est] + x[axis == "R" & gap == 1, est] - x[axis == "int", est])) < 1e-9) }
  r }
## the five role - bil gap-coefficient differences (dM, dM2, dR, dR2, dMR): stored per bootstrap draw so the joint Wald tests can also be
## computed with the draws' covariance (W = d' S^-1 d, S = cov of the draws; curvature = the last three)
s1_f45_dcoef <- function(b, roles) { out <- c(); for (r in setdiff(roles, "bil")) for (t_ in c("dM", "dM2", "dR", "dR2", "dMR"))
  out[paste0(r, "-bil.", t_)] <- b[[paste0(t_, "_", r)]] - b[[paste0(t_, "_bil")]]; out }
## Wald p-value for the W_* rows (est = statistic, se = df)
s1_f45_p <- function(r) r[, p := ifelse(axis %in% c("W_curv", "W_surf"), pchisq(est, se, lower.tail = FALSE), 2 * pnorm(-abs(est / se)))][]

## ---- F-02 (PI 2026-12-23): the initiating side's position at onset for coalition decisions. Partners = the other side-A members at onset
## (baseline, or entry within the build's window W: s2_classification at W, baseline | m_entry <= W; main W = 1), taken only from the weight-group
## disputes in which the lead itself is a side-A baseline member (else a later war's alignment leaks in: WWII, dispute 258). Bilateral rows unchanged.
##   sum:  M_side = log(cs_i + sum_k cs_k),        R_side = log(PR_i + sum_k PR_k)          (R = log PageRank, so PR = exp(R))
##   tw:   M_side = log(cs_i + sum_k w_ik cs_k),   R_side = log(PR_i + sum_k w_ik PR_k)     (w_ik in [0,1]: the spec's lead-partner tie at t - 1)
## Gaps use the dump's material scale (S_M recovered from dM, constant) and the stage-1 per-year relational scale. Partners leave their own
## coalition's choice set (is_partner rows). Returns D with dM_lead, dR_lead, dM_sum, dR_sum, dM_tw, dR_tw, np, is_partner, and the partner table.
s1_side_gaps <- function(D, CL1, key, R, PV, EDGE) {
  D <- copy(D); kk <- paste(key$ccode, key$year); Rof <- function(c, y) R[match(paste(c, y), kk)]
  pk <- paste(PV$ccode, PV$year); Mof <- function(c, y) PV$M[match(paste(c, y), pk)]
  Ek <- EDGE[, .(k = paste(pmin(a, b), pmax(a, b), year), w)]; stopifnot(!anyDuplicated(Ek$k))
  tie <- function(a, b, y) { v <- Ek$w[match(paste(pmin(a, b), pmax(a, b), y), Ek$k)]; ifelse(is.na(v), 0, v) }
  CL1 <- as.data.table(CL1); stopifnot(uniqueN(CL1$W) == 1L); WW <- CL1$W[1]   # the build's co-originator window (main: 1 month)
  partners <- function(d, lead) { dd <- as.integer(strsplit(d, ";")[[1]])
    ok <- CL1[dispnum %in% dd & ccode == lead & side_rel == "A" & baseline == TRUE, unique(dispnum)]
    sort(unique(CL1[dispnum %in% ok & side_rel == "A" & ccode != lead & (baseline == TRUE | m_entry <= WW), ccode])) }
  D[, `:=`(Mi = Mof(c1, yr - 1L), Mj = Mof(c2, yr - 1L), Ri = Rof(c1, yr - 1L), Rj = Rof(c2, yr - 1L))]
  stopifnot(!anyNA(D[, .(Mi, Mj, Ri, Rj)]))
  sMv <- D[abs(dM) > 0.05, (Mi - Mj) / dM]; S_M <- median(sMv); stopifnot(max(abs(sMv - S_M)) < 1e-6)
  sc <- tapply(R, key$year, s2_gap_scale); stopifnot(max(abs(D[, (Ri - Rj) / sc[as.character(yr)]] - D$dR)) < 1e-9)
  ch <- D[chosen == 1L]; stopifnot(!anyDuplicated(ch$ev_id))
  np_all <- mapply(function(d, l) length(partners(d, l)), ch$dispnums, ch$c1)
  if (any(np_all[ch$type == 0L] > 0L) || any(np_all[ch$type == 1L] == 0L))
    stop(sprintf("F-02 partners disagree with the dump's onset coding: %d bilateral decisions with a partner, %d coalition decisions without one",
                 sum(np_all[ch$type == 0L] > 0L), sum(np_all[ch$type == 1L] == 0L)))
  PT <- rbindlist(lapply(which(ch$type == 1L), function(r) { x <- ch[r]; p <- partners(x$dispnums, x$c1); y <- x$yr - 1L
    data.table(ev_id = x$ev_id, c1 = x$c1, yr = x$yr, partner = p, Mk = Mof(p, y), Rk = Rof(p, y), w_ik = tie(x$c1, p, y)) }))
  if (anyNA(PT[, .(Mk, Rk)])) stop("F-02: partner without a t - 1 capability share or position: ", paste(PT[is.na(Mk) | is.na(Rk), paste(ev_id, partner)], collapse = " "))
  SIDE <- PT[, .(np = .N, sM = sum(exp(Mk)), sMw = sum(w_ik * exp(Mk)), sR = sum(exp(Rk)), sRw = sum(w_ik * exp(Rk))), by = ev_id]
  D <- merge(D, SIDE, by = "ev_id", all.x = TRUE); for (v in c("np", "sM", "sMw", "sR", "sRw")) set(D, which(is.na(D[[v]])), v, 0)
  D[, `:=`(dM_lead = dM, dR_lead = dR, dM_sum = (log(exp(Mi) + sM) - Mj) / S_M, dM_tw = (log(exp(Mi) + sMw) - Mj) / S_M,
           dR_sum = (log(exp(Ri) + sR) - Rj) / sc[as.character(yr)], dR_tw = (log(exp(Ri) + sRw) - Rj) / sc[as.character(yr)])]
  stopifnot(D[type == 0L, max(abs(c(dM_sum - dM, dM_tw - dM, dR_sum - dR, dR_tw - dR)))] < 1e-9)
  D[, is_partner := FALSE]; D[PT, on = .(ev_id, c2 = partner), is_partner := TRUE]; stopifnot(D[is_partner == TRUE & chosen == 1L, .N] == 0L)
  setorder(D, ev_id, row); list(D = D[], PT = PT, S_M = S_M) }
## set the stage-1 gap columns from one version (lead / sum / tw for each axis) and rebuild the squared, cross and by-role terms
s1_regap <- function(D, mv, rv, roles) { D <- copy(D); D[, `:=`(dM = get(paste0("dM_", mv)), dR = get(paste0("dR_", rv)))]
  D[, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]
  for (g in seq_along(roles) - 1L) for (v in c("dM", "dM2", "dR", "dR2", "dMR")) D[, paste0(v, "_", roles[g + 1]) := get(v) * (type == g)]
  D[] }
## F-02 columns (PI 2026-12-23): lead M + lead R (partners out of the choice set) and tie-weighted M + R. The summed columns were dropped by
## the PI: an unweighted sum of partner capability absorbs what ties mobilize (it "washes out relational"); dM_sum / dR_sum stay in the data
S1_SIDE_COLS <- list(lead = c("lead", "lead"), tw = c("tw", "tw"))

## ---- tie rules for co-starters (PI 2026-12-23). Input: a stage-1 table from the lead1n frame (each co-starter its own decision, w already
## divided by n_start). rule = "each" (main: unchanged), "avg" (one decision per dispute: the lowest-ccode co-starter's event and controls, with
## the gaps taken from the co-starters' MEAN capability share and MEAN PageRank, each 1/n), "rand" (one co-starter per dispute drawn with
## `seed`), "lowest", "strongest", "weakest", "central", "isolated" (one co-starter per dispute by that rule). One-per-dispute rules restore the
## the dispute's total chosen weight (the sum over its co-starters; GPT G-040: was w * n_start, wrong if co-starter weights differ). Bilateral and
## single-starter decisions are never touched.
TIE_RULES <- c("each", "avg", "rand", "lowest", "strongest", "weakest", "central", "isolated")
s1_tie_rule <- function(D, rule, key, R, PV, roles, seed = 123L) {
  stopifnot(rule %in% TIE_RULES); if (rule == "each") return(D); stopifnot("n_start" %in% names(D))   # n_start: lead1n frames only
  D <- copy(D); kk <- paste(key$ccode, key$year); pk <- paste(PV$ccode, PV$year)
  ch <- unique(D[chosen == 1L, c("ev_id", "disp", "c1", "c2", "yr", "n_start", "w", intersect("n_tgt", names(D))), with = FALSE]); stopifnot(!anyDuplicated(ch$ev_id))
  tie <- ch[n_start > 1L]; if (!nrow(tie)) return(D)
  cnt <- tie[, .(N = uniqueN(c1), n = n_start[1]), by = disp]; stopifnot(all(cnt$N == cnt$n))   # every co-starter of a tied dispute is present
  if (!"n_tgt" %in% names(tie)) tie[, n_tgt := 1L]   # dumps before 2026-12-24: one target per co-starter
  tie[, `:=`(Mi = PV$M[match(paste(c1, yr - 1L), pk)], Ri = R[match(paste(c1, yr - 1L), kk)])]; stopifnot(!anyNA(tie[, .(Mi, Ri)]))
  ## the rule picks a co-starter (c1); all of that co-starter's decisions (one per first-year target, PI 2026-12-24) are kept
  CS <- unique(tie[, .(disp, c1, Mi, Ri)]); stopifnot(!anyDuplicated(CS[, .(disp, c1)]))
  kc <- switch(rule,
    avg = , lowest = CS[order(disp, c1)][, .SD[1], by = disp],
    strongest = CS[order(disp, -Mi, c1)][, .SD[1], by = disp], weakest = CS[order(disp, Mi, c1)][, .SD[1], by = disp],
    central = CS[order(disp, -Ri, c1)][, .SD[1], by = disp], isolated = CS[order(disp, Ri, c1)][, .SD[1], by = disp],
    rand = { set.seed(seed); CS[order(disp, c1)][, .SD[sample.int(.N, 1L)], by = disp] })
  stopifnot(nrow(kc) == uniqueN(tie$disp)); keep <- tie[kc[, .(disp, c1)], on = .(disp, c1)]$ev_id
  tot <- tie[, .(wt = sum(w)), by = disp]   # the kept co-starter's decisions share the dispute's total weight, 1 / k each
  D <- D[!(ev_id %in% setdiff(tie$ev_id, keep))]; D[ev_id %in% keep, w := tot$wt[match(disp, tot$disp)] / tie$n_tgt[match(ev_id, tie$ev_id)]]
  if (rule == "avg") {
    ## GPT G-051: average over distinct co-starters (CS), not over target decisions (tie has one row per target decision)
    av <- CS[, .(mcs = mean(exp(Mi)), mpr = mean(exp(Ri))), by = disp]; av <- merge(av, tie[ev_id %in% keep, .(disp, ev_id)], by = "disp")
    D[, `:=`(Mi_ = PV$M[match(paste(c1, yr - 1L), pk)], Mj_ = PV$M[match(paste(c2, yr - 1L), pk)], Rj_ = R[match(paste(c2, yr - 1L), kk)])]
    sMv <- D[abs(dM) > 0.05, (Mi_ - Mj_) / dM]; S_M <- median(sMv); stopifnot(max(abs(sMv - S_M)) < 1e-6)
    sc <- tapply(R, key$year, s2_gap_scale); D <- merge(D, av[, .(ev_id, mcs, mpr)], by = "ev_id", all.x = TRUE)
    D[!is.na(mcs), `:=`(dM = (log(mcs) - Mj_) / S_M, dR = (log(mpr) - Rj_) / sc[as.character(yr)])]
    D[, c("Mi_", "Mj_", "Rj_", "mcs", "mpr") := NULL]; stopifnot(!anyNA(D$dM), !anyNA(D$dR))
    D[, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]
    for (g in seq_along(roles) - 1L) for (v in c("dM", "dM2", "dR", "dR2", "dMR")) D[, paste0(v, "_", roles[g + 1]) := get(v) * (type == g)] }
  setorder(D, ev_id, row); stopifnot(all(D[chosen == 1L, uniqueN(c1), by = disp]$V1 == 1L) || rule == "each"); D[] }

## ---- stage 2 inputs for a measure: gaps from its positions, ties from its edges (one-shot, month-0 rosters, onset year - 1) ----------
s2_prepare <- function(B, key, R, EDGE, with_c = FALSE) {   # with_c (model C, PI 2026-12-19): add the dispute-level primary initiator - primary target gap surface cO_*
  ## new-state robustness build (meta newstate_t): the measure's t - 1 lookups (positions, ties) fall back to year t exactly as in the build
  NS <- isTRUE(B$meta$newstate_t); NEWY <- if (NS) as.data.table(B$meta$newstate_years) else NULL
  KL <- data.table(ccode = key$ccode, year = key$year, R = R); if (NS) { KL <- s2_backfill_sy(KL, NEWY); EDGE <- s2_backfill_dy(EDGE, NEWY, "a", "b") }
  PV <- merge(as.data.table(B$SI$PV)[, .(ccode, year, M)], KL, by = c("ccode", "year"), all = TRUE)
  ## common cohort (GPT P2-7): B$X is the main build's eligible cohort. Position-dependent eligibility is identical for this measure only if it
  ## has a finite position on exactly the same state-years as the main measure; stop otherwise (never a silently different cohort)
  pk <- as.data.table(B$SI$PV)[is.finite(R), paste(ccode, year)]; mk <- KL[is.finite(R), paste(ccode, year)]
  if (!setequal(pk, mk)) stop(sprintf("measure covers different state-years than the main measure (%d vs %d); the main-defined cohort would not apply", length(mk), length(pk)))
  ## constant positions (GPT P2-5): sd < 1e-8 in a year that eligible rows use (positions at ty, scale of year t); unused years are dropped
  ER <- merge(as.data.table(B$SI$rows), unique(B$X[, .(dispnum, ccode)]), by = c("dispnum", "ccode"))
  uy <- intersect(as.character(unique(c(ER$ty, ER$t))), unique(as.character(key$year)))
  sds <- vapply(split(R, key$year)[uy], sd, 0); if (any(!(sds >= 1e-8))) stop("position constant in stage-2 year(s) ", paste(uy[!(sds >= 1e-8)], collapse = " "))
  sR <- vapply(split(R, key$year), function(v) if (sd(v) >= 1e-8) s2_gap_scale(v) else NA_real_, 0); sR <- sR[is.finite(sR)]
  sv <- s2_surface(ER, B$SI$mem_roster, PV, B$SI$sM, sR, "mean")   # eligible rows only
  ## the measure's OWN centrality controls (audit P1, 2026-11-22): own_cent = R of the candidate at onset - 1; tgt_cent_mean / _min over the
  ## baseline target set at onset - 1 (NA if any target lacks a position), exactly as R/s2_01_build_riskset.R builds them from the main measure
  RK <- KL[, .(ccode, ty = year, Rv = R)]
  own <- merge(unique(B$row0[, .(dispnum, ccode, ty = onset_year - 1L)]), RK, by = c("ccode", "ty"), all.x = TRUE)[, .(dispnum, ccode, own_cent = Rv)]
  tg <- merge(merge(B$TS, unique(B$row0[, .(dispnum, ty = onset_year - 1L)]), by = "dispnum"), RK, by = c("ccode", "ty"), all.x = TRUE)
  tc <- tg[, .(tgt_cent_mean = if (anyNA(Rv)) NA_real_ else mean(Rv), tgt_cent_min = if (anyNA(Rv)) NA_real_ else min(Rv)), by = dispnum]
  drop <- intersect(c("dM_kA", "dR_kA", "dM_kB", "dR_kB", "tie_sum_A", "tie_sum_B", "tie_max_A", "tie_max_B", "own_cent", "tgt_cent_mean", "tgt_cent_min"), names(B$X))
  X <- merge(B$X[, !drop, with = FALSE], sv[, .(dispnum, ccode, dM_kA, dR_kA, dM_kB, dR_kB)], by = c("dispnum", "ccode"))
  X <- merge(merge(X, own, by = c("dispnum", "ccode"), all.x = TRUE), tc, by = "dispnum", all.x = TRUE)
  T1 <- s2_ties(B$row0[, .(dispnum, ccode, m = 0L, year_tie = onset_year - 1L)], B$R0, EDGE, B$cover)
  X <- merge(X, T1[, .(dispnum, ccode, tie_sum_A, tie_sum_B, tie_max_A, tie_max_B)], by = c("dispnum", "ccode"))
  n0 <- nrow(X); X <- X[is.finite(dM_kA) & is.finite(dR_kA) & is.finite(dM_kB) & is.finite(dR_kB) & is.finite(tie_sum_A) & is.finite(tie_sum_B) & is.finite(own_cent) & is.finite(tgt_cent_mean)]
  add_surface(X)
  if (with_c) {   # primary pair (s2_primary_pair, A2 members "primary"): dM_kB - dM_kA = M(primary initiator) - M(primary target), same scales as the surface
    svp <- s2_surface(ER, B$SI$mem_primary, PV, B$SI$sM, sR, "mean")[, .(dispnum, ccode, cO_dM = dM_kB - dM_kA, cO_dR = dR_kB - dR_kA)]
    X <- merge(X, svp, by = c("dispnum", "ccode"), all.x = TRUE)
    cd <- X[, .(sdM = sd(cO_dM), sdR = sd(cO_dR)), by = dispnum]
    stopifnot(all(is.na(cd$sdM) | cd$sdM < 1e-10), all(is.na(cd$sdR) | cd$sdR < 1e-10))   # dispute-constant by construction
    X[, `:=`(cO_dM2 = cO_dM^2, cO_dR2 = cO_dR^2, cO_dMR = cO_dM * cO_dR)]
    attr(X, "c_missing_disputes") <- X[!is.finite(cO_dM) | !is.finite(cO_dR), uniqueN(dispnum)] }
  attr(X, "dropped") <- n0 - nrow(X); X
}

## edge file behind a measure's ties (for content fingerprints): grid measures read grid_layers.rds; the book measures their own edge files
s2_edge_file <- function(spec, edges_dir) {
  f <- if (startsWith(spec, "G")) "grid_layers.rds" else if (startsWith(spec, "BOOKraw_")) "edges_book_raw.rds" else if (startsWith(spec, "BOOKc12_")) "edges_book_c12.rds" else stop("no edge-file rule for ", spec)
  f <- file.path(edges_dir, f); if (!file.exists(f)) stop("missing edge file ", f); f }
## tie terms of each option in a stage-2 design. Own side = the side the option joins (A, O: suffix _A; B: suffix _B); opposing = the other.
## tie_terms(): the own-side term ("A:tie_sum_A", "B:tie_sum_B", "O:tie_sum_A" by default; the earlier own-only design S2_REF_DESIGN_OWN), exactly one per option.
## tie_opp_terms(): the opposing-side term ("A:tie_sum_B", "B:tie_sum_A", "O:tie_sum_B" in the main design), NA when the design has none.
tie_side <- function(al, own) if ((al == "B") == own) "B" else "A"
## a design without ties (ladder L1, L2) gives NA for every option (stopping if only some options have ties)
tie_terms <- function(design) { if (!any(grepl("^(mean_)?tie_", unlist(design)))) return(setNames(rep(NA_character_, 3), c("A", "B", "O")))   # (mean_)? : the monthly design's mean ties (PI 2026-12-24)
  vapply(c("A", "B", "O"), function(al) { t <- grep("^(mean_)?tie_", design[[al]], value = TRUE)
  if (length(t) > 1L) t <- grep(paste0("_", tie_side(al, TRUE), "$"), t, value = TRUE); stopifnot(length(t) == 1L); paste0(al, ":", t) }, "") }
tie_opp_terms <- function(design) vapply(c("A", "B", "O"), function(al) { t <- grep("^(mean_)?tie_", design[[al]], value = TRUE)
  t <- setdiff(t, sub("^.:", "", tie_terms(design)[[al]])); stopifnot(length(t) <= 1L); if (length(t)) paste0(al, ":", t) else NA_character_ }, "")
## ---- the joint two-stage FE model on one cell ------------------------------------------------------------------------------------------
## returns a long table: stage-1 FE contrasts (two-way SE), stage-2 surface contrasts and theta (two-way SE conditional on bbar), counts
## s1t: stage-1 term set (ladder models; NULL = full model). lean = TRUE skips the between-target fits (S1NF, S1NFT), which do not depend on the ladder model
## bbar per dispute (PI 2026-12-23): mean theta over the target side; a side with no repeat target (no theta) gets bbar = 0 and bbar_none = 1
## and stays in (before: dropped, 38 of 544 disputes in the main cell). With fill_b every target has a value, so bbar_none is constant and
## fit_mnl drops it. Same rule as R/s2_monthly_main.R (mk_bbar) and the counterfactual design (R/lib/s2_cf.R).
bbar_table <- function(TS, b) { z <- TS[, .(dispnum, b = b[as.character(ccode)])][, .(bbar = mean(b, na.rm = TRUE)), by = dispnum]
  z[, bbar_none := as.integer(!is.finite(bbar))][bbar_none == 1L, bbar := 0]; stopifnot(!anyNA(z$bbar)); z }
## ---- strategic rivalry control (PI 2026-12-24: main stage 1; --rivalry=0 is the multiverse's no-rivalry option) ----------------------
## rival_tm1 = 1 if the directed pair (c1, c2) is in an ongoing Thompson-Dreyer strategic rivalry in year yr - 1 (peacesciencer td_rivalries;
## symmetric; also rival_spatial, rival_positional (rivalry of that type, alone or with others) and rival_other). The rivalry data end in 2010: a rivalry still running in 2010 (the last coded year) is carried through 2014, the end of the
## event data; rivalries that ended earlier are not extended. Version of peacesciencer recorded by the callers' logs.
RIVAL_LAST_CODED <- 2010L; RIVAL_CARRY_TO <- 2014L
rival_table <- function() { if (!requireNamespace("peacesciencer", quietly = TRUE)) stop("rivalry control: peacesciencer not installed")
  tr <- as.data.table(peacesciencer::td_rivalries); stopifnot(nrow(tr) > 0, max(tr$endyear) == RIVAL_LAST_CODED)
  tr[endyear == RIVAL_LAST_CODED, endyear := RIVAL_CARRY_TO]
  tr[, `:=`(spat = as.integer(grepl("spatial", paste(type1, type2, type3))), posi = as.integer(grepl("positional", paste(type1, type2, type3))))]
  rbind(tr[, .(a = as.integer(ccode1), b = as.integer(ccode2), st = as.integer(styear), en = as.integer(endyear), spat, posi)], tr[, .(a = as.integer(ccode2), b = as.integer(ccode1), st = as.integer(styear), en = as.integer(endyear), spat, posi)]) }
add_rival_tm1 <- function(D, c1 = "c1", c2 = "c2", ty = NULL) { D <- copy(D); TR <- rival_table()
  Q <- data.table(row_id = seq_len(nrow(D)), a = as.integer(D[[c1]]), b = as.integer(D[[c2]]), t = as.integer(if (is.null(ty)) D$yr - 1L else D[[ty]]))
  H <- TR[Q, on = .(a, b, st <= t, en >= t), nomatch = NULL, .(row_id = i.row_id, spat, posi)][, .(spat = max(spat), posi = max(posi)), by = row_id]
  D[, `:=`(rival_tm1 = 0L, rival_spatial = 0L, rival_positional = 0L)]
  if (nrow(H)) D[H$row_id, `:=`(rival_tm1 = 1L, rival_spatial = H$spat, rival_positional = H$posi)]
  D[, rival_other := as.integer(rival_tm1 == 1L & rival_spatial == 0L & rival_positional == 0L)]   # ideological / interventionary only
  D[] }

## ---- extreme-gap robustness (PI 2026-12-24, --gaps=capped; leave-one-out showed the interaction rests on US - Grenada 1983) -------------
## Each gap is capped at its 1st and 99th percentiles over the rows of the stage that uses it, BEFORE the squares and the product are formed,
## so an extreme target cannot carry the curvature or the interaction alone. Stage 1: dM and dR over the fitted choice-set rows (after the tie
## rule and the decision options). Stage 2: dM_kA, dR_kA, dM_kB, dR_kB each over the onset candidate rows (one per dispute x candidate; the
## monthly rows carry these onset gaps); model C's cO_dM, cO_dR over the disputes (one value each). Unweighted percentiles.
GAP_CAP_P <- c(0.01, 0.99)
cap_vec <- function(x, q) pmin(pmax(x, q[1]), q[2])
s1_cap_gaps <- function(D, roles) { D <- copy(D); qM <- quantile(D$dM, GAP_CAP_P, names = FALSE); qR <- quantile(D$dR, GAP_CAP_P, names = FALSE)
  n <- c(M = D[dM < qM[1] | dM > qM[2], .N], R = D[dR < qR[1] | dR > qR[2], .N])
  D[, `:=`(dM = cap_vec(dM, qM), dR = cap_vec(dR, qR))][, `:=`(dM2 = dM^2, dR2 = dR^2, dMR = dM * dR)]
  for (g in seq_along(roles) - 1L) for (v in c("dM", "dM2", "dR", "dR2", "dMR")) D[, paste0(v, "_", roles[g + 1]) := get(v) * (type == g)]
  attr(D, "caps") <- c(M_lo = qM[1], M_hi = qM[2], R_lo = qR[1], R_hi = qR[2], n_M = n[["M"]], n_R = n[["R"]]); D[] }
s2_cap_gaps <- function(X) { X <- copy(X); caps <- c()
  for (v in c("dM_kA", "dR_kA", "dM_kB", "dR_kB")) { q <- quantile(X[[v]], GAP_CAP_P, names = FALSE); caps[[paste0(v, "_n")]] <- sum(X[[v]] < q[1] | X[[v]] > q[2]); set(X, j = v, value = cap_vec(X[[v]], q)) }
  add_surface(X)
  if ("cO_dM" %in% names(X)) { u <- unique(X[is.finite(cO_dM) & is.finite(cO_dR), .(dispnum, cO_dM, cO_dR)])
    for (v in c("cO_dM", "cO_dR")) { q <- quantile(u[[v]], GAP_CAP_P, names = FALSE); set(X, j = v, value = cap_vec(X[[v]], q)) }
    X[, `:=`(cO_dM2 = cO_dM^2, cO_dR2 = cO_dR^2, cO_dMR = cO_dM * cO_dR)] }
  attr(X, "caps") <- unlist(caps); X }
## ---- MONTHLY stage 2 (PI 2026-12-24: "the multiverse stages need to reflect the main ones") ------------------------------------------
## The main model's stage 2, moved here unchanged from R/s2_monthly_main.R sections 2-3 so the main script and every sweep cell fit the same
## model: monthly rows with live sides from the carried rosters; mean tie to each side (the measure's own edges, s2_ties, tie year = year of
## the month - 1); log side sizes; capability share of the side joined; duration pieces; the onset dyadic design (design without the frozen
## one-shot tie / share / size terms); availability from the build's monthly masks, originator entry only for likely-tier candidates.
## design = S2_DESIGN_C adds model C's dispute-level cO_* terms to O (they are onset columns of X, constant within a dispute).
mnl_avail_monthly <- function(X, alts) cbind(A = X$avail_A == 1, B = X$avail_B == 1, O = X$avail_orig == 1 & X$likely == 1)[, alts, drop = FALSE]
S2M_DROP <- c("tie_sum_A", "tie_sum_B", "share_A", "share_B", "n_side_A", "n_side_B")
.s2m_cache <- new.env()
## the build's monthly files, read once per process (load before forking: every worker then shares them)
s2_monthly_inputs <- function(B) { k <- paste(B$dir, B$window)
  if (!exists(k, envir = .s2m_cache, inherits = FALSE)) assign(k, list(
    ROS = as.data.table(readRDS(file.path(B$dir, "s2_rosters_carry.rds"))), DT = as.data.table(readRDS(file.path(B$dir, "s2_disputes.rds"))),
    MON = as.data.table(readRDS(file.path(B$dir, sprintf("s2_monthly_w%d.rds", B$window))))), envir = .s2m_cache)
  get(k, envir = .s2m_cache) }
## X: s2_prepare() of the measure (after any dispute drops); E: the measure's edges; same_measure: the build's own measure, whose recomputed
## ties must equal the build's (checked). Returns M (rows), DSN (design per option, without theta), n_zero (rows with an empty side), same_checked.
s2_monthly_design <- function(B, X, E, same_measure = FALSE, design = S2_REF_DESIGN) {
  stopifnot(!is.null(B$dir)); MI <- s2_monthly_inputs(B); ROS <- MI$ROS; DT <- MI$DT; MON <- copy(MI$MON)
  PV <- as.data.table(B$SI$PV)[, .(ccode, year, cs = exp(M))]
  MT <- merge(MON[, .(dispnum, ccode, m)], DT[, .(dispnum, onset_lo)], by = "dispnum")[, year_tie := s2_mk_year(onset_lo + m) - 1L]
  TMs <- s2_ties(MT[, .(dispnum, ccode, m, year_tie)], ROS, E, B$cover)
  MON <- merge(MON, TMs[, .(dispnum, ccode, m, ts_A = tie_sum_A, ts_B = tie_sum_B, nocov_s = tie_nocov)], by = c("dispnum", "ccode", "m"))
  if (same_measure) { q <- MON[tie_nocov == 0]; stopifnot(all(MON$nocov_s == (MON$tie_nocov != 0)), max(abs(q$tie_sum_A - q$ts_A)) < 1e-9, max(abs(q$tie_sum_B - q$ts_B)) < 1e-9) }
  MON[, `:=`(tie_sum_A = ts_A, tie_sum_B = ts_B, tie_nocov = as.integer(nocov_s))][, c("ts_A", "ts_B", "nocov_s") := NULL]
  RM <- merge(ROS[, .(dispnum, m, ccode, side_rel)], DT[, .(dispnum, onset_lo)], by = "dispnum"); RM[, year := s2_mk_year(onset_lo + m) - 1L]
  RM <- merge(RM, PV, by = c("ccode", "year"), all.x = TRUE)
  SA <- dcast(RM[, .(n = .N, S = sum(cs, na.rm = TRUE)), by = .(dispnum, m, side_rel)], dispnum + m ~ side_rel, value.var = c("n", "S"), fill = 0)
  onset_vars <- setdiff(unique(unlist(design)), S2M_DROP); stopifnot(all(onset_vars %in% names(X)))
  M <- merge(MON[tie_nocov == 0, .(dispnum, ccode, m, y = y_m, avail_A, avail_B, avail_orig, tie_sum_A, tie_sum_B)],
             X[, c("dispnum", "ccode", onset_vars), with = FALSE], by = c("dispnum", "ccode"))
  M <- merge(M, SA, by = c("dispnum", "m"))
  chk <- merge(M[, .(dispnum, m, ccode)], ROS[, .(dispnum, m, ccode, on = 1L)], by = c("dispnum", "m", "ccode"), all.x = TRUE); stopifnot(all(is.na(chk$on)))   # no participant in its own risk set
  n_zero <- M[!(S_A > 0 & S_B > 0), .N]; M <- M[S_A > 0 & S_B > 0]
  M[, `:=`(share_A_m = S_A / (S_A + S_B), share_B_m = S_B / (S_A + S_B), mean_tie_A = tie_sum_A / n_A, mean_tie_B = tie_sum_B / n_B, log_n_A = log(n_A), log_n_B = log(n_B),
           dur0 = as.numeric(m == 0), dur1_3 = as.numeric(m >= 1 & m <= 3), dur4_12 = as.numeric(m >= 4 & m <= 12))]
  base <- function(o) setdiff(design[[o]], S2M_DROP)
  DSN <- list(A = c(base("A"), "mean_tie_A", "mean_tie_B", "share_A_m", "log_n_A", "log_n_B", "dur1_3", "dur4_12"),
              B = c(base("B"), "mean_tie_B", "mean_tie_A", "share_B_m", "log_n_A", "log_n_B", "dur0", "dur1_3", "dur4_12"),
              O = c(base("O"), "mean_tie_A", "mean_tie_B", "share_A_m", "log_n_A", "log_n_B", "dur0"))
  stopifnot(!anyNA(M[, unique(unlist(DSN)), with = FALSE]), M[y == "orig" & likely != 1, .N] == 0L)
  list(M = M, DSN = DSN, n_zero = n_zero, same_checked = same_measure) }
## one monthly stage-2 fit. theta (named by target ccode) given: the joint stage 2, with bbar / bbar_none from the target side (bbar_table;
## every dispute of M must have a row); theta NULL: stage 2 alone. w_disp: dispute weights named by dispnum (bootstrap); NULL = 1.
s2_monthly_fit <- function(MD, TS = NULL, theta = NULL, w_disp = NULL, vc = TRUE, start_b = NULL, label = "monthly") {
  if (!is.null(theta)) { bbt <- bbar_table(TS, theta); stopifnot(all(unique(MD$M$dispnum) %in% bbt$dispnum)); Mb <- merge(MD$M, bbt, by = "dispnum"); des <- lapply(MD$DSN, c, "bbar", "bbar_none") } else { Mb <- MD$M; des <- MD$DSN }
  wt <- if (is.null(w_disp)) rep(1, nrow(Mb)) else unname(w_disp[as.character(Mb$dispnum)]); stopifnot(!anyNA(wt))
  f <- fit_mnl(Mb, des, label, vc = vc, w = wt, start_b = start_b, avail = mnl_avail_monthly)
  f$n_disp <- uniqueN(Mb$dispnum); f$n_A <- sum(Mb$y == "A"); f$n_B <- sum(Mb$y == "B"); f$n_O <- sum(Mb$y == "orig"); f$disp <- sort(unique(Mb$dispnum)); f }
## ---- surface tests for sweep cells (PI 2026-12-23: "the surfaces differ" is the claim the multiverse must test). Wald rows carry est = chi2,
## se = df (stage "S1NFW" / "S2W"); interaction rows are ordinary estimates. Stage 1: s1_f45 on the between-target fit (int and both Wald tests,
## by role and coal - bil). Stage 2, per option (A, B, O): blocks relational (dR, dR2, dMR), material (dM, dM2), curvature (dM2, dR2, dMR),
## interaction (dMR), whole (all five); and B - A on the whole surface, the curvature and the interaction.
S2_BLOCKS <- list(relational = c("dR", "dR2", "dMR"), material = c("dM", "dM2"), curvature = c("dM2", "dR2", "dMR"), interaction = "dMR", whole = c("dM", "dM2", "dR", "dR2", "dMR"))
s2_surface_tests <- function(f, stage = "S2W") { b <- f$b; V <- f$V; out <- list()
  wald <- function(A) { d <- drop(A %*% b); S <- A %*% V %*% t(A); drop(t(d) %*% MASS::ginv(S) %*% d) }
  mkA <- function(pos, neg = NULL, terms) { A <- matrix(0, length(terms), length(b), dimnames = list(terms, names(b)))
    for (t_ in terms) { A[t_, pos[t_]] <- 1; if (!is.null(neg)) A[t_, neg[t_]] <- -1 }; A }
  tn <- function(al) setNames(paste0(al, ":", SURF_TERMS[[al]], S2_BLOCKS$whole), S2_BLOCKS$whole)
  for (al in names(SURF_TERMS)) { tt <- tn(al); if (!all(tt %in% names(b))) next
    for (bn in names(S2_BLOCKS)) out[[length(out) + 1L]] <- data.table(stage = stage, alt = al, axis = bn, gap = NA_real_, est = wald(mkA(tt, NULL, S2_BLOCKS[[bn]])), se = length(S2_BLOCKS[[bn]])) }
  tA <- tn("A"); tB <- tn("B")
  if (all(c(tA, tB) %in% names(b))) {
    for (bn in c("whole", "curvature", "interaction")) out[[length(out) + 1L]] <- data.table(stage = stage, alt = "B-A", axis = bn, gap = NA_real_, est = wald(mkA(tB, tA, S2_BLOCKS[[bn]])), se = length(S2_BLOCKS[[bn]]))
    a <- setNames(numeric(length(b)), names(b)); a[tB["dMR"]] <- 1; a[tA["dMR"]] <- -1
    out[[length(out) + 1L]] <- data.table(stage = "S2", alt = "B-A", axis = "int", gap = NA_real_, est = sum(a * b), se = sqrt(max(drop(t(a) %*% V %*% a), 0))) }
  for (al in names(SURF_TERMS)) { t_ <- tn(al)["dMR"]; if (t_ %in% names(b)) out[[length(out) + 1L]] <- data.table(stage = "S2", alt = al, axis = "int", gap = NA_real_, est = b[[t_]], se = sqrt(V[t_, t_])) }
  rbindlist(out) }
## MD (PI 2026-12-24): the monthly stage-2 design (s2_monthly_design); given, both the joint stage 2 and the stage-2-alone fit are the main
## model's monthly MNL (design then only selects model C's cO_* terms, which MD already carries). NULL: the legacy one-shot stage 2 (R/main_table.R, R/s2_07).
joint_fe_cell <- function(D, dump, X, TS, design = S2_REF_DESIGN, fill_b = FALSE, s1t = NULL, lean = FALSE, s2alone = FALSE, MD = NULL) {   # s2alone (PI 2026-12-19): skip the stage-2-alone fit where it would repeat another model's (same stage-2 rows and design)   # fill_b: robustness, targets without a repeat-target FE get b = 0 (the mean)
  ch <- D[chosen == 1L]; NCH0 <- sort(table(ch$c2), decreasing = TRUE); REP <- names(NCH0)[NCH0 >= 2]
  s1 <- if (is.null(s1t)) s1_fit_fe(D, dump, names(NCH0)) else s1_fit_fe(D, dump, names(NCH0), terms = s1t); b1 <- coef(s1$m); keep <- !grepl("^tfe", names(b1)); V1 <- s1_vc2w(s1$m, s1$dd)
  bfe <- b1[!keep]; names(bfe) <- sub("^tfe", "", names(bfe)); bfe <- c(setNames(0, levels(s1$dd$tfe)[1]), bfe)   # the reference level actually used by the fit
  b <- bfe[names(bfe) %in% REP & is.finite(bfe)]; b <- pmin(pmax(b - mean(b), -5), 5)
  if (fill_b) { nt <- setdiff(as.character(unique(TS$ccode)), names(b)); b <- c(b, setNames(rep(0, length(nt)), nt)) }   # robustness (PI 2026-11-24): one-time / unchosen targets at the mean
  bb <- bbar_table(TS, b)   # PI 2026-12-23: every dispute kept (bbar 0 + bbar_none when the target side has no repeat target)
  if (!is.null(MD)) { F_t <- s2_monthly_fit(MD, TS, b, label = "cell_monthly"); design <- MD$DSN; NY <- c(F_t$n_A, F_t$n_B, F_t$n_O); DJS <- F_t$disp } else {
    X1 <- merge(X, bb, by = "dispnum")
    F_t <- fit_mnl(X1, lapply(design, function(v) c(v, "bbar", "bbar_none")), "cell"); NY <- c(sum(X1$y == "A"), sum(X1$y == "B"), sum(X1$y == "orig")); DJS <- sort(unique(X1$dispnum)) }
  sc <- rbind(surf_contrasts(F_t), surf_diag(F_t))[, .(stage = "S2", alt, axis, gap, est, se)]
  sc <- rbind(sc, s2_surface_tests(F_t))   # PI 2026-12-23: per-option blocks, B - A tests, interaction rows
  th <- data.table(stage = "S2", alt = c("A", "B", "O"), axis = "theta", gap = NA_real_, est = F_t$b[c("A:bbar", "B:bbar", "O:bbar")], se = sqrt(diag(F_t$V))[c("A:bbar", "B:bbar", "O:bbar")])
  tq <- tie_terms(design)   # the design's tie term per option (own-side tie; opposing-side ties come from tie_opp_terms)
  tie <- data.table(stage = "S2", alt = c("A", "B", "O"), axis = "tie_sum", gap = NA_real_, est = unname(F_t$b[tq]), se = unname(sqrt(diag(F_t$V))[tq]))
  to <- tie_opp_terms(design); seo <- sqrt(diag(F_t$V))   # opposing-side ties (main design); NA when the design has none or the term was dropped
  tie <- rbind(tie, data.table(stage = "S2", alt = c("A", "B", "O"), axis = "tie_opp", gap = NA_real_, est = unname(ifelse(is.na(to), NA_real_, F_t$b[to])), se = unname(ifelse(is.na(to), NA_real_, seo[to]))))
  nf <- NULL; TT <- paste0("tie_", dump$roles); nft <- NULL
  if (!lean) { mN <- s1_fit_nofe(D, dump); kN <- names(coef(mN)) %in% s1_terms(dump)
    VN <- s1_vc3w(mN, D)[kN, kN]; nf <- s1_contrasts(coef(mN)[kN], VN, dump$roles)[, stage := "S1NF"]   # between targets (main stage-1 comparison)
    nfd <- s1_diff_contrasts(coef(mN)[kN], VN, dump$roles); if (!is.null(nfd)) nf <- rbind(nf, nfd[, stage := "S1NF"])
    if (all(paste0("dMR_", dump$roles) %in% names(coef(mN)))) {   # PI 2026-12-23: interaction and joint surface tests (s1_f45); Wald rows est = chi2, se = df
      f45 <- s1_f45(coef(mN)[kN], VN, dump$roles)
      nf <- rbind(nf, f45[axis == "int"][, stage := "S1NF"], f45[axis %in% c("W_curv", "W_surf")][, stage := "S1NFW"])
      ## PI 2026-12-24 (audit F02): the same rows with dispute-clustered SEs (stage S1NFD; Wald rows S1NFDW, est = chi2, se = df)
      VD <- s1_vc1w(mN, D$disp)[kN, kN]; f45d <- s1_f45(coef(mN)[kN], VD, dump$roles)
      nf <- rbind(nf, f45d[!axis %in% c("W_curv", "W_surf")][, stage := "S1NFD"], f45d[axis %in% c("W_curv", "W_surf")][, stage := "S1NFDW"])
      ## PI 2026-12-24: dispute + target two-way SEs (stage S1NFC; Wald rows S1NFCW)
      VC <- s1_vc_dt(mN, D$disp, D$c2)[kN, kN]; f45c <- s1_f45(coef(mN)[kN], VC, dump$roles)
      nf <- rbind(nf, f45c[!axis %in% c("W_curv", "W_surf")][, stage := "S1NFC"], f45c[axis %in% c("W_curv", "W_surf")][, stage := "S1NFCW"])
      ## every surface coefficient by type (stage S1NFB: three-way SE; S1NFDB: dispute SE); alt = role, axis = term (dM, dM2, dR, dR2, dMR)
      bN <- coef(mN)[kN]; tn <- names(bN); rl <- sub("^.*_", "", tn); tt <- sub("_[^_]*$", "", tn)
      nf <- rbind(nf, data.table(stage = "S1NFB", alt = rl, axis = tt, gap = NA_real_, est = unname(bN), se = sqrt(pmax(diag(VN), 0))),
                      data.table(stage = "S1NFDB", alt = rl, axis = tt, gap = NA_real_, est = unname(bN), se = sqrt(pmax(diag(VD), 0)))) } }
  pw <- NULL   # PI 2026-12-24 pairwise surface comparisons (R/lib/s2_pairwise.R): stage 1 coal - bil (three-way V), stage 2 B - A, O - A, O - B (the fit's V), and
              # the six cross-stage shape tests (initiator type x joiner type; stacked dispute-level influence). Map summaries only (full maps: R/s2_monthly_main.R)
  if (!lean && exists("pairs_cross")) { if (all(paste0("dMR_", c("bil", "coal")) %in% names(coef(mN)))) pw <- s1_pairs(coef(mN)[kN], VN, dump$roles)$tests
    pw <- rbind(pw, s2_pairs(F_t)$tests)
    xs <- tryCatch(pairs_cross(mN, D, F_t, intersect(c("bil", "coal"), dump$roles))$tests, error = function(e) { message("cross-stage pairs failed: ", conditionMessage(e)); data.table(stage = "XSPW", alt = NA_character_, axis = "failed", gap = NA_real_, est = NA_real_, se = NA_real_) })
    pw <- rbind(pw, xs) }
  if (!lean && all(TT %in% names(D))) {   # robustness: between targets + the initiator-target composite tie
    mT <- s1_fit_nofe(D, dump, TT); VT <- s1_vc3w(mT, D); kT <- names(coef(mT)) %in% s1_terms(dump)
    nft <- rbind(s1_contrasts(coef(mT)[kT], VT[kT, kT], dump$roles)[, stage := "S1NFT"],
                 data.table(stage = "S1NFT", alt = dump$roles, axis = "tie", gap = NA_real_, est = coef(mT)[TT], se = sqrt(diag(VT))[TT])) }
  cc <- NULL   # model C (PI 2026-12-19): originator entry against the primary initiator - target gap, contrasts at +/- 1 (same rule as stage 1)
  if ("cO_dM" %in% design$O) { cc <- rbindlist(lapply(c("M", "R"), function(ax) rbindlist(lapply(c(1, -1), function(sg) {
      tt <- paste0("O:cO_d", ax, c("", "2")); if (!all(tt %in% names(F_t$b))) return(data.table(stage = "S2C", alt = "O", axis = ax, gap = sg, est = NA_real_, se = NA_real_))
      a <- setNames(numeric(length(F_t$b)), names(F_t$b)); a[tt[1]] <- sg; a[tt[2]] <- 1
      data.table(stage = "S2C", alt = "O", axis = ax, gap = sg, est = sum(a * F_t$b), se = sqrt(max(drop(t(a) %*% F_t$V %*% a), 0))) }))))
    td <- paste0("O:cO_", names(S1_DIAG)); cd <- if (all(td %in% names(F_t$b))) { a <- setNames(numeric(length(F_t$b)), names(F_t$b)); a[td] <- S1_DIAG
      data.table(stage = "S2C", alt = "O", axis = "MR", gap = 1, est = sum(a * F_t$b), se = sqrt(max(drop(t(a) %*% F_t$V %*% a), 0))) } else data.table(stage = "S2C", alt = "O", axis = "MR", gap = 1, est = NA_real_, se = NA_real_)
    cc <- rbind(cc, cd) }
  s2a <- if (!lean && s2alone) data.table(stage = "S2ALONE", alt = NA_character_, axis = "failed", gap = NA_real_, est = NA_real_, se = NA_real_) else NULL   # replaced below when the fit succeeds
  F_a <- if (!lean && s2alone) tryCatch(if (!is.null(MD)) s2_monthly_fit(MD, label = "cell_s2alone_monthly") else fit_mnl(X1, design, "cell_s2alone"), error = function(e) { message("stage-2 alone failed: ", conditionMessage(e)); NULL }) else NULL   # GPT G-029: keep the joint rows
  if (!is.null(F_a)) { sea <- sqrt(diag(F_a$V))
    s2a <- rbind(rbind(surf_contrasts(F_a), surf_diag(F_a))[, .(stage = "S2ALONE", alt, axis, gap, est, se)],
                 data.table(stage = "S2ALONE", alt = c("A", "B", "O"), axis = "tie_sum", gap = NA_real_, est = unname(F_a$b[tq]), se = unname(sea[tq])),
                 data.table(stage = "S2ALONE", alt = c("A", "B", "O"), axis = "tie_opp", gap = NA_real_, est = unname(ifelse(is.na(to), NA_real_, F_a$b[to])), se = unname(ifelse(is.na(to), NA_real_, sea[to]))))
    ## PI 2026-12-24: the stage-2-only model set gets the same surface tests as the joint stage 2 (S2ALONEW Wald rows; int rows S2ALONE)
    swa <- s2_surface_tests(F_a); swa[, stage := fifelse(stage == "S2W", "S2ALONEW", "S2ALONE")]; s2a <- rbind(s2a, swa)
    if (exists("s2_pairs")) s2a <- rbind(s2a, s2_pairs(F_a, "S2ALONE")$tests)   # PI 2026-12-24: within-model pairs of the stage-2-only model
    if ("cO_dM" %in% design$O) for (ax in c("M", "R")) for (sg in c(1, -1)) { tt <- paste0("O:cO_d", ax, c("", "2"))
      a <- setNames(numeric(length(F_a$b)), names(F_a$b)); if (!all(tt %in% names(a))) next; a[tt[1]] <- sg; a[tt[2]] <- 1
      s2a <- rbind(s2a, data.table(stage = "S2ALONEC", alt = "O", axis = ax, gap = sg, est = sum(a * F_a$b), se = sqrt(max(drop(t(a) %*% F_a$V %*% a), 0)))) }
    td <- paste0("O:cO_", names(S1_DIAG)); if ("cO_dM" %in% design$O && all(td %in% names(F_a$b))) { a <- setNames(numeric(length(F_a$b)), names(F_a$b)); a[td] <- S1_DIAG
      s2a <- rbind(s2a, data.table(stage = "S2ALONEC", alt = "O", axis = "MR", gap = 1, est = sum(a * F_a$b), se = sqrt(max(drop(t(a) %*% F_a$V %*% a), 0)))) } }
  out <- rbind(s1_contrasts(b1[keep], V1[keep, keep], dump$roles), s1_diff_contrasts(b1[keep], V1[keep, keep], dump$roles), nf, nft, sc, th, tie, cc, s2a, pw)
  out[, `:=`(n_s1_events = nrow(ch), n_s2_rows = F_t$n, n_s2_A = NY[1], n_s2_B = NY[2], n_s2_O = NY[3], s2_design = if (is.null(MD)) "oneshot" else "monthly")]
  setattr(out, "disp_joint", DJS)   # the joint model's disputes (all, since 2026-12-23); main_table fits stage 2 alone on these
  out
}

## ---- one two-stage bootstrap draw of a cell (as R/s2_03_joint_fe.R): dispute weights m (named by dispnum; Bayesian bootstrap, boot_weights) reweight BOTH steps;
## step 1 refits the target-FE model (reference = most-chosen target present in the draw, b = 0), bbar is rebuilt, step 2 refits with row
## weights (equal to row replication, tests/test_s2_fit.R 4). Returns a named vector of the cell's quantities (names as boot_names()).
## ---- dispute weights of the two-stage bootstrap (PI 2026-11-24: Bayesian bootstrap, Rubin 1981): each draw gives every dispute an
## Exp(1) weight scaled to mean 1 (Dirichlet weights x n), seed 123. Every dispute stays in every draw (no zero weights), so no target, joiner
## or sparse covariate cell drops out of a draw. Shared by R/s2_07_boot_cells.R, R/main_table.R and R/marginal_effects.R so all three use
## identical draws. Replaces multinomial resampling (tabulate(sample.int(...))).
boot_weights <- function(disp_all, NB) {
  stopifnot(length(disp_all) > 1L, !anyDuplicated(disp_all), NB >= 1L)
  set.seed(123)
  lapply(seq_len(NB), function(b) { g <- rexp(length(disp_all)); m <- g / mean(g); names(m) <- disp_all; m })
}
boot_names <- function(dump) { r <- dump$roles; ax <- rep(c("M", "R"), each = 2); sg <- c(1, -1)
  c(paste("S1", rep(r, each = 4), ax, sg, sep = "."), paste("S1NF", rep(r, each = 4), ax, sg, sep = "."), paste("S1NFT", rep(r, each = 4), ax, sg, sep = "."),
    paste0("S1NFT.", r, ".tie"), paste("S2", rep(c("A", "B", "O"), each = 4), ax, sg, sep = "."),
    "A:bbar", "B:bbar", "O:bbar", "A:tie_sum_A", "B:tie_sum_B", "O:tie_sum_A", "A:tie_opp", "B:tie_opp", "O:tie_opp") }
joint_fe_draw <- function(D, dump, X, TS, m, ref_order, design = S2_REF_DESIGN, fill_b = FALSE, s1t = NULL, lean = FALSE) {   # s1t, lean: as joint_fe_cell (lean: S1NF / S1NFT quantities NA)
  ch <- D[chosen == 1L]; NCH <- table(ch$c2); REP <- names(NCH)[NCH >= 2]   # repeat targets of the full sample (as R/s2_03)
  Db <- copy(D); Db[, w := w * m[as.character(disp)]]; Db <- Db[w > 0]
  s1 <- if (is.null(s1t)) s1_fit_fe(Db, dump, ref_order) else s1_fit_fe(Db, dump, ref_order, terms = s1t); bb <- coef(s1$m); be <- bb[grepl("^tfe", names(bb))]; names(be) <- sub("^tfe", "", names(be))
  refb <- setdiff(intersect(ref_order, as.character(unique(Db[chosen == 1L, c2]))), names(be))[1]; be <- c(setNames(0, refb), be)
  c1 <- s1_contrasts(bb[!grepl("^tfe", names(bb))], NULL, dump$roles)
  vN <- NULL; TT <- paste0("tie_", dump$roles); vT <- NULL   # lean: no between-target quantities (NA in the output; paste() of empty vectors would still make one name)
  if (!lean) { mN <- s1_fit_nofe(Db, dump); kN <- names(coef(mN)) %in% s1_terms(dump); cN <- s1_contrasts(coef(mN)[kN], NULL, dump$roles)
    vN <- setNames(cN$est, paste("S1NF", cN$alt, cN$axis, cN$gap, sep = ".")) }
  if (!lean && all(TT %in% names(Db))) { mT <- s1_fit_nofe(Db, dump, TT); kT <- names(coef(mT)) %in% s1_terms(dump); cT <- s1_contrasts(coef(mT)[kT], NULL, dump$roles)
    vT <- c(setNames(cT$est, paste("S1NFT", cT$alt, cT$axis, cT$gap, sep = ".")), setNames(coef(mT)[TT], paste0("S1NFT.", dump$roles, ".tie"))) }
  b <- be[names(be) %in% REP & is.finite(be)]; b <- pmin(pmax(b - mean(b), -5), 5)
  if (fill_b) { nt <- setdiff(as.character(unique(TS$ccode)), names(b)); b <- c(b, setNames(rep(0, length(nt)), nt)) }
  bbt <- bbar_table(TS, b)
  Xb <- merge(X, bbt, by = "dispnum"); wt <- m[as.character(Xb$dispnum)]; Xb <- Xb[wt > 0]; wt <- wt[wt > 0]
  ft <- fit_mnl(Xb, lapply(design, function(v) c(v, "bbar", "bbar_none")), "boot", vc = FALSE, w = as.numeric(wt))
  if (!"A:bbar" %in% names(ft$b)) stop("bbar dropped by the separation rule in this draw")
  sc <- surf_contrasts(ft)
  v <- c(setNames(c1$est, paste("S1", c1$alt, c1$axis, c1$gap, sep = ".")), vN, vT, setNames(sc$est, paste("S2", sc$alt, sc$axis, sc$gap, sep = ".")),
         ft$b[c("A:bbar", "B:bbar", "O:bbar")], setNames(ft$b[tie_terms(design)], c("A:tie_sum_A", "B:tie_sum_B", "O:tie_sum_A")),   # tie labels kept; value = the design's own-side tie term
         setNames(unname(ft$b[tie_opp_terms(design)]), c("A:tie_opp", "B:tie_opp", "O:tie_opp")))   # opposing-side ties (NA without them)
  bn <- boot_names(dump); setNames(v[bn], bn)   # a dropped term gives NA for that quantity only, never a misnamed draw (recheck P2)
}

## base build of one window x sample (measure-independent parts), from an R/s2_01_build_riskset.R output folder
s2_base <- function(build_dir) {
  META <- readRDS(file.path(build_dir, "s2_meta.rds")); W <- as.integer(META$window)
  ONE <- as.data.table(readRDS(file.path(build_dir, sprintf("s2_oneshot_w%d.rds", W))))
  w0 <- W; CL <- as.data.table(readRDS(file.path(build_dir, "s2_classification_w0_6.rds")))[W == w0]   # (audit P2: `W == W` filtered nothing)
  X <- ONE[in_ref == TRUE]; for (v in names(X)) if (is.logical(X[[v]])) X[, (v) := as.numeric(get(v))]
  ## PI 2026-11-25: originator entry is available only to likely-tier candidates (mnl_avail). A dispute whose observed originator is outside the
  ## likely tier cannot be fitted under that mask; it is dropped and reported (all MIDs w1: dispute 220, 1870, US). None in the fatal sample.
  bad_o <- if (W >= 1L) sort(unique(X[y == "orig" & likely != 1, dispnum])) else integer(0)
  if (length(bad_o)) { message(sprintf("s2_base: dropping %d dispute(s) with an observed originator outside the likely tier: %s", length(bad_o), paste(bad_o, collapse = " ")))
    X <- X[!dispnum %in% bad_o] }
  ROS <- as.data.table(readRDS(file.path(build_dir, "s2_rosters_carry.rds")))
  E <- as.data.table(readRDS(file.path(build_dir, "s2_main_edges.rds")))
  list(dir = build_dir, meta = META, window = W, X = X, dropped_unlikely_orig = bad_o, SI = readRDS(file.path(build_dir, "s2_surface_inputs.rds")), row0 = ONE[, .(dispnum, ccode, onset_year)],
       R0 = ROS[m == 0L], cover = if (!is.null(META$cover)) sort(META$cover) else { warning("build predates META$cover; using main-edge years"); sort(unique(E$year)) }, TS = CL[baseline == TRUE & side_rel == "B", .(dispnum, ccode)], main_edges = E)
}

## ---- provenance (GPT P1-2): an output folder is bound to the contents of its code and inputs. fingerprint.tsv lists (role, file, md5);
## on a rerun every listed role must have the same md5 (new roles may be added, e.g. more positions files), otherwise the run stops.
s2_fingerprint_check <- function(out, files) {   # files: named character vector, names = role, values = paths
  stopifnot(length(files) > 0, !anyDuplicated(names(files)), all(file.exists(files)))
  cur <- data.table(role = names(files), file = unname(files), md5 = unname(tools::md5sum(files)))
  f <- file.path(out, "fingerprint.tsv")
  if (!file.exists(f) && length(setdiff(list.files(out), c("s2_sweep.log", "s2_boot.log")))) stop(out, " holds outputs but no fingerprint (made before provenance checks); use a new output folder")
  if (file.exists(f)) { old <- fread(f, sep = "\t"); m <- merge(old, cur, by = "role", suffixes = c("_old", "_new"))
    bad <- m[md5_old != md5_new]
    if (nrow(bad)) stop(sprintf("%s was produced from different code or inputs (%s); use a new output folder", out, paste(head(bad$role, 5), collapse = ", ")))
    cur <- unique(rbind(old, cur[!role %in% old$role]), by = "role") }
  fwrite(cur, paste0(f, ".tmp"), sep = "\t"); if (!file.rename(paste0(f, ".tmp"), f)) stop("could not write ", f)
  invisible(cur)
}
s2_code_files <- function(rd) c(lib_s2 = file.path(rd, "lib", "s2.R"), lib_s2_fit = file.path(rd, "lib", "s2_fit.R"), lib_sry = file.path(rd, "lib", "sry.R"), lib_s2_cell = file.path(rd, "lib", "s2_cell.R"), lib_s2_pairwise = file.path(rd, "lib", "s2_pairwise.R"), lib_s2_positions = file.path(rd, "lib", "s2_positions.R"), lib_grid = file.path(rd, "lib", "grid.R"))   # grid.R rebuilds grid ties at run time (audit 2026-11-24)
s2_build_files <- function(bd, tag) { f <- sort(list.files(bd, pattern = "\\.rds$", full.names = TRUE)); setNames(f, paste0(tag, ":", basename(f))) }
s2_write_atomic <- function(x, f) { fwrite(x, paste0(f, ".tmp")); if (!file.rename(paste0(f, ".tmp"), f)) stop("could not write ", f) }
