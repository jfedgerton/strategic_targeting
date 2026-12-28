## bayes/realized/realized_tests.R -- tests for the realized (absolute-terms) hypotheses H1c and H2d (PI Dec 28 2026).
## For each role: the share of realized choices against a weaker opponent (strength gap > 0) and a less embedded opponent (embeddedness
## gap > 0); gaps are attacker - target (stage 1) and joiner - side fought (stage 2), signs on the raw scale.
##   Q1 share vs 0.5          95% interval and one-sided p from a war-clustered bootstrap (resample disputes, B = 2000)
##   Q2 role differences      permutation of role labels at the war level (whole disputes' label vectors swapped among disputes of
##                            equal size, 2000 permutations), two-sided p
##   Q3 availability          expected share if the opponent were drawn at random from the options actually available:
##                            stage 1, the sampled alternatives of the chosen mode (the 19 or fewer non-chosen sampled targets, a
##                            uniform sample of the full set); stage 2, a random side among the sides open that month (A and B pooled)
##   Q4 posterior predictive  expected share under Bayes rung 2c: stage 1 the choice probabilities of the chosen mode's targets within the
##                            stratum from the fixed part (X1 b1 + off1; the sender effect cancels, the target-era and AME terms are not in
##                            the saved draws, so they are left out), stage 2 P(join A | join a side) from aA, aB, gA, gB (the common
##                            sender and dispute terms cancel); 400 draws
## Usage (repo root, Roar): Rscript bayes/realized/realized_tests.R ; writes bayes/realized/realized_tests.csv and prints a summary.
suppressPackageStartupMessages(library(data.table))
set.seed(123); NB <- 2000L; NP <- 2000L; ND <- 400L
OUT <- "bayes/realized"; dir.create(OUT, showWarnings = FALSE)

## ---- stage 1 -------------------------------------------------------------------------------------------------------------------
E1 <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(E1$X)
X[, row := .I]
W <- X[grepl("^e", sid) & alt > 0L]                        # war strata, target rows (alt 1 = solo, 2 = coalition)
ch <- W[chosen == 1L]; stopifnot(nrow(ch) == 539L, ch[, .N, by = sid][, all(N == 1L)])
gap <- function(d) d[, `:=`(gM = fifelse(alt == 1L, dM_bil, dM_coal), gR = fifelse(alt == 1L, dR_bil, dR_coal))]
gap(W); gap(ch)
S1 <- ch[, .(sid, clus, role = fifelse(alt == 1L, "Solo", "Coalition"), weak = as.numeric(gM > 0), lessemb = as.numeric(gR > 0))]
## availability: non-chosen sampled alternatives of the chosen mode
av1 <- merge(W[chosen == 0L, .(sid, alt, gM, gR)], ch[, .(sid, alt)], by = c("sid", "alt"))[, .(av_weak = mean(gM > 0), av_lessemb = mean(gR > 0), n_alt = .N), by = sid]
S1 <- merge(S1, av1, by = "sid", all.x = TRUE); stopifnot(!anyNA(S1$av_weak))
cat(sprintf("stage 1: %d war decisions (%d coalition), %d disputes; median sampled alternatives %d\n", nrow(S1), sum(S1$role == "Coalition"),
            uniqueN(S1$clus), as.integer(median(S1$n_alt))))
## posterior predictive (fixed part of rung 2c)
S <- readRDS("bayes/out_rung2b_fmid/rung0_standata.rds"); sd_ <- S$sd
stopifnot(nrow(sd_$X1) == nrow(X), identical(S$ids$s1_c1, as.integer(X$c1)), identical(S$ids$s1_c2, as.integer(X$c2)))
D <- as.data.table(readRDS("bayes/out_rung2b_fmid/rung2c_draws.rds")); stopifnot(nrow(D) >= ND)
di <- sort(sample.int(nrow(D), ND)); B1 <- as.matrix(D[di, paste0("b1[", seq_len(sd_$K1), "]"), with = FALSE])
ETA <- as.matrix(sd_$X1) %*% t(B1) + sd_$off1                 # rows x draws
wr <- W$row; wsid <- W$sid; walt <- W$alt
cm <- ch[, .(sid, alt_ch = alt)]; keep <- walt == cm$alt_ch[match(wsid, cm$sid)]    # targets of the chosen mode only
wr <- wr[keep]; wsid <- wsid[keep]; wM <- W$gM[keep] > 0; wR <- W$gR[keep] > 0
pp1 <- sapply(seq_len(ND), function(k) { e <- ETA[wr, k]; dt <- data.table(sid = wsid, e = e, M = wM, R = wR)
  dt[, p := exp(e - max(e)) / sum(exp(e - max(e))), by = sid][, .(pw = sum(p * M), pr = sum(p * R)), by = sid] }, simplify = FALSE)
PP1 <- rbindlist(lapply(seq_len(ND), function(k) merge(pp1[[k]], S1[, .(sid, role)], by = "sid")[, .(draw = k, pw = mean(pw), pr = mean(pr)), by = role]))

## ---- stage 2 -------------------------------------------------------------------------------------------------------------------
F <- readRDS("bayes/out_fp_fmid/rung0_standata.rds"); stopifnot(!is.null(F$f2_center), !is.null(F$f2_scale))
same <- isTRUE(all.equal(F$sd$ZA, sd_$ZA, check.attributes = FALSE)) && isTRUE(all.equal(F$sd$ZB, sd_$ZB, check.attributes = FALSE)) &&
  identical(as.integer(F$sd$y2), as.integer(sd_$y2))
cat("stage-2 design identical across the two exports:", same, "\n"); stopifnot(same)
raw <- function(al, nm) { Z <- sd_[[paste0("Z", al)]]; cols <- S$cols2[[al]]; j <- match(nm, cols); stopifnot(!is.na(j), nm %in% names(F$f2_center))
  Z[, j] * F$f2_scale[[nm]] + F$f2_center[[nm]] }
pre <- function(al) { x <- grep("dM$", S$cols2[[al]], value = TRUE); x <- x[!grepl("dM2$", x)]; stopifnot(length(x) == 1L); sub("dM$", "", x) }
gAM <- raw("A", paste0(pre("A"), "dM")); gAR <- raw("A", paste0(pre("A"), "dR"))     # joining A: joiner - side B
gBM <- raw("B", paste0(pre("B"), "dM")); gBR <- raw("B", paste0(pre("B"), "dR"))     # joining B: joiner - side A
gOM <- raw("O", paste0(pre("O"), "dM")); gOR <- raw("O", paste0(pre("O"), "dR"))     # co-originating: joiner - side B
y2 <- sd_$y2; disp <- S$ids$s2_disp
J <- data.table(i = which(y2 > 0L))[, `:=`(y = y2[i], clus = paste0("d", disp[i]))]
J[, role := c("Attacker-side", "Defender-side", "Co-originator")[y]]
J[, weak := fifelse(y == 1L, gAM[i] > 0, fifelse(y == 2L, gBM[i] > 0, gOM[i] > 0)) * 1]
J[, lessemb := fifelse(y == 1L, gAR[i] > 0, fifelse(y == 2L, gBR[i] > 0, gOR[i] > 0)) * 1]
J[, both := sd_$avA[i] == 1L & sd_$avB[i] == 1L]
J[y %in% 1:2 & both == TRUE, `:=`(av_weak = 0.5 * ((gAM[i] > 0) + (gBM[i] > 0)), av_lessemb = 0.5 * ((gAR[i] > 0) + (gBR[i] > 0)))]
cat(sprintf("stage 2: %d joins (A %d, B %d, O %d), %d disputes; side choice open on %d A/B joins\n", nrow(J), sum(J$y == 1), sum(J$y == 2),
            sum(J$y == 3), uniqueN(J$clus), J[y %in% 1:2, sum(both)]))
GA <- as.matrix(D[di, grep("^gA\\[", names(D), value = TRUE), with = FALSE]); GB <- as.matrix(D[di, grep("^gB\\[", names(D), value = TRUE), with = FALSE])
stopifnot(ncol(GA) == ncol(sd_$ZA), ncol(GB) == ncol(sd_$ZB), all(c("aA", "aB") %in% names(D)))
ii <- J[y %in% 1:2 & both == TRUE, i]
UA <- as.matrix(sd_$ZA[ii, , drop = FALSE]) %*% t(GA) + matrix(D$aA[di], length(ii), ND, byrow = TRUE)
UB <- as.matrix(sd_$ZB[ii, , drop = FALSE]) %*% t(GB) + matrix(D$aB[di], length(ii), ND, byrow = TRUE)
PA <- 1 / (1 + exp(UB - UA))
PP2 <- data.table(draw = seq_len(ND), pw = colMeans(PA * (gAM[ii] > 0) + (1 - PA) * (gBM[ii] > 0)), pr = colMeans(PA * (gAR[ii] > 0) + (1 - PA) * (gBR[ii] > 0)))

## ---- tests --------------------------------------------------------------------------------------------------------------------------
cboot <- function(d, f) { cl <- unique(d$clus); sp <- split(seq_len(nrow(d)), d$clus)
  replicate(NB, { s <- sample(cl, length(cl), replace = TRUE); f(d[unlist(sp[s])]) }) }
perm <- function(d, a, b, v) {   # roles a vs b; swap whole disputes' label vectors among disputes of equal size
  d <- d[role %in% c(a, b)]; obs <- d[role == a, mean(get(v))] - d[role == b, mean(get(v))]
  sz <- d[, .N, by = clus]; d <- merge(d, sz, by = "clus"); setorder(d, N, clus)
  labs <- split(d$role, d$clus); grp <- split(names(labs), sz$N[match(names(labs), sz$clus)])
  null <- replicate(NP, { L <- labs; for (g in grp) if (length(g) > 1L) L[g] <- labs[sample(g)]; r <- unlist(L[unique(d$clus)])
    mean(d[[v]][r == a]) - mean(d[[v]][r == b]) })
  c(diff = obs, p = mean(abs(null) >= abs(obs) - 1e-12)) }
res <- list()
add <- function(stage, rname, v, d, avcol, ppv) {
  x <- d[d$role == rname]; est <- mean(x[[v]]); bs <- cboot(x, function(z) mean(z[[v]]))
  av <- if (!is.null(avcol) && avcol %in% names(x) && any(!is.na(x[[avcol]]))) mean(x[[avcol]], na.rm = TRUE) else NA_real_
  res[[length(res) + 1L]] <<- data.table(stage, role = rname, measure = v, n = nrow(x), n_disp = uniqueN(x$clus), share = est,
    lo = quantile(bs, .025), hi = quantile(bs, .975), p_vs_half = mean(bs <= 0.5), avail = av,
    pp = if (is.null(ppv)) NA_real_ else mean(ppv), pp_lo = if (is.null(ppv)) NA_real_ else quantile(ppv, .025),
    pp_hi = if (is.null(ppv)) NA_real_ else quantile(ppv, .975)) }
for (r in c("Solo", "Coalition")) for (v in c("weak", "lessemb"))
  add("1", r, v, S1, paste0("av_", v), PP1[role == r][[if (v == "weak") "pw" else "pr"]])
for (r in c("Attacker-side", "Defender-side", "Co-originator")) for (v in c("weak", "lessemb")) add("2", r, v, J, paste0("av_", v), NULL)
J[, role2 := fifelse(y %in% 1:2, "A and B pooled", NA_character_)]
JP <- J[!is.na(role2)][, role := role2]
for (v in c("weak", "lessemb")) add("2", "A and B pooled", v, JP, paste0("av_", v), PP2[[if (v == "weak") "pw" else "pr"]])
R <- rbindlist(res)
PR <- rbindlist(list(
  data.table(stage = "1", pair = "Coalition - Solo", measure = c("weak", "lessemb"), t(sapply(c("weak", "lessemb"), function(v) perm(S1, "Coalition", "Solo", v)))),
  rbindlist(lapply(list(c("Defender-side", "Attacker-side"), c("Co-originator", "Attacker-side"), c("Co-originator", "Defender-side")), function(pr)
    data.table(stage = "2", pair = paste(pr[1], "-", pr[2]), measure = c("weak", "lessemb"), t(sapply(c("weak", "lessemb"), function(v) perm(J, pr[1], pr[2], v))))))))
fwrite(R, file.path(OUT, "realized_tests.csv")); fwrite(PR, file.path(OUT, "realized_perm.csv"))
options(width = 200); print(R[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); print(PR[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("REALIZED_TESTS_DONE\n")
