## bayes/realized/realized_gaps.R -- mean realized gaps by role (PI Dec 28 2026: "mean distance in material and relational, not just up
## or down"). Same frames and gap coding as realized_tests.R: stage 1 gap = attacker - target (chosen mode's alternatives),
## stage 2 gap = joiner - side fought. Reported per role: mean signed gap, mean absolute gap, and (stage 1, and stage-2 A/B joins with
## both sides open) the same for the options available, with war-clustered bootstrap 95% CIs (2000 draws, seed 123).
## Units: raw (as the model's gap variables) and per SD of the gap over all stage-1 alternatives (the ABM's units are per SD of the
## state-level variable, so compare signs and relative sizes, not levels).
suppressMessages(library(data.table)); set.seed(123); NB <- 2000L
E1 <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(E1$X)
W <- X[grepl("^e", sid) & alt > 0L]
W[, `:=`(gM = fifelse(alt == 1L, dM_bil, dM_coal), gR = fifelse(alt == 1L, dR_bil, dR_coal))]
ch <- W[chosen == 1L]; stopifnot(nrow(ch) == 539L, ch[, .N, by = sid][, all(N == 1L)])
sM <- sd(W$gM); sR <- sd(W$gR); stopifnot(sM > 0, sR > 0)
cat(sprintf("SD of gaps over all stage-1 alternatives: material %.3f, relational %.3f\n", sM, sR))
av <- merge(W[chosen == 0L, .(sid, alt, gM, gR)], ch[, .(sid, alt)], by = c("sid", "alt"))[,
  .(aM = mean(gM), aR = mean(gR), aAM = mean(abs(gM)), aAR = mean(abs(gR))), by = sid]
S1 <- merge(ch[, .(sid, clus, role = fifelse(alt == 1L, "Solo", "Coalition"), gM, gR)], av, by = "sid"); stopifnot(nrow(S1) == 539L)
cboot <- function(d, f) { cl <- unique(d$clus); sp <- split(seq_len(nrow(d)), d$clus)
  replicate(NB, { s <- sample(cl, length(cl), TRUE); f(d[unlist(sp[as.character(s)], use.names = FALSE)]) }) }
row_ <- function(stage, role, what, d, f) { e <- f(d); b <- cboot(d, f)
  data.table(stage, role, what, n = nrow(d), est = e, lo = quantile(b, .025), hi = quantile(b, .975)) }
out <- list()
for (r in c("Solo", "Coalition")) { d <- S1[role == r]
  out[[length(out) + 1]] <- rbind(
    row_(1, r, "material: realized mean gap", d, function(z) mean(z$gM)),
    row_(1, r, "material: available mean gap", d, function(z) mean(z$aM)),
    row_(1, r, "material: realized - available", d, function(z) mean(z$gM - z$aM)),
    row_(1, r, "material: realized mean |gap|", d, function(z) mean(abs(z$gM))),
    row_(1, r, "material: available mean |gap|", d, function(z) mean(z$aAM)),
    row_(1, r, "relational: realized mean gap", d, function(z) mean(z$gR)),
    row_(1, r, "relational: available mean gap", d, function(z) mean(z$aR)),
    row_(1, r, "relational: realized - available", d, function(z) mean(z$gR - z$aR)),
    row_(1, r, "relational: realized mean |gap|", d, function(z) mean(abs(z$gR))),
    row_(1, r, "relational: available mean |gap|", d, function(z) mean(z$aAR))) }
## stage 2 (same reconstruction as realized_tests.R)
S <- readRDS("bayes/out_rung2b_fmid/rung0_standata.rds"); sd_ <- S$sd
F <- readRDS("bayes/out_fp_fmid/rung0_standata.rds"); stopifnot(!is.null(F$f2_center), !is.null(F$f2_scale))
stopifnot(isTRUE(all.equal(F$sd$ZA, sd_$ZA, check.attributes = FALSE)), identical(as.integer(F$sd$y2), as.integer(sd_$y2)))
raw <- function(al, nm) { Z <- sd_[[paste0("Z", al)]]; j <- match(nm, S$cols2[[al]]); stopifnot(!is.na(j), nm %in% names(F$f2_center))
  Z[, j] * F$f2_scale[[nm]] + F$f2_center[[nm]] }
pre <- function(al) { x <- grep("dM$", S$cols2[[al]], value = TRUE); x <- x[!grepl("dM2$", x)]; stopifnot(length(x) == 1L); sub("dM$", "", x) }
gAM <- raw("A", paste0(pre("A"), "dM")); gAR <- raw("A", paste0(pre("A"), "dR"))
gBM <- raw("B", paste0(pre("B"), "dM")); gBR <- raw("B", paste0(pre("B"), "dR"))
gOM <- raw("O", paste0(pre("O"), "dM")); gOR <- raw("O", paste0(pre("O"), "dR"))
y2 <- sd_$y2; disp <- S$ids$s2_disp
J <- data.table(i = which(y2 > 0L))[, `:=`(y = y2[i], clus = paste0("d", disp[i]))]
J[, role := c("Attacker-side", "Defender-side", "Co-originator")[y]]
J[, gM := fifelse(y == 1L, gAM[i], fifelse(y == 2L, gBM[i], gOM[i]))][, gR := fifelse(y == 1L, gAR[i], fifelse(y == 2L, gBR[i], gOR[i]))]
J[, both := sd_$avA[i] == 1L & sd_$avB[i] == 1L]
J[y %in% 1:2 & both == TRUE, `:=`(oM = fifelse(y == 1L, gBM[i], gAM[i]), oR = fifelse(y == 1L, gBR[i], gAR[i]))]   # the side not joined
for (r in c("Attacker-side", "Defender-side", "Co-originator")) { d <- J[role == r]
  out[[length(out) + 1]] <- rbind(
    row_(2, r, "material: realized mean gap", d, function(z) mean(z$gM)),
    row_(2, r, "material: realized mean |gap|", d, function(z) mean(abs(z$gM))),
    row_(2, r, "relational: realized mean gap", d, function(z) mean(z$gR)),
    row_(2, r, "relational: realized mean |gap|", d, function(z) mean(abs(z$gR)))) }
d <- J[y %in% 1:2 & both == TRUE]
out[[length(out) + 1]] <- rbind(
  row_(2, "A and B pooled", "material: realized mean gap", d, function(z) mean(z$gM)),
  row_(2, "A and B pooled", "material: available mean gap", d, function(z) mean((z$gM + z$oM) / 2)),
  row_(2, "A and B pooled", "relational: realized mean gap", d, function(z) mean(z$gR)),
  row_(2, "A and B pooled", "relational: available mean gap", d, function(z) mean((z$gR + z$oR) / 2)),
  row_(2, "A and B, both sides open", "material: joined - not joined", d, function(z) mean(z$gM - z$oM)),
  row_(2, "A and B, both sides open", "relational: joined - not joined", d, function(z) mean(z$gR - z$oR)))
R <- rbindlist(out)
R[grepl("^material", what), `:=`(est_sd = est / sM, lo_sd = lo / sM, hi_sd = hi / sM)]
R[grepl("^relational", what), `:=`(est_sd = est / sR, lo_sd = lo / sR, hi_sd = hi / sR)]
fwrite(R, "bayes/realized/realized_gaps.csv")
print(R[, .(stage, role, what, n, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), est_sd = round(est_sd, 2))], nrows = 200)
