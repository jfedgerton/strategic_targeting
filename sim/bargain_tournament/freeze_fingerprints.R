## sim/bargain_tournament/freeze_fingerprints.R -- freeze the bargaining-ABM tournament's targets from the paper's CURRENT main frame
## (PI-approved plan "Failed-bargain ABM tournament against the paper's frozen fingerprints", Dec 27 2026).
## Main frame: staying-out stage 1 (co-starter weights 1/n, config/settled.R; rivalry on) + monthly stage 2, fatal MIDs, window 1, BOOKraw main measure.
## Inputs (made by bayes/export_rung0.R, Dec 27 evening version, which also saves the stage-2 fit's b and V):
##   <in>/s1/s1_stayout_f45.csv   stage-1 contrasts with three-way clustered SEs (R/s1_stayout.R)
##   <in>/s1_export.rds           stage-1 sampled design (chosen rows, gaps) for the realized-gap pattern
##   <in>/rung0_standata.rds      $f2_b, $f2_V: full stage-2 fit (two-way clustered V)
## Fingerprints = the frozen hypotheses of docs/consistency_directions.md (H1-H7, incl. H3d/H3e) + the core coalition-bilateral material
## contrast + the coalition-war share + the realized-gap pattern of chosen targets. Signs as frozen there; nothing is added after a run.
## Usage (repo root): Rscript sim/bargain_tournament/freeze_fingerprints.R --in=bayes/out_fp_fmid --out=sim/bargain_tournament/fingerprints.json
suppressPackageStartupMessages({ library(data.table) }); HAS_JSON <- requireNamespace("jsonlite", quietly = TRUE)
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
IN <- opt("in"); OUT <- opt("out"); stopifnot(!is.null(IN), !is.null(OUT))
source("config/settled.R")
F45 <- fread(file.path(IN, "s1", "s1_stayout_f45.csv")); E1 <- readRDS(file.path(IN, "s1_export.rds"))
stopifnot(identical(E1$opts$costart_weight, SETTLED$costart_weight))   # fingerprints only from the settled main frame
local({ x <- as.data.table(E1$X)[grepl("^e", sid) & chosen == 1L & alt > 0L]; check_main_weights(x$wt, x$clus, "fingerprints source") }); S <- readRDS(file.path(IN, "rung0_standata.rds"))
stopifnot(!is.null(S$f2_b), !is.null(S$f2_V), all(c("alt", "axis", "gap", "est", "se") %in% names(F45)))
cat("f45 columns:", paste(names(F45), collapse = " "), "\n")

## ---- stage 1: from the f45 table (three-way clustered SE = the main inference) --------------------------------------------------------
## Dec 28 fix: f45 holds M-1 but not M+1 (S1_F45 points), so a missing point is built from the coefficients and the same three-way clustered
## V (s1_stayout_coef.csv / s1_stayout_vcov.csv, written by R/s1_stayout.R). Checked: the rebuilt value equals f45 at every point f45 has.
CF <- fread(file.path(IN, "s1", "s1_stayout_coef.csv")); VC <- fread(file.path(IN, "s1", "s1_stayout_vcov.csv"))
B1 <- setNames(CF$est, CF$term); V1 <- as.matrix(VC[, -1]); dimnames(V1) <- list(VC$term, VC$term); stopifnot(identical(colnames(V1), names(B1)))
s1_build <- function(alt_, axis_, gap_) { pos <- sub("-bil$", "", alt_); dif <- grepl("-bil$", alt_)
  dm <- switch(axis_, M = gap_, R = 0, MR = -gap_); dr <- switch(axis_, M = 0, R = gap_, MR = gap_)   # MR = the diagonal (dM -1, dR +1)
  w <- c(dM = dm, dM2 = dm^2, dR = dr, dR2 = dr^2, dMR = dm * dr); a <- setNames(numeric(length(B1)), names(B1))
  a[paste0(names(w), "_", pos)] <- w; if (dif) a[paste0(names(w), "_bil")] <- a[paste0(names(w), "_bil")] - w
  c(est = sum(a * B1), se = sqrt(max(drop(t(a) %*% V1 %*% a), 0))) }
for (i in seq_len(nrow(F45))) if (F45$axis[i] %in% c("M", "R", "MR") && is.finite(F45$gap[i])) {
  rb <- s1_build(F45$alt[i], F45$axis[i], F45$gap[i]); stopifnot(abs(rb[["est"]] - F45$est[i]) < 1e-6, abs(rb[["se"]] - F45$se[i]) < 1e-6) }
cat("s1_build reproduces every f45 point\n")
s1 <- function(alt_, axis_, gap_) { r <- F45[alt == alt_ & axis == axis_ & abs(gap - gap_) < 1e-9]; stopifnot(nrow(r) <= 1L)
  if (nrow(r) == 1L) c(est = r$est, se = r$se) else { cat(sprintf("  %s %s %+d not in f45: built from coef + V\n", alt_, axis_, gap_)); s1_build(alt_, axis_, gap_) } }
## H3c is the coalition - bilateral difference at R-1
## Dec 28: fingerprints = the PI's Dec 27 hypotheses (docs/main_hypotheses.md), replacing the Dec 19 H1-H7. Signs as stated there.
FP <- list(
  H2_M   = list(label = "Coalitions choose stronger targets than solo initiators (M-1)", quantity = "S1.coal-bil.M.-1", v = s1("coal-bil", "M", -1), sign = "positive"),
  H2_R   = list(label = "Coalitions choose less embedded targets than solo initiators (R+1)", quantity = "S1.coal-bil.R.1", v = s1("coal-bil", "R", 1), sign = "positive"),
  H2_D   = list(label = "Most of all where both hold (diagonal)", quantity = "S1.coal-bil.MR.1", v = s1("coal-bil", "MR", 1), sign = "positive"))
W <- F45[alt == "coal-bil" & axis == "W_surf"]; stopifnot(nrow(W) == 1L)
WALD <- list(H1_coal_solo = list(label = "Coalition and solo surfaces differ (joint Wald, 5 terms, three-way clustered)", stat = W$est, p = W$p))
cat(sprintf("H1 coal vs solo Wald %.2f p %.3g\n", W$est, W$p))

## ---- stage 2: from the full fit's b and V (two-way clustered) --------------------------------------------------------------------------
b <- S$f2_b; V <- S$f2_V; nm <- names(b)
lin <- function(w) { i <- match(names(w), nm); stopifnot(!anyNA(i)); a <- numeric(length(b)); a[i] <- w; c(est = sum(a * b), se = sqrt(max(drop(t(a) %*% V %*% a), 0))) }
## surface coefficient names per option (SURF_TERMS convention: al:<prefix>dM, dM2, dR, dR2, dMR)
pre <- function(al) { x <- grep(paste0("^", al, ":.*dM$"), nm, value = TRUE); x <- x[!grepl("dM2$", x)]; stopifnot(length(x) == 1L); sub("dM$", "", x) }
pt <- function(al, dm, dr) { p <- pre(al); lin(setNames(c(dm, dm^2, dr, dr^2, dm * dr), paste0(p, c("dM", "dM2", "dR", "dR2", "dMR")))) }
tie <- function(al, side) { x <- paste0(al, ":mean_tie_", side); stopifnot(x %in% nm); lin(setNames(1, x)) }
cat("stage-2 surface prefixes:", pre("A"), pre("B"), pre("O"), "\n")
## stage-2 gaps are joiner - opponent: M-1 = opponent stronger, R-1 = opponent more embedded, (+1,+1) = opponent weaker and less embedded
FP <- c(FP, list(
  H3_MA = list(label = "Attacker-side joiners side with the stronger side (opponent stronger at M-1 avoided)", quantity = "S2.A.M.-1", v = pt("A", -1, 0), sign = "negative"),
  H3_MB = list(label = "Defender-side joiners side with the stronger side (M-1)", quantity = "S2.B.M.-1", v = pt("B", -1, 0), sign = "negative"),
  H3_RA = list(label = "Attacker-side joiners side with the more embedded side (opponent more embedded at R-1 avoided)", quantity = "S2.A.R.-1", v = pt("A", 0, -1), sign = "negative"),
  H3_RB = list(label = "Defender-side joiners side with the more embedded side (R-1)", quantity = "S2.B.R.-1", v = pt("B", 0, -1), sign = "negative"),
  H3_DA = list(label = "Most of all where both combine: attacker-side joiners favour a weaker, less embedded opponent (+1,+1)", quantity = "S2.A.MR.1", v = pt("A", 1, 1), sign = "positive"),
  H3_DB = list(label = "Most of all where both combine: defender-side joiners (+1,+1)", quantity = "S2.B.MR.1", v = pt("B", 1, 1), sign = "positive"),
  H3_MO = list(label = "Co-originators side with the stronger side (M-1)", quantity = "S2.O.M.-1", v = pt("O", -1, 0), sign = "negative"),
  H3_RO = list(label = "Co-originators side with the more embedded side (R-1)", quantity = "S2.O.R.-1", v = pt("O", 0, -1), sign = "negative"),
  H3_DO = list(label = "Most of all where both combine: co-originators (+1,+1)", quantity = "S2.O.MR.1", v = pt("O", 1, 1), sign = "positive"),
  H3_TO = list(label = "Co-originators side with the better-tied side (tie to the attacker)", quantity = "S2.O.tie_to_attacker", v = tie("O", "A"), sign = "positive"),
  H3_TA = list(label = "Attacker-side joiners side with the better-tied side (own tie)", quantity = "S2.A.tie_own", v = tie("A", "A"), sign = "positive"),
  H3_TB = list(label = "Defender-side joiners side with the better-tied side (tie to attacker)", quantity = "S2.B.tie_to_attacker", v = tie("B", "A"), sign = "negative")))
## H1, joiners: attacker-side and defender-side surfaces differ (joint Wald on the five A - B surface differences)
## Dec 28 (PI): pairwise by model -- every within-model pair of role surfaces, incl. co-originators (O): stage 2 A-B, A-O, B-O
## (O's surface uses the sA_ gaps, i.e. vs side B, as A). Cross-stage (initiator vs joiner) pairs are shape tests in the main pipeline
## (R/lib/s2_pairwise.R pair_cross, needs the stacked influence functions), not computed here.
tt5 <- c("dM", "dM2", "dR", "dR2", "dMR")
s2_surf <- function(al) paste0(al, ":", sub("^.*:", "", pre(al)), tt5)
pw2 <- function(a1, a2) { n1 <- s2_surf(a1); n2 <- s2_surf(a2); stopifnot(all(c(n1, n2) %in% nm))
  Amat <- matrix(0, 5, length(b)); for (k in 1:5) { Amat[k, match(n1[k], nm)] <- 1; Amat[k, match(n2[k], nm)] <- -1 }
  d5 <- drop(Amat %*% b); W <- drop(t(d5) %*% solve(Amat %*% V %*% t(Amat)) %*% d5); list(stat = W, p = pchisq(W, 5, lower.tail = FALSE)) }
for (pr in list(c("A", "B"), c("A", "O"), c("B", "O"))) { k <- paste0("H1_", pr[1], "_", pr[2]); WALD[[k]] <- c(list(label = sprintf("%s and %s surfaces differ (joint Wald, 5 terms)", pr[1], pr[2])), pw2(pr[1], pr[2]))
  cat(sprintf("H1 %s vs %s Wald %.2f p %.3g\n", pr[1], pr[2], WALD[[k]]$stat, WALD[[k]]$p)) }

## ---- descriptive targets: coalition share and the realized-gap pattern ----------------------------------------------------------------
X <- as.data.table(E1$X); stopifnot(all(c("dM_bil", "dM_coal", "dR_bil", "dR_coal") %in% names(X)))
## the export carries the gap in the column of the row's mode (dM_bil on solo rows, dM_coal on coalition rows, 0 elsewhere)
stopifnot(X[alt == 1L, all(dM_coal == 0)], X[alt == 2L, all(dM_bil == 0)]); X[, dM := dM_bil + dM_coal]; stopifnot(X[alt == 1L, all(dR_coal == 0)], X[alt == 2L, all(dR_bil == 0)]); X[, dR := dR_bil + dR_coal]
ch <- X[chosen == 1L & alt > 0L]; stopifnot(nrow(ch) > 0L)
## within each war decision: the chosen target's dM rank among that stratum's sampled targets (share of targets with a larger dM, i.e.
## weaker); "stronger end of the choice set" = HIGH share (most alternatives are weaker than the target chosen);
## "still weaker in absolute terms" = dM > 0 (attacker minus target)
rk <- X[alt > 0L, .(pct_weaker_than_chosen = mean(dM > dM[chosen == 1L][1])), by = .(sid, alt)][X[chosen == 1L & alt > 0L, .(sid, alt)], on = .(sid, alt)]
## H2 realized (absolute terms): coalitions fight weaker (dM > 0) and less embedded (dR > 0) states, compared with solo initiators
prop_diff <- function(x1, x0) { p1 <- mean(x1); p0 <- mean(x0); se <- sqrt(p1 * (1 - p1) / length(x1) + p0 * (1 - p0) / length(x0)); c(est = p1 - p0, se = se) }
FP$H2_absM <- list(label = "Coalitions fight weaker states than solo initiators do (share of wars with dM > 0, coal - solo)", quantity = "REAL.coal-bil.share_dM_pos",
                   v = prop_diff(ch[alt == 2L, dM > 0], ch[alt == 1L, dM > 0]), sign = "positive")
FP$H2_absR <- list(label = "Coalitions fight less embedded states than solo initiators do (share with dR > 0, coal - solo)", quantity = "REAL.coal-bil.share_dR_pos",
                   v = prop_diff(ch[alt == 2L, dR > 0], ch[alt == 1L, dR > 0]), sign = "positive")
## H3 realized: joiners fight stronger and more embedded states in absolute terms (raw joiner - opponent gap < 0 on the actual joins)
stopifnot(!is.null(S$f2_center), !is.null(S$f2_scale)); sd2 <- S$sd
rawgap <- function(al, g) { Z <- sd2[[paste0("Z", al)]]; col <- sub(paste0("^", al, ":"), "", paste0(pre(al), g)); j <- match(col, S$cols2[[al]])
  stopifnot(!is.na(j), ncol(Z) == length(S$cols2[[al]]), col %in% names(S$f2_center), col %in% names(S$f2_scale)); Z[, j] * S$f2_scale[[col]] + S$f2_center[[col]] }
jA <- sd2$y2 == 1L; jB <- sd2$y2 == 2L; jO <- sd2$y2 == 3L; stopifnot(sum(jA) > 0, sum(jB) > 0, sum(jO) > 0)
gJ_M <- c(rawgap("A", "dM")[jA], rawgap("B", "dM")[jB], rawgap("O", "dM")[jO]); gJ_R <- c(rawgap("A", "dR")[jA], rawgap("B", "dR")[jB], rawgap("O", "dR")[jO])
sh <- function(x) { p <- mean(x); c(est = p - 0.5, se = sqrt(p * (1 - p) / length(x))) }
## PI Dec 28: "they fight alongside the stronger and embedded side" -> the opponent is weaker / less embedded than the joiner more often than not
FP$H3_absM <- list(label = "Joiners fight alongside the stronger side (share of joins with a stronger opponent, minus 0.5)", quantity = "REAL.join.share_dM_neg", v = sh(gJ_M < 0), sign = "negative")
FP$H3_absR <- list(label = "Joiners fight alongside the more embedded side (share of joins with a more embedded opponent, minus 0.5)", quantity = "REAL.join.share_dR_neg", v = sh(gJ_R < 0), sign = "negative")
cat(sprintf("joins %d (A %d, B %d, O %d): opponent stronger in %.2f, more embedded in %.2f\n", length(gJ_M), sum(jA), sum(jB), sum(jO), mean(gJ_M < 0), mean(gJ_R < 0)))
REAL <- list(coal_share = ch[, mean(alt == 2L)], n_war = nrow(ch),
             bil = list(share_target_weaker_abs = ch[alt == 1L, mean(dM > 0)], median_rank_pct = rk[alt == 1L, median(pct_weaker_than_chosen)]),
             coal = list(share_target_weaker_abs = ch[alt == 2L, mean(dM > 0)], median_rank_pct = rk[alt == 2L, median(pct_weaker_than_chosen)]))
cat(sprintf("wars %d, coalition share %.3f; solo: target weaker in absolute terms %.2f, median share of choice set weaker than chosen %.2f; coalition: %.2f, %.2f\n",
            REAL$n_war, REAL$coal_share, REAL$bil$share_target_weaker_abs, REAL$bil$median_rank_pct, REAL$coal$share_target_weaker_abs, REAL$coal$median_rank_pct))

for (k in names(WALD)) cat(sprintf("%-10s Wald %7.2f p %.3g\n", k, WALD[[k]]$stat, WALD[[k]]$p))
out <- list(frozen = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "UTC"),
            source = "main frame: staying-out stage 1 (co-starter weights 1/n, rivalry) + monthly stage 2, fatal MIDs, window 1, BOOKraw; bayes/export_rung0.R",
            directions = "docs/main_hypotheses.md (PI, Dec 27 2026)", wald = WALD,
            fingerprints = lapply(FP, function(f) list(label = f$label, quantity = f$quantity, observed = unname(round(f$v, 6)), sign = f$sign)),
            realized = REAL)
for (k in names(FP)) cat(sprintf("%-4s %-28s est %7.3f se %6.3f z %6.2f  predicted %s\n", k, FP[[k]]$quantity, FP[[k]]$v[1], FP[[k]]$v[2], FP[[k]]$v[1] / FP[[k]]$v[2], FP[[k]]$sign))
fwrite(rbindlist(lapply(names(FP), function(k) data.table(id = k, label = FP[[k]]$label, quantity = FP[[k]]$quantity, est = FP[[k]]$v[1], se = FP[[k]]$v[2], sign = FP[[k]]$sign))),
       sub("\\.json$", ".csv", OUT))
saveRDS(out, sub("\\.json$", ".rds", OUT))
if (HAS_JSON) jsonlite::write_json(out, OUT, auto_unbox = TRUE, pretty = TRUE, digits = NA) else cat("jsonlite not installed: wrote the .csv and .rds only\n")
cat("FINGERPRINTS_FROZEN ->", OUT, "\n")
