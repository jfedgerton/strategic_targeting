## sim/bargain_tournament/freeze_fingerprints.R -- freeze the bargaining-ABM tournament's targets from the paper's CURRENT main frame
## (PI-approved plan "Failed-bargain ABM tournament against the paper's frozen fingerprints", Dec 27 2026).
## Main frame: staying-out stage 1 (unit co-starter weights, rivalry on) + monthly stage 2, fatal MIDs, window 1, BOOKraw main measure.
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
F45 <- fread(file.path(IN, "s1", "s1_stayout_f45.csv")); E1 <- readRDS(file.path(IN, "s1_export.rds")); S <- readRDS(file.path(IN, "rung0_standata.rds"))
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
FP <- list(
  H1  = list(label = "Solo initiators avoid weaker targets", quantity = "S1.bil.M.1", v = s1("bil", "M", 1), sign = "negative"),
  H2a = list(label = "Coalitions favour stronger targets", quantity = "S1.coal.M.-1", v = s1("coal", "M", -1), sign = "positive"),
  H2b = list(label = "Coalitions avoid weaker targets", quantity = "S1.coal.M.1", v = s1("coal", "M", 1), sign = "negative"),
  H3a = list(label = "Coalitions avoid more central targets", quantity = "S1.coal.R.-1", v = s1("coal", "R", -1), sign = "negative"),
  H3b = list(label = "Coalitions favour less central targets", quantity = "S1.coal.R.1", v = s1("coal", "R", 1), sign = "positive"),
  H3c = list(label = "Centrality penalises coalitions more than solo initiators", quantity = "S1.coal-bil.R.-1", v = s1("coal-bil", "R", -1), sign = "negative"),
  H3d = list(label = "Coalitions favour stronger and less central targets (diagonal)", quantity = "S1.coal.MR.1", v = s1("coal", "MR", 1), sign = "positive"),
  H3e = list(label = "The diagonal attracts coalitions more than solo initiators (headline)", quantity = "S1.coal-bil.MR.1", v = s1("coal-bil", "MR", 1), sign = "positive"),
  CORE = list(label = "Coalitions take on stronger targets than solo initiators", quantity = "S1.coal-bil.M.-1", v = s1("coal-bil", "M", -1), sign = "positive"))

## ---- stage 2: from the full fit's b and V (two-way clustered) --------------------------------------------------------------------------
b <- S$f2_b; V <- S$f2_V; nm <- names(b)
lin <- function(w) { i <- match(names(w), nm); stopifnot(!anyNA(i)); a <- numeric(length(b)); a[i] <- w; c(est = sum(a * b), se = sqrt(max(drop(t(a) %*% V %*% a), 0))) }
## surface coefficient names per option (SURF_TERMS convention: al:<prefix>dM, dM2, dR, dR2, dMR)
pre <- function(al) { x <- grep(paste0("^", al, ":.*dM$"), nm, value = TRUE); x <- x[!grepl("dM2$", x)]; stopifnot(length(x) == 1L); sub("dM$", "", x) }
Mm1 <- function(al) { p <- pre(al); lin(setNames(c(-1, 1), paste0(p, c("dM", "dM2")))) }
tie <- function(al, side) { x <- paste0(al, ":mean_tie_", side); stopifnot(x %in% nm); lin(setNames(1, x)) }
th <- function(al) { x <- paste0(al, ":bbar"); stopifnot(x %in% nm); lin(setNames(1, x)) }
cat("stage-2 surface prefixes:", pre("A"), pre("B"), pre("O"), "\n")
FP <- c(FP, list(
  H4  = list(label = "Ties to the attacker deter defence", quantity = "S2.B.tie_to_attacker", v = tie("B", "A"), sign = "negative"),
  H5  = list(label = "Ties to the attacker recruit co-originators", quantity = "S2.O.tie_to_attacker", v = tie("O", "A"), sign = "positive"),
  H6a = list(label = "Attacker-side joiners avoid the side facing a stronger target", quantity = "S2.A.M.-1", v = Mm1("A"), sign = "negative"),
  H6b = list(label = "Target-side joiners avoid the side facing a stronger attacker", quantity = "S2.B.M.-1", v = Mm1("B"), sign = "negative"),
  H7a = list(label = "Target trait lowers attacker-side joining", quantity = "S2.A.theta", v = th("A"), sign = "negative"),
  H7b = list(label = "Target trait lowers target-side joining", quantity = "S2.B.theta", v = th("B"), sign = "negative")))

## ---- descriptive targets: coalition share and the realized-gap pattern ----------------------------------------------------------------
X <- as.data.table(E1$X); stopifnot(all(c("dM_bil", "dM_coal") %in% names(X)))
## the export carries the gap in the column of the row's mode (dM_bil on solo rows, dM_coal on coalition rows, 0 elsewhere)
stopifnot(X[alt == 1L, all(dM_coal == 0)], X[alt == 2L, all(dM_bil == 0)]); X[, dM := dM_bil + dM_coal]
ch <- X[chosen == 1L & alt > 0L]; stopifnot(nrow(ch) > 0L)
## within each war decision: the chosen target's dM rank among that stratum's sampled targets (share of targets with a larger dM, i.e.
## weaker); "stronger end of the choice set" = HIGH share (most alternatives are weaker than the target chosen);
## "still weaker in absolute terms" = dM > 0 (attacker minus target)
rk <- X[alt > 0L, .(pct_weaker_than_chosen = mean(dM > dM[chosen == 1L][1])), by = .(sid, alt)][X[chosen == 1L & alt > 0L, .(sid, alt)], on = .(sid, alt)]
REAL <- list(coal_share = ch[, mean(alt == 2L)], n_war = nrow(ch),
             bil = list(share_target_weaker_abs = ch[alt == 1L, mean(dM > 0)], median_rank_pct = rk[alt == 1L, median(pct_weaker_than_chosen)]),
             coal = list(share_target_weaker_abs = ch[alt == 2L, mean(dM > 0)], median_rank_pct = rk[alt == 2L, median(pct_weaker_than_chosen)]))
cat(sprintf("wars %d, coalition share %.3f; solo: target weaker in absolute terms %.2f, median share of choice set weaker than chosen %.2f; coalition: %.2f, %.2f\n",
            REAL$n_war, REAL$coal_share, REAL$bil$share_target_weaker_abs, REAL$bil$median_rank_pct, REAL$coal$share_target_weaker_abs, REAL$coal$median_rank_pct))

out <- list(frozen = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "UTC"),
            source = "main frame: staying-out stage 1 (unit weights, rivalry) + monthly stage 2, fatal MIDs, window 1, BOOKraw; bayes/export_rung0.R",
            directions = "docs/consistency_directions.md (frozen Dec 19, 2026)",
            fingerprints = lapply(FP, function(f) list(label = f$label, quantity = f$quantity, observed = unname(round(f$v, 6)), sign = f$sign)),
            realized = REAL)
for (k in names(FP)) cat(sprintf("%-4s %-28s est %7.3f se %6.3f z %6.2f  predicted %s\n", k, FP[[k]]$quantity, FP[[k]]$v[1], FP[[k]]$v[2], FP[[k]]$v[1] / FP[[k]]$v[2], FP[[k]]$sign))
fwrite(rbindlist(lapply(names(FP), function(k) data.table(id = k, label = FP[[k]]$label, quantity = FP[[k]]$quantity, est = FP[[k]]$v[1], se = FP[[k]]$v[2], sign = FP[[k]]$sign))),
       sub("\\.json$", ".csv", OUT))
saveRDS(out, sub("\\.json$", ".rds", OUT))
if (HAS_JSON) jsonlite::write_json(out, OUT, auto_unbox = TRUE, pretty = TRUE, digits = NA) else cat("jsonlite not installed: wrote the .csv and .rds only\n")
cat("FINGERPRINTS_FROZEN ->", OUT, "\n")
