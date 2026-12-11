## R/table_summary.R -- summary statistics of the variables in the main models (PI 2026-12-11; manuscript Table 1). Main measure, one window x sample.
## Panel A, stage 1: every initiator-event x candidate-target row (the conditional-logit risk set), gaps and the stage-1 controls (dump$Z_cols).
## Panel B, stage 2: every candidate row of the joint model's disputes (finite bbar, as main-table columns 2-3), the main-design covariates
##   toward each side, plus the dispute's target trait bbar (dispute level). Panel C: outcome counts.
## Output: OUT/summary_stats.csv (panel, var, label, n, mean, sd, min, max). R/tables_tex.R turns it into LaTeX.
## Usage: Rscript R/table_summary.R --build=DIR --dump=FILE --positions=FILE --spec=ID --edges_dir=DIR --out=DIR
suppressPackageStartupMessages(library(data.table))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
BUILD <- opt("build"); DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); EDIR <- opt("edges_dir"); OUT <- opt("out")
stopifnot(!is.null(BUILD), !is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(EDIR), !is.null(OUT))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

B <- s2_base(BUILD); W_REF <- B$window; dump <- readRDS(DUMPF)
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
D <- s1_prepare(dump, key, R); X <- s2_prepare(B, key, R, s2_spec_edges("core", SPEC, EDIR))

## ---- joint-model disputes and bbar (the joint_fe_cell rules) ----
ch <- D[chosen == 1L]; NCH <- sort(table(ch$c2), decreasing = TRUE); REP <- names(NCH)[NCH >= 2]
s1 <- s1_fit_fe(D, dump, names(NCH)); bb <- coef(s1$m); be <- bb[grepl("^tfe", names(bb))]; names(be) <- sub("^tfe", "", names(be))
be <- c(setNames(0, levels(s1$dd$tfe)[1]), be); b <- be[names(be) %in% REP & is.finite(be)]; b <- pmin(pmax(b - mean(b), -5), 5)
BT <- B$TS[, .(dispnum, b = b[as.character(ccode)])][, .(bbar = mean(b, na.rm = TRUE)), by = dispnum][is.finite(bbar)]
XS <- merge(X, BT, by = "dispnum")

## ---- labels (stage-2 side terms: _A = attacking side, _B = target's side) ----
L1 <- c(dM = "Material gap (initiator minus target)", dR = "Relational gap (initiator minus target)",
        contig_land = "Land contiguity", log_capdist = "Log capital distance", tgt_dem = "Target democracy",
        tgt_dem_x_init_dem = "Target democracy $\\times$ initiator democracy", alliance_def_off = "Defense or offense pact",
        tgt_major = "Target major power", tgt_major_x_init_major = "Target major $\\times$ initiator major",
        dy_mid_tm1 = "MID with target at $t-1$", log_dy_prior_mids = "Log prior dyadic MIDs")
side <- function(o) { s <- if (o == "A") "attacking side" else "target's side"
  setNames(c(paste("Material gap to", s), paste("Relational gap to", s), paste("Ties to", s), paste("Any ATOP pact with", s),
             paste("Land contiguity with", s), paste("Log distance to", s), paste("Democratic share of", s),
             paste("Democracy $\\times$ democratic share of", s), paste("Defense or offense pact with", s), paste("Major power on", s),
             paste("Major power $\\times$ major power on", s), paste("MID with", s, "at $t-1$"), paste("Log prior MIDs with", s),
             paste("Capability share of", s), paste("States on", s)),
           paste0(c("dM_k", "dR_k", "tie_sum_", "ally_side_", "land_side_", "lcap_", "dem_side_", "dem_x_", "defoff_side_", "major_side_",
                    "major_x_", "mid_tm1_side_", "prior_side_", "share_", "n_side_"), o)) }
L2 <- c(likely = "Likely joiner (contiguous, regional, major power or allied)", side("A"), side("B"))
stopifnot(all(names(L1)[-(1:2)] %in% dump$Z_cols), all(dump$Z_cols %in% names(L1)), all(names(L2) %in% names(XS)))
## every raw stage-2 design term (surface terms are built from the gaps) must be described
raw2 <- setdiff(unique(unlist(S2_REF_DESIGN)), c(S2_SURF_A, S2_SURF_B)); stopifnot(all(raw2 %in% names(L2)))

st <- function(x) { x <- x[is.finite(x)]; c(n = length(x), mean = mean(x), sd = sd(x), min = min(x), max = max(x)) }
rowsA <- rbindlist(lapply(names(L1), function(v) as.data.table(as.list(c(st(D[[v]])))) [, `:=`(panel = "A", var = v, label = L1[[v]])]))
rowsB <- rbindlist(lapply(names(L2), function(v) as.data.table(as.list(c(st(XS[[v]])))) [, `:=`(panel = "B", var = v, label = L2[[v]])]))
rowsB <- rbind(rowsB, as.data.table(as.list(st(BT[dispnum %in% XS$dispnum, bbar])))[, `:=`(panel = "B", var = "bbar", label = "Target trait $\\bar{b}$ (dispute level)")])
cnt <- function(lab, n) data.table(n = n, mean = NA_real_, sd = NA_real_, min = NA_real_, max = NA_real_, panel = "C", var = lab, label = lab)
rowsC <- rbind(cnt("Stage-1 events", uniqueN(D$ev_id)), cnt("Stage-1 events, bilateral initiators", uniqueN(D[type == 0L, ev_id])),
               cnt("Stage-1 events, coalition originators", uniqueN(D[type == 1L, ev_id])), cnt("Stage-1 candidate-target rows", nrow(D)),
               cnt("Stage-2 disputes (joint model)", uniqueN(XS$dispnum)), cnt("Stage-2 candidate rows", nrow(XS)),
               cnt("Joined attacking side (A)", sum(XS$y == "A")), cnt("Joined target's side (B)", sum(XS$y == "B")), cnt("Entered as originator (O)", sum(XS$y == "orig")))
S <- rbind(rowsA, rowsB, rowsC)[, .(panel, var, label, n, mean, sd, min, max)]
stopifnot(!anyNA(S[panel != "C", .(mean, sd)]))
fwrite(S, file.path(OUT, "summary_stats.csv"))
print(S[, .(panel, var, n, mean = round(mean, 2), sd = round(sd, 2))])
cat("TABLE_SUMMARY_DONE", OUT, "\n")
