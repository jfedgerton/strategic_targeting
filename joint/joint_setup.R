## Joint model: shared setup for joint_build.R and joint_prep.R (G-038: repo-relative, no cloud paths).
## Run the joint scripts from the repo root with JOINT_INPUTS set to the folder that holds the pipeline outputs of the main spec:
##   $JOINT_INPUTS/stage2/builds/w1_fmid/, $JOINT_INPUTS/dumps/long_init_bon_w1d_relyear_fmid.rds,
##   $JOINT_INPUTS/positions/positions_core_BOOKraw_ptadesta.rds, $JOINT_INPUTS/stage2/edges/
## e.g. JOINT_INPUTS=output_test5 Rscript joint/joint_build.R   (the Dec 2026 joint data were built from output_test5)
## Note: the stage-1 frame is built inside joint_build.R from this per-event dump (one decision per dispute, COW originators).
suppressPackageStartupMessages(library(data.table))
IN <- Sys.getenv("JOINT_INPUTS"); if (!nzchar(IN) || !dir.exists(IN)) stop("set JOINT_INPUTS to the pipeline output folder (e.g. output_test5)")
stopifnot(file.exists("R/lib/s2.R"))   # run from the repo root
BUILD <- file.path(IN, "stage2/builds/w1_fmid")
DUMPF <- file.path(IN, "dumps/long_init_bon_w1d_relyear_fmid.rds")
POSF  <- file.path(IN, "positions/positions_core_BOOKraw_ptadesta.rds")
EDIR  <- file.path(IN, "stage2/edges")
SPEC  <- "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"
stopifnot(dir.exists(BUILD), file.exists(DUMPF), file.exists(POSF), dir.exists(EDIR))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R", "grid.R")) source(file.path("R/lib", f))
set.seed(123)
B <- s2_base(BUILD); W_REF <- B$window
dump <- readRDS(DUMPF)
pz <- readRDS(POSF); key <- as.data.table(pz$key); R <- pz$R[, SPEC]
E <- s2_spec_edges("core", SPEC, EDIR); X <- s2_prepare(B, key, R, E)
D <- s1_add_tie(s1_prepare(dump, key, R), E, dump$roles)
ch <- D[chosen == 1L]; NCH0 <- sort(table(ch$c2), decreasing = TRUE); REP <- names(NCH0)[NCH0 >= 2]
s1 <- s1_fit_fe(D, dump, names(NCH0)); b1 <- coef(s1$m); keep <- !grepl("^tfe", names(b1))
bfe <- b1[!keep]; names(bfe) <- sub("^tfe", "", names(bfe)); bfe <- c(setNames(0, levels(s1$dd$tfe)[1]), bfe)
b <- bfe[names(bfe) %in% REP & is.finite(bfe)]; b <- pmin(pmax(b - mean(b), -5), 5)
bb <- B$TS[, .(dispnum, b = b[as.character(ccode)])][, .(bbar = mean(b, na.rm = TRUE)), by = dispnum][is.finite(bbar)]
