## review/tests/test_P001_boot_weights.R -- P-001 (plan Appendix A3): the loo bootstrap must use the main-table draws, so draw b of the loo run
## is the same dispute-weight vector as draw b of output_init/paper/main_table/boot/m_fmid (R/s2_07_boot_cells.R, read by R/main_table.R).
## The main-table weights are not stored (the draw files hold only the estimated quantities), so this test compares the loo script's weights with
## the generator written out independently (Bayesian bootstrap: set.seed(123), then per draw rexp(n) / mean, over the sorted dispute list
## sort(unique(c(stage-1 dump disp, stage-2 build dispnum)))). The real-data check that draw 1 reproduces the stored main-table draw 1 is done
## by the script itself (--cell_dir) and reported in review/fixer_notes.md.
## Run from the repo root: Rscript review/tests/test_P001_boot_weights.R
suppressPackageStartupMessages(library(data.table))
source("review/tests/p001_load.R")
H <- p001_helpers(c("boot_disp_all", "loo_weights"))
source("R/lib/s2_cell.R")   # loo_weights() is expected to call the shared generator boot_weights(); it must be on the search path
environment(H$loo_weights) <- globalenv()
ok <- TRUE; chk <- function(cond, msg) if (!isTRUE(cond)) { cat("FAIL:", msg, "\n"); ok <<- FALSE }
## synthetic: stage-1 primary disputes and stage-2 disputes overlap; the union is sorted numerically
dD <- data.table(disp = c(30L, 5L, 5L, 12L)); BX <- data.table(dispnum = c(12L, 7L, 100L))
da <- H$boot_disp_all(dD, BX)
chk(identical(da, c(5L, 7L, 12L, 30L, 100L)), paste("dispute list:", paste(da, collapse = ",")))
k <- 7L; W <- H$loo_weights(da, k)
set.seed(123); hand <- lapply(seq_len(k), function(b) { g <- rexp(length(da)); g / mean(g) })   # independent restatement of the generator
chk(length(W) == k, "loo_weights returns B draws")
for (b in seq_len(k)) chk(isTRUE(all.equal(unname(W[[b]]), hand[[b]], tolerance = 0)) && identical(names(W[[b]]), as.character(da)), paste("draw", b, "differs from the seed-123 generator"))
## prefix stability: the first k draws of a B = 500 run equal the first k of the 2000-draw main run
W5 <- H$loo_weights(da, 500L); W20 <- H$loo_weights(da, 2000L)
chk(identical(W5[1:50], W20[1:50]), "the first 50 draws of B = 500 must equal those of B = 2000")
## the script must reweight stage-1 rows by the PRIMARY dispute (disp), as joint_fe_draw does, and stage-2 rows by dispnum
src <- readLines("R/loo_theta.R")
chk(any(grepl("w := w \\* m\\[as.character\\(disp\\)\\]", src)), "stage-1 rows must be reweighted by m[as.character(disp)] (as joint_fe_draw)")
## the main-table pipeline still builds its dispute list with the same rule (static check of the two producers)
for (f in c("R/s2_07_boot_cells.R", "R/main_table.R")) chk(any(grepl("disp_all <- sort(unique(c(as.data.table(dump$D)$disp, B$X$dispnum)))", readLines(f), fixed = TRUE)), paste(f, "no longer builds disp_all with the rule this test assumes"))
## real data (if present): the script's dispute list equals the main-table rule applied to the fmid w1 dump and build
dumpf <- "output_init/dumps/long_init_bon_w1d_relyear_fmid.rds"; bd <- "output_init/paper/builds/w1_fmid"
if (!file.exists(dumpf) || !dir.exists(bd)) stop("FAIL: real-data inputs missing (", dumpf, ", ", bd, "); this check must not be skipped silently")
for (f in c("s2.R", "s2_fit.R", "sry.R")) source(file.path("R/lib", f))
B <- s2_base(bd); dump <- readRDS(dumpf)
chk(identical(H$boot_disp_all(as.data.table(dump$D), B$X), sort(unique(c(as.data.table(dump$D)$disp, B$X$dispnum)))), "real-data dispute list differs")
if (!ok) stop("test_P001_boot_weights: FAILED")
cat("test_P001_boot_weights: PASS\n")
