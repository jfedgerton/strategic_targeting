## sim/bargain_tournament/export_wars.R -- the main frame's war decisions (initiator, target, year, coalition) for the tournament's
## reference fit (ref_real.py). Source: the stage-1 export written by bayes/export_rung0.R (chosen attack rows of war strata).
## Usage (repo root): Rscript sim/bargain_tournament/export_wars.R --in=bayes/out_fp_fmid --out=sim/bargain_tournament/out/wars.csv
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name) { a <- grep(paste0("^--", name, "="), args, value = TRUE); stopifnot(length(a) == 1L); sub(paste0("^--", name, "="), "", a) }
E1 <- readRDS(file.path(opt("in"), "s1_export.rds")); X <- as.data.table(E1$X)
stopifnot(all(c("sid", "c1", "c2", "yr", "alt", "chosen") %in% names(X)))
W <- X[grepl("^e", sid) & chosen == 1L & alt > 0L, .(c1, c2, yr, coal = as.integer(alt == 2L))]
stopifnot(nrow(W) == 539L, !anyNA(W))
dir.create(dirname(opt("out")), showWarnings = FALSE, recursive = TRUE); fwrite(W, opt("out"))
cat(sprintf("wars %d, coalition %d -> %s\n", nrow(W), sum(W$coal), opt("out")))
