## paper/s2_alone.R -- main table column (2): stage 2 ALONE, the monthly multinomial logit (stay out / join attacker A / join target B /
## co-originate O) with no stage-1 target trait. Same design and fitter as the joint model (R/lib/s2_cell.R s2_monthly_design,
## s2_monthly_fit with theta = NULL), so column (2) differs from column (3) only by the target trait (bbar). Point fit, two-way
## (candidate x dispute) clustered SEs. Reads R/lib and output_full only; writes --out. Run from the repo root.
## Usage: Rscript paper/s2_alone.R --build=DIR --positions=FILE --spec=ID --edges_dir=DIR --out=DIR
suppressPackageStartupMessages({ library(data.table); library(survival) })
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
BUILD <- opt("build"); POSF <- opt("positions"); SPEC <- opt("spec"); EDIR <- opt("edges_dir"); OUT <- opt("out")
stopifnot(!is.null(BUILD), !is.null(POSF), !is.null(SPEC), !is.null(EDIR), !is.null(OUT))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); set.seed(123)
B <- s2_base(BUILD); W_REF <- B$window   # the library's monthly fitter reads W_REF (as every R/ script sets it)
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
SAME_M <- !is.null(B$meta$poscol) && identical(B$meta$poscol, SPEC); stopifnot(SAME_M)   # the main measure is the build's own measure
E <- s2_spec_edges("core", SPEC, EDIR); X <- s2_prepare(B, key, R, E)
MD <- s2_monthly_design(B, X, E, same_measure = SAME_M)
f <- s2_monthly_fit(MD, NULL, NULL, vc = TRUE, label = "s2_alone")
se <- sqrt(diag(f$V))[names(f$b)]
stopifnot(length(f$b) > 0, all(is.finite(f$b)), all(is.finite(se)))
fwrite(data.table(term = names(f$b), est = unname(f$b), se = unname(se)), file.path(OUT, "s2_alone_coef.csv"))
fwrite(data.table(quantity = c("disputes", "joined_A", "joined_B", "joined_O", "monthly_rows"),
                  value = c(f$n_disp, f$n_A, f$n_B, f$n_O, nrow(MD$M))), file.path(OUT, "s2_alone_n.csv"))
cat(sprintf("S2_ALONE_DONE %d coefficients, %d disputes\n", length(f$b), f$n_disp))
