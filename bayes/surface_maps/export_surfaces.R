## bayes/surface_maps/export_surfaces.R -- export the five role targeting surfaces (M, M2, R, R2, MR) and their joint covariance
## for the surface significance maps (Dec 28 2026).
## Roles, in order: solo (stage-1 bilateral), coalition (stage-1 coalition), A (attacker-side joiner), B (defender-side joiner),
## O (co-originator). 25 coefficients = 5 roles x 5 terms.
##   MAIN   stage 1 from the staying-out model (bayes/out_fp_fmid/s1, three-way clustered V); stage 2 from the full monthly fit
##          (S$f2_b / S$f2_V, original scale, two-way clustered). The two stages are separate fits, so their cross-covariance is 0.
##   RUNG2C posterior means and covariance of the rung-2c draws (2b + AME sender x target term); stage-2 draws divided by the
##          reference scale (se_scaled / se), exactly as bayes/role_utilities.R, so all coefficients are on the raw gap scale.
## Usage (repo root, on Roar): source roar/env.sh; module load gcc/13.4.0; Rscript bayes/surface_maps/export_surfaces.R
## Writes bayes/surface_maps/surfaces_<MODEL>_b.csv (term, est) and surfaces_<MODEL>_V.csv (25 x 25, with a term column).
suppressPackageStartupMessages(library(data.table))
OUT <- "bayes/surface_maps"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
T5 <- c("dM", "dM2", "dR", "dR2", "dMR"); ROLES <- c("solo", "coal", "A", "B", "O")
TERMS <- as.vector(t(outer(ROLES, T5, paste, sep = ":")))
write_out <- function(tag, m, C) {
  stopifnot(length(m) == 25L, all(dim(C) == c(25L, 25L)), all(is.finite(m)), all(is.finite(C)), isSymmetric(unname(C), tol = 1e-8),
            min(eigen(C, symmetric = TRUE, only.values = TRUE)$values) > -1e-10)
  fwrite(data.table(term = TERMS, est = as.numeric(m)), file.path(OUT, sprintf("surfaces_%s_b.csv", tag)))
  dimnames(C) <- list(TERMS, TERMS); fwrite(as.data.table(C, keep.rownames = "term"), file.path(OUT, sprintf("surfaces_%s_V.csv", tag)))
  cat(sprintf("%s written: coal-solo diagonal %.3f\n", tag, sum(c(-1, 1, 1, 1, -1) * (m[6:10] - m[1:5]))))
}

## ---- MAIN ------------------------------------------------------------------------------------------------------------------------
CF <- fread("bayes/out_fp_fmid/s1/s1_stayout_coef.csv"); VC <- fread("bayes/out_fp_fmid/s1/s1_stayout_vcov.csv")
B1 <- setNames(CF$est, CF$term); V1 <- as.matrix(VC[, -1]); dimnames(V1) <- list(VC$term, VC$term)
t1 <- c(paste0(T5, "_bil"), paste0(T5, "_coal")); stopifnot(all(t1 %in% names(B1)), all(t1 %in% colnames(V1)))
S <- readRDS("bayes/out_fp_fmid/rung0_standata.rds"); b <- S$f2_b; V <- S$f2_V; nm <- names(b)
stopifnot(!is.null(b), !is.null(V))
pre <- function(al) { x <- grep(paste0("^", al, ":.*dM$"), nm, value = TRUE); x <- x[!grepl("dM2$", x)]; stopifnot(length(x) == 1L); sub("dM$", "", x) }
t2 <- unlist(lapply(c("A", "B", "O"), function(al) paste0(pre(al), T5))); stopifnot(all(t2 %in% nm))
m <- c(B1[t1], b[t2]); C <- matrix(0, 25, 25); C[1:10, 1:10] <- V1[t1, t1]; C[11:25, 11:25] <- V[t2, t2]
write_out("MAIN", m, C)

## ---- RUNG2C (AME) ----------------------------------------------------------------------------------------------------------------
S2 <- readRDS("bayes/out_rung2b_fmid/rung0_standata.rds"); sd_ <- S2$sd; ref2 <- as.data.table(S2$ref2)
scl <- function(al, idx) { tm <- paste0(al, ":", S2$cols2[[al]][idx]); r <- ref2[match(tm, term)]; s <- r$se_scaled / r$se
  stopifnot(all(is.finite(s)), all(s > 0)); s }
D <- as.data.table(readRDS("bayes/out_rung2b_fmid/rung2c_draws.rds"))
cols <- function(p, idx) as.matrix(D[, paste0(p, "[", idx, "]"), with = FALSE])
M <- cbind(cols("b1", sd_$sI[1, ]), cols("b1", sd_$sI[2, ]), sweep(cols("gA", sd_$sA), 2, scl("A", sd_$sA), "/"),
           sweep(cols("gB", sd_$sB), 2, scl("B", sd_$sB), "/"), sweep(cols("gO", sd_$sO), 2, scl("O", sd_$sO), "/"))
stopifnot(ncol(M) == 25L, nrow(M) > 1000L)
write_out("RUNG2C", colMeans(M), cov(M))
cat("EXPORT_SURFACES_DONE\n")
