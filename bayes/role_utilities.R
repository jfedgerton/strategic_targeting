## bayes/role_utilities.R -- role utilities and pairwise role contrasts on the RAW gap scale, from saved posterior draws (Dec 27 2026).
## Fixes audit finding 1 (independent audit, Dec 27): the Stan generated quantity U multiplied the stage-2 coefficients gA, gB, gO by raw gap
## points, but the stage-2 design columns are standardised in bayes/export_rung0.R ((x - center) / scale), so gA etc. are per-SD coefficients.
## Here: stage 1 uses b1[sI] as is (X1 is on the raw scale); stage 2 uses g / scale, scale = se_scaled / se of the frequentist reference
## (fit_mnl: par_scaled = b * pscale). Centring cancels because U(0, 0) = 0. Utilities are shape only (relative to the peer point, gap 0).
## Points (dM, dR): M-1 (-1, 0), M+1 (1, 0), R-1 (0, -1), R+1 (0, 1), diag (-1, 1), MR (1, 1). Roles: solo, coal, A, B, O.
## Usage (repo root): Rscript bayes/role_utilities.R --in=<export dir with rung0_standata.rds> --draws=<draws .rds> --tag=<rung0|rung2a|...>
## Writes <in>/<tag>_role_utility_raw.csv and <in>/<tag>_contrasts_raw.csv; prints the frequentist (main-model) utilities and contrasts
## on the same scale from the reference coefficients, for comparison.
suppressPackageStartupMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
IN <- opt("in"); DR <- opt("draws"); TAG <- opt("tag"); stopifnot(!is.null(IN), file.exists(DR), !is.null(TAG))
S <- readRDS(file.path(IN, "rung0_standata.rds")); D <- as.data.table(readRDS(DR))
sd_ <- S$sd; ref2 <- as.data.table(S$ref2)
PN <- c("M-1", "M+1", "R-1", "R+1", "diag", "MR"); RN <- c("solo", "coal", "A", "B", "O")
g <- rbind(c(-1, 0), c(1, 0), c(0, -1), c(0, 1), c(-1, 1), c(1, 1)); P <- cbind(g[, 1], g[, 1]^2, g[, 2], g[, 2]^2, g[, 1] * g[, 2])
## stage-2 per-column scale of the five surface columns of each option, from the reference (se_scaled / se)
sc <- function(al, idx) { tm <- paste0(al, ":", S$cols2[[al]][idx]); r <- ref2[match(tm, term)]; stopifnot(!anyNA(r$se), all(r$se > 0)); s <- r$se_scaled / r$se
  stopifnot(all(is.finite(s)), all(s > 0)); s }
sA <- sc("A", sd_$sA); sB <- sc("B", sd_$sB); sO <- sc("O", sd_$sO)
## coefficient draws per role (raw scale), each a draws x 5 matrix
cols <- function(pre, idx) as.matrix(D[, paste0(pre, "[", idx, "]"), with = FALSE])
B <- list(solo = cols("b1", sd_$sI[1, ]), coal = cols("b1", sd_$sI[2, ]),
          A = sweep(cols("gA", sd_$sA), 2, sA, "/"), B = sweep(cols("gB", sd_$sB), 2, sB, "/"), O = sweep(cols("gO", sd_$sO), 2, sO, "/"))
U <- lapply(B, function(b) b %*% t(P))                                     # draws x 6
UT <- rbindlist(lapply(RN, function(r) data.table(role = r, point = PN, mean = colMeans(U[[r]]), q2.5 = apply(U[[r]], 2, quantile, .025),
                                                  q97.5 = apply(U[[r]], 2, quantile, .975), p_gt0 = colMeans(U[[r]] > 0))))
CT <- rbindlist(lapply(combn(5, 2, simplify = FALSE), function(pr) { d <- U[[RN[pr[2]]]] - U[[RN[pr[1]]]]
  data.table(contrast = paste0(RN[pr[2]], "-", RN[pr[1]]), point = PN, mean = colMeans(d), q2.5 = apply(d, 2, quantile, .025),
             q97.5 = apply(d, 2, quantile, .975), p_gt0 = colMeans(d > 0)) }))
fwrite(UT, file.path(IN, paste0(TAG, "_role_utility_raw.csv"))); fwrite(CT, file.path(IN, paste0(TAG, "_contrasts_raw.csv")))
## main-model (frequentist) utilities on the same scale: stage 1 from ref1 (sampled-design coxph), stage 2 from the reference b (raw scale)
r1 <- S$ref1; b2 <- setNames(ref2$b, ref2$term)
FB <- list(solo = r1[sd_$sI[1, ]], coal = r1[sd_$sI[2, ]], A = b2[paste0("A:", S$cols2$A[sd_$sA])], B = b2[paste0("B:", S$cols2$B[sd_$sB])],
           O = b2[paste0("O:", S$cols2$O[sd_$sO])])
stopifnot(!anyNA(unlist(FB)))
FU <- sapply(FB, function(b) drop(P %*% b)); rownames(FU) <- PN
cat(sprintf("== %s: posterior mean utilities (raw gap scale); main-model point estimates in brackets\n", TAG))
for (r in RN) cat(sprintf("%-5s %s\n", r, paste(sprintf("%s %6.2f [%6.2f]", PN, colMeans(U[[r]]), FU[, r]), collapse = " | ")))
for (cn in c("coal-solo", "A-coal", "B-coal", "B-A", "O-A")) { x <- CT[contrast == cn]
  cat(sprintf("%-9s %s\n", cn, paste(sprintf("%s %5.2f (P>0 %.3f)", x$point, x$mean, x$p_gt0), collapse = " | "))) }
cat("ROLE_UTILITIES_DONE\n")
