## ============================================================================
## 25_rel_boot.R  --  pigeonhole two-way bootstrap for ONE relational position (PI request 2026-11-18: conservative appendix check
## on the multiplex pick). Same resampling as 10_clogit_roles.R section 6: initiators and disputes are drawn independently with
## replacement and each event's weight is multiplied by the product of its initiator's and dispute's multiplicities; a draw whose
## fit errors or warns is dropped; intervals only when B >= 200 and >= 90% of draws succeed. Percentile 95% intervals, seed 123.
## Gap construction is 22_rel_sweep.R's (sourced functions are not shared, so make_dR is restated for the single column, year-t scale).
## Usage: Rscript v2/R/25_rel_boot.R <long_dump.rds> <positions.rds> <spec_id> <out.csv> [--B=200] [--cores=2]
## ============================================================================
suppressMessages({ library(survival); library(parallel) })
args <- commandArgs(trailingOnly = TRUE); stopifnot(length(args) >= 4)
DUMP <- args[1]; POSF <- args[2]; SPEC <- args[3]; OUT <- args[4]
opt <- function(name, default) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
B <- as.integer(opt("B", "200")); CORES <- as.integer(opt("cores", "2"))
logf <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
gap_scale <- function(v) { m <- mean(v); n <- length(v); sqrt(2 * n * sum((v - m)^2) / (n * (n - 1))) }   # single-year case of helpers_data.R gap_scale()

dump <- readRDS(DUMP); D <- dump$D; ROLES <- dump$roles; Z_cols <- dump$Z_cols; G <- length(ROLES)
stopifnot(dump$rel_scale == "year")
P <- readRDS(POSF); j <- match(SPEC, colnames(P$R)); stopifnot(!is.na(j)); R <- P$R[, j]; key <- P$key
kidx <- setNames(seq_len(nrow(key)), paste(key$ccode, key$year))
i_row <- kidx[paste(D$c1, D$yr - 1L)]; j_row <- kidx[paste(D$c2, D$yr - 1L)]; stopifnot(!anyNA(i_row), !anyNA(j_row))
ys <- vapply(split(seq_len(nrow(key)), key$year), function(ix) gap_scale(R[ix]), 0)
stopifnot(all(ys > 1e-8)); D$dR <- (R[i_row] - R[j_row]) / ys[as.character(D$yr)]; stopifnot(all(is.finite(D$dR)))
D$dM2 <- D$dM^2; D$dR2 <- D$dR^2; D$dMR <- D$dM * D$dR
GAP <- c("dM", "dM2", "dR", "dR2", "dMR"); GAP_G <- as.vector(outer(GAP, ROLES, paste, sep = "_"))
for (g in 0:(G - 1L)) for (v in GAP) D[[paste0(v, "_", ROLES[g + 1])]] <- D[[v]] * (D$type == g)
rhs <- paste(paste(c(GAP_G, Z_cols), collapse = " + "), "+ strata(ev_id)")
fit <- function(d) { warned <- FALSE
  d$one_ <- 1                                                   # formula built here so nothing is looked up in the global environment
  fml <- as.formula(paste("Surv(one_, chosen) ~", rhs))
  cf <- tryCatch(withCallingHandlers(coef(coxph(fml, data = d, weights = w, method = "breslow")), warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") }),
                 error = function(e) NULL)
  if (warned || is.null(cf) || any(!is.finite(cf))) NULL else cf }
## contrasts: every non-reference type vs the reference, plus every pair among non-reference types
pairs <- lapply(combn(ROLES, 2, simplify = FALSE), rev)   # review P2-3: same pair orientation and labels as 22_rel_sweep.R
derive <- function(cf) unlist(lapply(pairs, function(pp) { a <- pp[1]; b <- pp[2]; f <- function(v, r) r * (cf[[paste0(v, "_", a)]] - cf[[paste0(v, "_", b)]])
  c(setNames(f("dR", 1) + f("dR2", 1), paste0(a, "-", b, ":u_R_less")), setNames(f("dR", -1) + f("dR2", 1), paste0(a, "-", b, ":u_R_more")),
    setNames(f("dM", 1) + f("dM2", 1), paste0(a, "-", b, ":u_M_weaker")), setNames(f("dM", -1) + f("dM2", 1), paste0(a, "-", b, ":u_M_stronger"))) }))
full <- fit(D); stopifnot(!is.null(full)); est <- derive(full)

ev <- unique(D[, c("ev_id", "init", "disp")]); stopifnot(!anyDuplicated(ev$ev_id))
u_i <- unique(ev$init); u_d <- unique(ev$disp); ii <- match(ev$init, u_i); dd <- match(ev$disp, u_d)
set.seed(123)
mults <- lapply(seq_len(B), function(b) { mi <- tabulate(sample.int(length(u_i), length(u_i), replace = TRUE), length(u_i))
  md <- tabulate(sample.int(length(u_d), length(u_d), replace = TRUE), length(u_d)); setNames(mi[ii] * md[dd], ev$ev_id) })   # drawn up front: reproducible under forking
one <- function(b) { m <- mults[[b]]; k <- m[as.character(D$ev_id)]; Db <- D[k > 0L, ]; Db$w <- Db$w * k[k > 0L]
  if (any(tabulate(Db$type[Db$chosen == 1L] + 1L, nbins = G) == 0L)) return(NULL)
  cf <- fit(Db); if (is.null(cf)) NULL else derive(cf) }
res <- mclapply(seq_len(B), one, mc.cores = CORES)
ok <- vapply(res, function(z) is.numeric(z) && length(z) == length(est), TRUE); BS <- do.call(rbind, res[ok]); stopifnot(sum(ok) > 0)
logf("pigeonhole bootstrap %s on %s: %d of %d draws succeeded (%d initiators, %d disputes)", SPEC, basename(DUMP), sum(ok), B, length(u_i), length(u_d))
report <- B >= 200L && mean(ok) >= 0.90
out <- data.frame(spec_id = SPEC, scheme = dump$types, quantity = names(est), est = est,
                  lo = if (report) apply(BS, 2, quantile, 0.025) else NA, hi = if (report) apply(BS, 2, quantile, 0.975) else NA,
                  share_pos = colMeans(BS > 0), n_ok = sum(ok), B = B)
write.csv(out, OUT, row.names = FALSE)
print(format(out[, c("quantity", "est", "lo", "hi", "share_pos")], digits = 2), row.names = FALSE)
