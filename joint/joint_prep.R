## Joint model, steps 2-3: Stan data (standardized design), 5% subsample of stay-out rows, and the no-RE reference fits.
## Runs in the project R env (needs the pipeline's fit_mnl). Output: .cache/joint/standata.rds
source("/root/claude-science-work/claude-042486f3/scripts/s2_setup.R")
set.seed(123)
OUTJ <- "/root/claude-science-work/claude-042486f3/.cache/joint"
J <- readRDS(file.path(OUTJ, "jd.rds")); S1 <- copy(J$s1); M <- copy(J$s2); dsn <- J$dsn; RATE <- 0.05
sidx <- function(cc) { i <- match(cc, J$states); stopifnot(!anyNA(i)); i }

## ---- stage 1: scale (no centering needed: constants cancel within a stratum)
setorder(S1, ev_id, c2); X1 <- as.matrix(S1[, J$X1c, with = FALSE]); sd1 <- apply(X1, 2, sd); stopifnot(all(sd1 > 1e-8))
X1s <- sweep(X1, 2, sd1, "/")
S1[, r := .I]; G <- S1[, .(g_start = min(r), g_end = max(r), g_ch = r[chosen == 1L], w1 = w[1]), by = ev_id]
stopifnot(G[, all(g_end - g_start + 1L == S1[, .N, by = ev_id]$N)], nrow(G) == 508L)

## ---- stage 2: standardize on the full data, then subsample stay-out rows at RATE
allv <- unique(unlist(dsn)); m2 <- sapply(allv, function(v) mean(M[[v]])); s2 <- sapply(allv, function(v) sd(M[[v]])); stopifnot(all(s2 > 1e-12))
M[, keep := y != "out" | runif(.N) < RATE]
Ms <- M[keep == TRUE]; cat("stage 2 subsample:", nrow(Ms), "rows of", nrow(M), "; outcomes", paste(names(table(Ms$y)), table(Ms$y), collapse = " "), "\n")
Zs <- function(DTb, vs) sweep(sweep(as.matrix(DTb[, vs, with = FALSE]), 2, m2[vs]), 2, s2[vs], "/")
disp <- sort(unique(Ms$dispnum)); TS <- J$TS[dispnum %in% disp]
TSW <- matrix(0, length(disp), length(J$states)); for (q in seq_len(nrow(TS))) TSW[match(TS$dispnum[q], disp), sidx(TS$ccode[q])] <- 1
TSW <- TSW / rowSums(TSW); stopifnot(all(abs(rowSums(TSW) - 1) < 1e-12))
yc <- c(out = 0L, A = 1L, B = 2L, orig = 3L)

sd_ <- list(S = length(J$states), N1 = nrow(X1s), K1 = ncol(X1s), X1 = unname(X1s), st1 = sidx(S1$c2), G1 = nrow(G),
            g_start = G$g_start, g_end = G$g_end, g_ch = G$g_ch, w1 = G$w1,
            N2 = nrow(Ms), KA = length(dsn$A), KB = length(dsn$B), KO = length(dsn$O),
            ZA = unname(Zs(Ms, dsn$A)), ZB = unname(Zs(Ms, dsn$B)), ZO = unname(Zs(Ms, dsn$O)),
            avA = as.integer(Ms$avail_A), avB = as.integer(Ms$avail_B), avO = as.integer(Ms$avail_orig), y2 = unname(yc[Ms$y]),
            D = length(disp), d2 = match(Ms$dispnum, disp), TSW = TSW, off = log(1 / RATE), est_u = 1L, est_lam = 1L, use_s1 = 1L, use_s2 = 1L)
stopifnot(!anyNA(unlist(sd_[c("X1", "ZA", "ZB", "ZO", "y2", "d2")])), all(sd_$y2[sd_$y2 == 1] == 1 & sd_$avA[sd_$y2 == 1] == 1))

## ---- reference fits without u: stage 1 (coxph, from jd) and stage 2 on the FULL data (fit_mnl, availability as in rebuild_main.R)
mnl_avail_os <- mnl_avail; mnl_avail <- function(X, alts) cbind(A = X$avail_A == 1, B = X$avail_B == 1, O = X$avail_orig == 1)[, alts, drop = FALSE]
F2 <- tryCatch(fit_mnl(M, dsn, "stage 2 reference, no theta"), finally = { mnl_avail <- mnl_avail_os })
cat("stage-2 reference converged; terms", length(F2$b), "\n")

saveRDS(list(sd = sd_, sd1 = sd1, m2 = m2, s2 = s2, X1c = J$X1c, dsn = dsn, roles = J$roles, cref = J$cref, bref1 = J$bref,
             ref2_b = F2$b, ref2_se = sqrt(diag(F2$V)), states = J$states, disp = disp, rate = RATE), file.path(OUTJ, "standata.rds"))
cat("saved standata.rds\n")
