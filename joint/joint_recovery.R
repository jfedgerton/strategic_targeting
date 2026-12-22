## Joint model, recovery simulation (audit J-11), one replicate per call.
## Usage (repo root): Rscript joint/joint_recovery.R <scenario> <rep>
##   a      truth with dispute RE (sigma_v from the pilot) and the pilot's lambda; fitted WITH v
##   b      same truth; fitted WITHOUT v (does the positive no-v sign appear?)
##   c03    v correlated with ubar (rho = 0.3); fitted with independent v (bias in lambda levels vs v-free contrasts)
##   c05    as c03 with rho = 0.5
##   d      lambda = 0, with v; fitted with v (false detection)
## Truth = posterior means of the cloud pilot with v (joint/pilot_truth.rds); lambda overridden in d.
## Outcomes are simulated on the FULL stage-2 rows, then stay-out rows are subsampled at 5% with the log(1/0.05) offset, so the
## offset is tested. Known limits (audit C): the stage-1 coalition flag and the stage-2 risk sets are held at their observed values.
## Output: joint/out/recovery/<scenario>_<rep>.rds and .csv (truth, posterior mean, 95% interval, coverage, R-hat, ESS)
suppressPackageStartupMessages({library(cmdstanr); library(data.table); library(posterior)})
if (dir.exists("joint/cmdstan/cmdstan-2.38.0")) set_cmdstan_path("joint/cmdstan/cmdstan-2.38.0")   # project-local build (gcc 13.4)
a <- commandArgs(trailingOnly = TRUE); SCN <- a[1]; REP <- as.integer(a[2])
stopifnot(SCN %in% c("a", "b", "c03", "c05", "d"), is.finite(REP))
OUT <- "joint/out/recovery"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
mod <- cmdstan_model("joint/joint_model.stan", dir = "joint/out")
P <- readRDS("joint/standata.rds"); J <- readRDS("joint/jd.rds"); TR <- readRDS("joint/pilot_truth.rds")
set.seed(123 + 100L * match(SCN, c("a", "b", "c03", "c05", "d")) + REP)
lam <- if (SCN == "d") c(0, 0, 0) else TR$lam
rho <- c(a = 0, b = 0, c03 = 0.3, c05 = 0.5, d = 0)[[SCN]]

## ---- full stage-2 rows, standardized with the prep constants
M <- copy(J$s2); dsn <- P$dsn
Zf <- function(vs) sweep(sweep(as.matrix(M[, vs, with = FALSE]), 2, P$m2[vs]), 2, P$s2[vs], "/")
disp <- sort(unique(M$dispnum)); sidx <- match(J$TS$ccode, P$states); stopifnot(!anyNA(sidx))
TSW <- matrix(0, length(disp), length(P$states)); TSd <- J$TS[dispnum %in% disp]
TSW[cbind(match(TSd$dispnum, disp), match(TSd$ccode, P$states))] <- 1; TSW <- TSW / rowSums(TSW); stopifnot(all(abs(rowSums(TSW) - 1) < 1e-12))
dI <- match(M$dispnum, disp)

## ---- truth draws: u (states), v (disputes; correlated with ubar in c03/c05)
u <- rnorm(length(P$states), 0, TR$sigma_u); ub <- drop(TSW %*% u)
zu <- (ub - mean(ub)) / sd(ub); v <- TR$sigma_v * (rho * zu + sqrt(1 - rho^2) * rnorm(length(disp)))

## ---- stage 1: one simulated choice per decision
s1 <- P$sd; eta <- drop(s1$X1 %*% TR$beta) + u[s1$st1]; gch <- integer(s1$G1)
for (g in seq_len(s1$G1)) { r <- s1$g_start[g]:s1$g_end[g]; p <- exp(eta[r] - max(eta[r])); gch[g] <- r[sample.int(length(r), 1, prob = p)] }

## ---- stage 2: simulate on every row (no offset: the full data), availability as built
LA <- drop(Zf(dsn$A) %*% TR$gA) + lam[1] * ub[dI] + v[dI]
LB <- drop(Zf(dsn$B) %*% TR$gB) + lam[2] * ub[dI] + v[dI]
LO <- drop(Zf(dsn$O) %*% TR$gO) + lam[3] * ub[dI] + v[dI]
## intercepts calibrated so expected join counts match the observed ones (the pilot's intercepts belong to the pre-fix standardization)
obs <- c(A = sum(M$y == "A"), B = sum(M$y == "B"), O = sum(M$y == "orig")); ai <- c(A = TR$aA, B = TR$aB, O = TR$aO)
pr <- function(ai) { EA <- ifelse(M$avail_A == 1, exp(ai["A"] + LA), 0); EB <- ifelse(M$avail_B == 1, exp(ai["B"] + LB), 0)
  EO <- ifelse(M$avail_orig == 1, exp(ai["O"] + LO), 0); den <- 1 + EA + EB + EO; list(EA = EA, EB = EB, EO = EO, den = den) }
for (it in 1:30) { q <- pr(ai); ex <- c(A = sum(q$EA / q$den), B = sum(q$EB / q$den), O = sum(q$EO / q$den)); ai <- ai + log(obs / ex) }
stopifnot(all(abs(ex / obs - 1) < 0.01)); cat("calibrated intercepts:", round(ai, 2), "| expected joins:", round(ex), "\n")
TR$aA <- unname(ai["A"]); TR$aB <- unname(ai["B"]); TR$aO <- unname(ai["O"])
q <- pr(ai); EA <- q$EA; EB <- q$EB; EO <- q$EO
den <- 1 + EA + EB + EO; cu <- runif(nrow(M))
y <- ifelse(cu < 1 / den, 0L, ifelse(cu < (1 + EA) / den, 1L, ifelse(cu < (1 + EA + EB) / den, 2L, 3L)))
stopifnot(all(M$avail_A[y == 1] == 1), all(M$avail_B[y == 2] == 1), all(M$avail_orig[y == 3] == 1))
cat(SCN, REP, "| simulated joins A/B/O:", sum(y == 1), sum(y == 2), sum(y == 3), "| observed: 102 153 62\n")

## ---- subsample stay-out rows at the prep rate, build the Stan data
keep <- y != 0L | runif(nrow(M)) < P$rate; Ms <- M[keep]; ys <- y[keep]
dS <- sort(unique(Ms$dispnum)); TWs <- TSW[match(dS, disp), , drop = FALSE]
Zs <- function(vs) sweep(sweep(as.matrix(Ms[, vs, with = FALSE]), 2, P$m2[vs]), 2, P$s2[vs], "/")
sim <- modifyList(s1, list(g_ch = gch, N2 = nrow(Ms), ZA = unname(Zs(dsn$A)), ZB = unname(Zs(dsn$B)), ZO = unname(Zs(dsn$O)),
                           avA = as.integer(Ms$avail_A), avB = as.integer(Ms$avail_B), avO = as.integer(Ms$avail_orig), y2 = ys,
                           D = length(dS), d2 = match(Ms$dispnum, dS), TSW = TWs, off = log(1 / P$rate),
                           est_u = 1L, est_lam = 1L, est_v = as.integer(SCN != "b"), use_s1 = 1L, use_s2 = 1L))

## ---- refit
ft <- mod$sample(data = sim, seed = 123, chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 1000, refresh = 200,
                 output_dir = OUT)
truth <- c(`sigma_u[1]` = TR$sigma_u, `sigma_v[1]` = TR$sigma_v, `lam[1]` = lam[1], `lam[2]` = lam[2], `lam[3]` = lam[3],
           lam_BA = lam[2] - lam[1], lam_OA = lam[3] - lam[1], setNames(TR$beta, paste0("beta[", seq_along(TR$beta), "]")))
if (SCN == "b") truth <- truth[names(truth) != "sigma_v[1]"]
sm <- as.data.table(ft$summary(names(truth), mean, ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk"))
setnames(sm, c("2.5%", "97.5%"), c("lo", "hi")); sm[, truth := truth[variable]][, covered := lo <= truth & truth <= hi][, bias := mean - truth]
sm[, `:=`(scenario = SCN, rep = REP)]
fwrite(sm, file.path(OUT, sprintf("%s_%02d.csv", SCN, REP)))
saveRDS(list(summary = sm, diag = ft$diagnostic_summary(), joins = table(ys), rho = rho), file.path(OUT, sprintf("%s_%02d.rds", SCN, REP)))
print(sm[!grepl("^beta", variable)]); cat("beta coverage:", sm[grepl("^beta", variable), mean(covered)], "\n")
