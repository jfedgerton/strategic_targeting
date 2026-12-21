## Joint model, recovery simulation (one replicate per call).
## Usage: Rscript joint_recovery.R <scenario: lam_on | lam_off> <rep>
## Truth: beta, alpha, gamma = the u = 0 / lam = 0 optimum on the real data (fidelity check);
##        sigma_u = 0.43 and lam = (2.4, 2.6, 2.9) from the timing run (lam_on), or lam = 0 (lam_off).
## Outcomes are simulated on the real covariates (stage-2 subsample rows, with the same offset), then the model is refit.
## Output: .cache/joint/recovery/<scenario>_<rep>.rds (truth, posterior summary, diagnostics)
suppressPackageStartupMessages({library(cmdstanr); library(data.table); library(posterior)})
args <- commandArgs(trailingOnly = TRUE); SCN <- args[1]; REP <- as.integer(args[2]); stopifnot(SCN %in% c("lam_on", "lam_off"), is.finite(REP))
OUTJ <- Sys.getenv("JOINT_DIR", "/root/claude-science-work/claude-042486f3/.cache/joint"); dir.create(file.path(OUTJ, "recovery"), showWarnings = FALSE)
if (file.exists(file.path(OUTJ, "cmdstan_path.txt"))) set_cmdstan_path(readLines(file.path(OUTJ, "cmdstan_path.txt")))
mod <- cmdstan_model(file.path(OUTJ, "joint_model.stan"), dir = OUTJ)
P <- readRDS(file.path(OUTJ, "standata.rds")); sd_ <- P$sd
set.seed(123 + 1000L * (SCN == "lam_off") + REP)

## ---- truth
o <- mod$optimize(data = modifyList(sd_, list(est_u = 0L, est_lam = 0L)), seed = 123, algorithm = "lbfgs", iter = 20000, tol_rel_grad = 1e-10, refresh = 0)
e <- o$mle(); gv <- function(p) unname(e[grepl(paste0("^", p, "(\\[|$)"), names(e))])
tr <- list(beta = gv("beta"), aA = gv("aA"), aB = gv("aB"), aO = gv("aO"), gA = gv("gA"), gB = gv("gB"), gO = gv("gO"),
           sigma_u = 0.43, lam = if (SCN == "lam_on") c(2.4, 2.6, 2.9) else c(0, 0, 0))
u <- rnorm(sd_$S, 0, tr$sigma_u)

## ---- simulate stage 1 (one choice per stratum) and stage 2 (one outcome per row)
eta <- drop(sd_$X1 %*% tr$beta) + u[sd_$st1]; gch <- integer(sd_$G1)
for (g in seq_len(sd_$G1)) { r <- sd_$g_start[g]:sd_$g_end[g]; p <- exp(eta[r] - max(eta[r])); gch[g] <- r[sample.int(length(r), 1, prob = p)] }
ub <- drop(sd_$TSW %*% u)[sd_$d2]
U <- cbind(0, tr$aA + sd_$off + drop(sd_$ZA %*% tr$gA) + tr$lam[1] * ub, tr$aB + sd_$off + drop(sd_$ZB %*% tr$gB) + tr$lam[2] * ub,
           tr$aO + sd_$off + drop(sd_$ZO %*% tr$gO) + tr$lam[3] * ub)
U[, 2][sd_$avA == 0] <- -Inf; U[, 3][sd_$avB == 0] <- -Inf; U[, 4][sd_$avO == 0] <- -Inf
PR <- exp(U - apply(U, 1, max)); PR <- PR / rowSums(PR)
y2 <- apply(PR, 1, function(p) sample.int(4, 1, prob = p)) - 1L
stopifnot(all(sd_$avA[y2 == 1] == 1), all(sd_$avB[y2 == 2] == 1), all(sd_$avO[y2 == 3] == 1))
sim <- modifyList(sd_, list(g_ch = gch, y2 = y2))
cat(SCN, REP, "| simulated joins A/B/O:", sum(y2 == 1), sum(y2 == 2), sum(y2 == 3), "\n")

## ---- refit
ft <- mod$sample(data = sim, seed = 123, chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 1000, refresh = 200,
                 output_dir = file.path(OUTJ, "recovery"))
truth <- c(setNames(tr$beta, paste0("beta[", seq_along(tr$beta), "]")), sigma_u = tr$sigma_u, setNames(tr$lam, paste0("lam[", 1:3, "]")))
sm <- as.data.table(ft$summary(names(truth), mean, ~quantile(.x, c(0.025, 0.975)), rhat, ess_bulk))
setnames(sm, c("2.5%", "97.5%"), c("lo", "hi")); sm[, truth := truth[variable]][, covered := lo <= truth & truth <= hi][, bias := mean - truth]
saveRDS(list(scenario = SCN, rep = REP, summary = sm, diag = ft$diagnostic_summary(), joins = table(y2)), file.path(OUTJ, "recovery", sprintf("%s_%02d.rds", SCN, REP)))
print(sm[variable %in% c("sigma_u", "lam[1]", "lam[2]", "lam[3]")])
