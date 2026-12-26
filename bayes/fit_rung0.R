## bayes/fit_rung0.R -- fit Bayes rung 0 (bayes/rung0.stan) on bayes/export_rung0.R's real-data inputs and compare with the frequentist fits.
## Question (plan doc, rung 0): does Stan reproduce the frequentist point fits?
##   Stage 1 comparator: b_sampled, the coxph fit of R/s1_stayout.R on the SAME sampled design (same rows, offset and weights) -> should match
##   to MCMC noise plus a little prior shrinkage.
##   Stage 2 comparator: fit_mnl on ALL monthly rows (scaled parameters); Stan sees the stay-out subsample with the offset, so differences of a
##   few tenths of a posterior SD are expected from the subsample alone.
## Writes rung0_compare.csv (term, stage, ref, post_mean, post_sd, q2.5, q97.5, z = (post_mean - ref) / post_sd, rhat, ess_bulk),
## rung0_role_utility.csv (posterior U[role, point] summaries) and rung0_draws.rds (all draws of b1, gA, gB, gO, a*, U).
## Usage (repo root): Rscript bayes/fit_rung0.R --in=<dir with rung0_standata.rds> [--chains=4] [--iter=1000] [--seed=123]
suppressPackageStartupMessages({ library(data.table); library(cmdstanr) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
IN <- opt("in"); CH <- as.integer(opt("chains", "4")); IT <- as.integer(opt("iter", "1000")); SEED <- as.integer(opt("seed", "123"))
stopifnot(!is.null(IN), file.exists(file.path(IN, "rung0_standata.rds")), file.exists("bayes/rung0.stan"))
say <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); cat(s, "\n"); cat(s, "\n", file = file.path(IN, "fit_rung0.log"), append = TRUE) }
S <- readRDS(file.path(IN, "rung0_standata.rds"))
say("cmdstan %s | cmdstanr %s | N1 %d (G1 %d) | N2 %d of %d | rate2 %.3f", cmdstan_version(), packageVersion("cmdstanr"), S$sd$N1, S$sd$G1, S$sd$N2, S$n2_full, S$rate2)

m <- cmdstan_model("bayes/rung0.stan", dir = IN)
fit <- m$sample(data = S$sd, chains = CH, parallel_chains = CH, iter_warmup = IT, iter_sampling = IT, seed = SEED, refresh = 200)
dg <- fit$diagnostic_summary(); say("divergences %d | max treedepth hits %d | E-BFMI min %.2f", sum(dg$num_divergent), sum(dg$num_max_treedepth), min(dg$ebfmi))

pars1 <- sprintf("b1[%d]", seq_len(S$sd$K1))
pars2 <- c(unlist(lapply(c("A", "B", "O"), function(al) c(sprintf("a%s", al), sprintf("g%s[%d]", al, seq_along(S$cols2[[al]]))))))
sm <- as.data.table(fit$summary(c(pars1, pars2), "mean", "sd", ~quantile(.x, c(.025, .975)), "rhat", "ess_bulk"))
setnames(sm, c("variable", "mean", "sd", "q2.5", "q97.5", "rhat", "ess_bulk"))
## references in the same order and scale
r1 <- data.table(variable = pars1, stage = "S1", term = S$cols1, ref = unname(S$ref1))
r2 <- rbindlist(lapply(c("A", "B", "O"), function(al) data.table(variable = c(sprintf("a%s", al), sprintf("g%s[%d]", al, seq_along(S$cols2[[al]]))),
                                                                 stage = "S2", term = paste0(al, ":", c("(int@mean)", S$cols2[[al]])))))
r2 <- merge(r2, S$ref2[, .(term, ref = b_scaled, ref_se = se_scaled)], by = "term", all.x = TRUE, sort = FALSE); stopifnot(!anyNA(r2$ref))
CMP <- merge(rbind(r1, r2, fill = TRUE), sm, by = "variable", sort = FALSE)[, z := (mean - ref) / sd]
fwrite(CMP, file.path(IN, "rung0_compare.csv"))
surf <- grepl("dM|dR", CMP$term)
say("max R-hat %.3f | min bulk ESS %.0f", max(CMP$rhat), min(CMP$ess_bulk))
for (st in c("S1", "S2")) say("%s: |z| median %.2f, max %.2f (%s); surface terms |z| max %.2f; share of reference values inside the 95%% interval %.3f",
                              st, CMP[stage == st, median(abs(z))], CMP[stage == st, max(abs(z))], CMP[stage == st][which.max(abs(z)), term],
                              CMP[stage == st & surf, max(abs(z))], CMP[stage == st, mean(ref >= q2.5 & ref <= q97.5)])
U <- as.data.table(fit$summary("U", "mean", "sd", ~quantile(.x, c(.025, .975))))
fwrite(U, file.path(IN, "rung0_role_utility.csv"))
saveRDS(fit$draws(c(pars1, pars2, "U"), format = "draws_df"), file.path(IN, "rung0_draws.rds"))
say("RUNG0_FIT_DONE")
