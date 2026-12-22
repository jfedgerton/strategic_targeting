## Joint stage 1-2 model, converged pilot (Roar). Model: shared target random effect u + stage-2 dispute random intercept v.
## Usage (from the repo root): Rscript joint/joint_fit.R [chains] [warmup] [draws]
## Inputs: joint/standata.rds (built in the cloud by joint_build.R + joint_prep.R), joint/joint_model.stan
## Outputs: joint/out/fit_<stamp>.rds (cmdstanr fit), joint/out/summary_<stamp>.csv, joint/out/session_<stamp>.txt
suppressPackageStartupMessages({library(cmdstanr); library(data.table); library(posterior)})
if (dir.exists("joint/cmdstan/cmdstan-2.38.0")) set_cmdstan_path("joint/cmdstan/cmdstan-2.38.0")   # project-local build (gcc 13.4)
a <- commandArgs(trailingOnly = TRUE); CH <- if (length(a) >= 1) as.integer(a[1]) else 4L
WU <- if (length(a) >= 2) as.integer(a[2]) else 1000L; DR <- if (length(a) >= 3) as.integer(a[3]) else 1000L
stopifnot(file.exists("joint/standata.rds"), file.exists("joint/joint_model.stan"))
OUT <- "joint/out"; dir.create(OUT, showWarnings = FALSE); STAMP <- format(Sys.time(), "%Y%m%d_%H%M")
P <- readRDS("joint/standata.rds"); sdv <- modifyList(P$sd, list(est_u = 1L, est_lam = 1L, est_v = 1L))
stopifnot(sdv$N1 == 59859L, sdv$G1 == 508L, sdv$N2 == 35283L)   # the data the cloud pilot used
mod <- cmdstan_model("joint/joint_model.stan", dir = OUT)
cat("chains", CH, "warmup", WU, "draws", DR, "| cmdstan", cmdstan_version(), "\n")
t0 <- Sys.time()
fit <- mod$sample(data = sdv, seed = 123, chains = CH, parallel_chains = CH, iter_warmup = WU, iter_sampling = DR, refresh = 100, output_dir = OUT)
cat("elapsed min:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
## key quantities; stage-1 and stage-2 slopes back on the original scale
vars <- c("sigma_u", "sigma_v", "lam", "lam_BA", "lam_OA")
sm <- as.data.table(fit$summary(vars, mean, sd, ~quantile(.x, c(0.025, 0.975)), "rhat", "ess_bulk", "ess_tail"))
dr <- as_draws_matrix(fit$draws(c("beta", "gA", "gB", "gO")))
back <- function(pre, sc, nm) { x <- dr[, paste0(pre, "[", seq_along(sc), "]"), drop = FALSE]; x <- sweep(x, 2, sc, "/")
  data.table(variable = paste0(pre, ":", nm), mean = colMeans(x), sd = apply(x, 2, sd), `2.5%` = apply(x, 2, quantile, 0.025), `97.5%` = apply(x, 2, quantile, 0.975)) }
sl <- rbind(back("beta", P$sd1, P$X1c), back("gA", P$s2[P$dsn$A], P$dsn$A), back("gB", P$s2[P$dsn$B], P$dsn$B), back("gO", P$s2[P$dsn$O], P$dsn$O))
fwrite(rbind(sm, sl, fill = TRUE), file.path(OUT, paste0("summary_", STAMP, ".csv")))
print(sm); print(fit$diagnostic_summary())
fit$save_object(file.path(OUT, paste0("fit_", STAMP, ".rds")))
writeLines(c(capture.output(sessionInfo()), paste("cmdstan", cmdstan_version())), file.path(OUT, paste0("session_", STAMP, ".txt")))
