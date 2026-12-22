## Joint model, fidelity check: with u = 0 and lam = 0 the Stan optimum must reproduce
## (a) the stage-1 coxph point fit (exact: same likelihood, flat-ish prior) and
## (b) the full-data stage-2 fit_mnl slopes, up to the noise of the 5% stay-out subsample.
## Run from the repo root (G-038: compiles the checked-out joint/joint_model.stan). Output: joint/out/joint_fidelity_check.csv
suppressPackageStartupMessages({library(cmdstanr); library(data.table)})
OUTJ <- "joint/out"; dir.create(OUTJ, showWarnings = FALSE, recursive = TRUE)
if (dir.exists("joint/cmdstan/cmdstan-2.38.0")) set_cmdstan_path("joint/cmdstan/cmdstan-2.38.0") else if (nzchar(Sys.getenv("CMDSTAN"))) set_cmdstan_path(Sys.getenv("CMDSTAN"))
mod <- cmdstan_model("joint/joint_model.stan", dir = OUTJ)
P <- readRDS("joint/standata.rds"); sd0 <- P$sd; sd0$est_u <- 0L; sd0$est_lam <- 0L; sd0$est_v <- 0L   # J-12: current Stan file needs est_v
o <- mod$optimize(data = sd0, seed = 123, algorithm = "lbfgs", iter = 20000, tol_rel_grad = 1e-10, refresh = 0)
est <- o$mle()
b1 <- est[grepl("^beta\\[", names(est))] / P$sd1; names(b1) <- P$X1c
chk1 <- data.table(stage = "S1", term = P$X1c, stan = b1, ref = P$bref1[P$X1c], ref_se = NA_real_)
g <- function(al, vs, pre) { x <- est[grepl(paste0("^", pre, "\\["), names(est))] / P$s2[vs]
  data.table(stage = paste0("S2:", al), term = vs, stan = x, ref = P$ref2_b[paste0(al, ":", vs)], ref_se = P$ref2_se[paste0(al, ":", vs)]) }
## J-12: intercepts at the full-data covariate means are the direct test of the subsample offset
ic <- data.table(stage = paste0("S2:", c("A", "B", "O")), term = "(int@mean)", stan = unname(est[c("aA", "aB", "aO")]),
                 ref = unname(P$ref2_b[c("A:(int@mean)", "B:(int@mean)", "O:(int@mean)")]), ref_se = unname(P$ref2_se[c("A:(int@mean)", "B:(int@mean)", "O:(int@mean)")]))
chk <- rbind(chk1, ic, g("A", P$dsn$A, "gA"), g("B", P$dsn$B, "gB"), g("O", P$dsn$O, "gO"))
chk[, diff := stan - ref][, diff_in_se := diff / ref_se]
stopifnot(!anyNA(chk$ref))
cat("stage 1 max |stan - coxph|:", signif(chk[stage == "S1", max(abs(diff))], 3), "\n")
cat("stage 2 |diff| / SE: median", round(chk[stage != "S1", median(abs(diff_in_se))], 3), "max", round(chk[stage != "S1", max(abs(diff_in_se))], 3), "\n")
print(chk[term == "(int@mean)"]); print(chk[stage != "S1"][order(-abs(diff_in_se))][1:8])
fwrite(chk, file.path(OUTJ, "joint_fidelity_check.csv"))
