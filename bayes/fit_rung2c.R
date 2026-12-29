## bayes/fit_rung2c.R -- fit Bayes rung 2c (bayes/rung2c.stan = rung 2b + AME-style sender x target term sig_uv * zu_i * zv_j, K = 1, in
## stage 1, shared by both modes; PI Dec 27: "I'd like to see it still"). Read sig_uv, U and the role contrasts; never zu / zv (sign not identified).
## Derived from bayes/fit_rung2b.R, whose header follows.
## bayes/fit_rung2b.R -- fit Bayes rung 2b (bayes/rung2b.stan = rung 2a + a stage-1 target random intercept per target state-era), Dec 27 2026
## (PI: "Yes let's see that too"). Read ONLY the role contrasts: with a target effect assumed independent of the gaps, the stage-1 slope levels
## are a blend of within- and between-target effects. Derived from bayes/fit_rung2a.R; everything below describes rung 2a.
## Rung 2a = rung 0's fixed role surfaces + a sender (belligerence) random effect per STATE shared by stage 1 (attack rows) and stage 2
## (every join option, loading lam_a > 0) + a stage-2 dispute random effect. No target random effect. One joint Bayesian likelihood.
## Needs an export with $ids$s1_c2 and $ids$s1_yr (bayes/export_rung0.R as of Dec 27 afternoon).
## Recovery (bayes/rung2a_recovery.py, Roar job 59163607 + diagnostic 59163608): stage 2, lam_a, sig_a, sig_e and the stage-1 dM slopes recover;
## the stage-1 dR LEVELS are biased low when target heterogeneity correlates with R, but the coalition - solo contrasts recover. So report
## role contrasts, not the stage-1 dR levels.
## Writes rung2c_compare.csv (rung 2a vs the rung-0 references, same layout as rung0_compare.csv), rung2c_role_utility.csv (U[role, point]),
## rung2c_contrasts.csv (posterior of each pairwise role contrast at the six gap points), rung2c_re.csv (lam_a, sig_a, sig_e), rung2c_draws.rds.
## Usage (repo root): Rscript bayes/fit_rung2c.R --in=<dir with rung0_standata.rds> [--chains=4] [--iter=1000] [--seed=123] [--sd_re=1]
suppressPackageStartupMessages({ library(data.table); library(cmdstanr) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
IN <- opt("in"); CH <- as.integer(opt("chains", "4")); IT <- as.integer(opt("iter", "1000")); SEED <- as.integer(opt("seed", "123"))
SDRE <- as.numeric(opt("sd_re", "1")); S1W <- opt("s1_weights", "offset"); stopifnot(S1W %in% c("offset", "weights"))
stopifnot(!is.null(IN), file.exists(file.path(IN, "rung0_standata.rds")), file.exists("bayes/rung2c.stan"))
say <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); cat(s, "\n"); cat(s, "\n", file = file.path(IN, "fit_rung2c.log"), append = TRUE) }
S <- readRDS(file.path(IN, "rung0_standata.rds"))
if (is.null(S$ids$s1_c2) || is.null(S$ids$s1_yr)) stop("this export has no target ids: rerun bayes/export_rung0.R (Dec 27 afternoon version)")
I <- S$ids; sd_ <- S$sd
stopifnot(length(I$s1_c1) == sd_$N1, length(I$s1_att) == sd_$N1, length(I$s2_ccode) == sd_$N2, length(I$s2_disp) == sd_$N2)

## ---- state and dispute indices ----------------------------------------------------------------------------------------------------------
## audit fix: targets that never decide still need a latent position (their sender effect is then prior-only)
states <- sort(unique(c(I$s1_c1, I$s2_ccode, I$s1_c2[I$s1_att == 1L]))); disps <- sort(unique(I$s2_disp))
sd_$NS <- length(states); sd_$s1_send <- match(I$s1_c1, states); sd_$s1_att <- as.integer(I$s1_att)
sd_$s2_cand <- match(I$s2_ccode, states); sd_$D2 <- length(disps); sd_$s2_disp <- match(I$s2_disp, disps); sd_$sd_re <- SDRE
stopifnot(!anyNA(sd_$s1_send), !anyNA(sd_$s2_cand), !anyNA(sd_$s2_disp))
## audit fix (Dec 27): the sampled no-war strata carried weight 1 / none_rate, which makes the posterior a pseudo-posterior (each such
## state-year counted 4 times, intervals too narrow). Exact alternative: outcome-based-sampling offset log(1 / rate) on every attack row of
## every stratum (no-war strata were kept with probability rate, war strata always), unit weights. --s1_weights=weights restores the old fit.
## Dec 28 2026 (PI; config/settled.R): war strata KEEP their co-starter weight (1/n, and 1/k for several onset targets); only the sampled
## no-war strata (weight 1 / rate) are reset to 1, with the outcome-based-sampling offset doing their job, so non-participants count in full
## without inflating the sample. (Before Dec 28 every stratum was set to 1, which discarded the co-starter weights.)
wmax <- max(sd_$w1); war_g <- sd_$w1 < wmax - 1e-8
stopifnot(wmax > 1, all(sd_$w1[war_g] > 0), all(sd_$w1[war_g] <= 1 + 1e-8), all(abs(sd_$w1[!war_g] - wmax) < 1e-8))
cat(sprintf("stage-1 strata: %d war (weights %s), %d no-war (weight %.2f)\n", sum(war_g),
            paste(names(table(round(sd_$w1[war_g], 3))), table(round(sd_$w1[war_g], 3)), sep = " x", collapse = ", "), sum(!war_g), wmax))
if (S1W == "offset") { RATE1 <- 1 / wmax; stopifnot(RATE1 > 0, RATE1 < 1)
  sd_$off1 <- sd_$off1 + ifelse(I$s1_att == 1L, log(1 / RATE1), 0); sd_$w1[!war_g] <- 1 } else RATE1 <- NA_real_
## target state-era: eras as in R/table1_figures.R (1816-1913, 1914-45, 1946-91, 1992-2014); 0 on the stay-out row
stopifnot(length(I$s1_c2) == sd_$N1, length(I$s1_yr) == sd_$N1, all(I$s1_c2[I$s1_att == 0L] == 0L), all(I$s1_c2[I$s1_att == 1L] > 0L))
era <- as.character(cut(I$s1_yr, c(1815, 1913, 1945, 1991, 2014), labels = c("1816-1913", "1914-1945", "1946-1991", "1992-2014"))); stopifnot(!anyNA(era))
tk <- ifelse(I$s1_att == 1L, paste(I$s1_c2, era), NA_character_); tlev <- sort(unique(na.omit(tk)))
sd_$SE <- length(tlev); sd_$s1_targ <- ifelse(is.na(tk), 0L, match(tk, tlev)); stopifnot(all(sd_$s1_targ[I$s1_att == 1L] > 0L))
nt <- table(sd_$s1_targ[sd_$s1_targ > 0L])
## target STATE on the decider-state index (for the multiplicative term); every target must be a known state
sd_$s1_tst <- ifelse(I$s1_att == 1L, match(I$s1_c2, states), 0L); stopifnot(!anyNA(sd_$s1_tst), all(sd_$s1_tst[I$s1_att == 1L] > 0L))
## each stage-1 stratum has one decider and exactly one stay-out row
chk <- data.table(g = rep(seq_len(sd_$G1), sd_$g_end - sd_$g_start + 1L), s = sd_$s1_send, att = sd_$s1_att)
stopifnot(chk[, uniqueN(s), by = g][, all(V1 == 1L)], chk[, sum(att == 0L), by = g][, all(V1 == 1L)])
n_s1 <- chk[, .(s = s[1]), by = g][, .N, by = s]
say("cmdstan %s | cmdstanr %s | N1 %d (G1 %d) | N2 %d | states %d (stage-1 deciders %d, median strata per decider %.0f) | disputes %d | target state-eras %d (median rows each %.0f) | sd_re %.2f | stage-1 sampling: %s (rate %.3f)",
    cmdstan_version(), packageVersion("cmdstanr"), sd_$N1, sd_$G1, sd_$N2, sd_$NS, nrow(n_s1), median(n_s1$N), sd_$D2, sd_$SE, median(as.numeric(nt)), SDRE, S1W, RATE1)

m <- cmdstan_model("bayes/rung2c.stan", dir = IN)
fit <- m$sample(data = sd_, chains = CH, parallel_chains = CH, iter_warmup = IT, iter_sampling = IT, seed = SEED, refresh = 200, adapt_delta = 0.95)
dg <- fit$diagnostic_summary(); say("divergences %d | max treedepth hits %d | E-BFMI min %.2f", sum(dg$num_divergent), sum(dg$num_max_treedepth), min(dg$ebfmi))

## ---- fixed effects vs the rung-0 references (same comparison as fit_rung0.R) ------------------------------------------------------------
pars1 <- sprintf("b1[%d]", seq_len(sd_$K1))
pars2 <- c(unlist(lapply(c("A", "B", "O"), function(al) c(sprintf("a%s", al), sprintf("g%s[%d]", al, seq_along(S$cols2[[al]]))))))
sm <- as.data.table(fit$summary(c(pars1, pars2), "mean", "sd", ~quantile(.x, c(.025, .975)), "rhat", "ess_bulk"))
setnames(sm, c("variable", "mean", "sd", "q2.5", "q97.5", "rhat", "ess_bulk"))
r1 <- data.table(variable = pars1, stage = "S1", term = S$cols1, ref = unname(S$ref1))
r2 <- rbindlist(lapply(c("A", "B", "O"), function(al) data.table(variable = c(sprintf("a%s", al), sprintf("g%s[%d]", al, seq_along(S$cols2[[al]]))),
                                                                 stage = "S2", term = paste0(al, ":", c("(int@mean)", S$cols2[[al]])))))
r2 <- merge(r2, S$ref2[, .(term, ref = b_scaled, ref_se = se_scaled)], by = "term", all.x = TRUE, sort = FALSE); stopifnot(!anyNA(r2$ref))
CMP <- merge(rbind(r1, r2, fill = TRUE), sm, by = "variable", sort = FALSE)[, z := (mean - ref) / sd]
fwrite(CMP, file.path(IN, "rung2c_compare.csv"))
surf <- grepl("dM|dR", CMP$term)
for (st in c("S1", "S2")) say("%s vs frequentist: |z| median %.2f, max %.2f (%s); surface terms |z| max %.2f (%s)", st,
                              CMP[stage == st, median(abs(z))], CMP[stage == st, max(abs(z))], CMP[stage == st][which.max(abs(z)), term],
                              CMP[stage == st & surf, max(abs(z))], CMP[stage == st & surf][which.max(abs(z)), term])

## ---- random effects ----------------------------------------------------------------------------------------------------------------------
RE <- as.data.table(fit$summary(c("lam_a", "sig_a", "sig_e", "sig_b", "sig_uv"), "mean", "sd", ~quantile(.x, c(.025, .975)), "rhat", "ess_bulk"))
fwrite(RE, file.path(IN, "rung2c_re.csv"))
for (i in seq_len(nrow(RE))) say("%s %.3f [%.3f, %.3f] R-hat %.3f ESS %.0f", RE$variable[i], RE$mean[i], RE[[4]][i], RE[[5]][i], RE$rhat[i], RE$ess_bulk[i])
all_rhat <- max(c(CMP$rhat, RE$rhat)); all_ess <- min(c(CMP$ess_bulk, RE$ess_bulk))
say("max R-hat %.3f | min bulk ESS %.0f", all_rhat, all_ess)

## ---- role utilities and every pairwise role contrast at the six gap points -----------------------------------------------------------
## roles: 1 solo, 2 coalition, 3 attacker-side joiner A, 4 defender-side joiner B, 5 co-originator O; points: M-1, M+1, R-1, R+1, diag(-1,+1), MR(+1,+1)
U <- as.data.table(fit$summary("U", "mean", "sd", ~quantile(.x, c(.025, .975))))
fwrite(U, file.path(IN, "rung2c_role_utility.csv"))
Ud <- fit$draws("U", format = "draws_matrix")
RN <- c("solo", "coal", "A", "B", "O"); PN <- c("M-1", "M+1", "R-1", "R+1", "diag", "MR")
CT <- rbindlist(lapply(combn(5, 2, simplify = FALSE), function(pr) rbindlist(lapply(1:6, function(p) {
  d <- Ud[, sprintf("U[%d,%d]", pr[2], p)] - Ud[, sprintf("U[%d,%d]", pr[1], p)]
  data.table(contrast = paste0(RN[pr[2]], "-", RN[pr[1]]), point = PN[p], mean = mean(d), q2.5 = quantile(d, .025), q97.5 = quantile(d, .975),
             p_gt0 = mean(d > 0)) }))))
fwrite(CT, file.path(IN, "rung2c_contrasts.csv"))
for (pt in PN) { x <- CT[contrast == "coal-solo" & point == pt]; say("coal-solo at %s: %.3f [%.3f, %.3f], P(>0) %.3f", pt, x$mean, x$q2.5, x$q97.5, x$p_gt0) }
saveRDS(fit$draws(c(pars1, pars2, "U", "lam_a", "sig_a", "sig_e", "sig_b", "sig_uv"), format = "draws_df"), file.path(IN, "rung2c_draws.rds"))
say("RUNG2C_FIT_DONE")
