## red-team scratch check (seed 123 via boot_weights): relate boot O diffs to dispute 3058's Bayesian-bootstrap weight
suppressPackageStartupMessages(library(data.table))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
B <- s2_base("output_init/paper/builds/w1_fmid"); dump <- readRDS("output_init/dumps/long_init_bon_w1d_relyear_fmid.rds")
disp_all <- sort(unique(c(as.data.table(dump$D)$disp, B$X$dispnum))); MM <- boot_weights(disp_all, 500)
x <- as.data.table(readRDS("output_init/paper/loo_theta_v2b/loo_boot_draws.rds")$rows)[full_fit_ok == TRUE]
x[, w3058 := vapply(draw, function(b) MM[[b]][["3058"]], 0)]
for (d in c(4283, 4339, 374)) x[, (paste0("w", d)) := vapply(draw, function(b) MM[[b]][[as.character(d)]], 0)]
x[, dO511 := `loo511:O:theta` - `full511:O:theta`]; x[, dO457 := `loo457:O:theta` - `full457:O:theta`]
cat("cor(w3058, full511 O) =", cor(x$w3058, x$`full511:O:theta`), "\n")
cat("cor(w3058, dO511) =", cor(x$w3058, x$dO511), "\n")
print(summary(lm(dO511 ~ w3058, x))$coef)
print(summary(lm(`full511:O:theta` ~ w3058, x))$coef)
cat("cor(w4283, dO457) =", cor(x$w4283, x$dO457), " cor(w4339,dO457)=", cor(x$w4339, x$dO457), " cor(w374,dO457)=", cor(x$w374, x$dO457), "\n")
print(quantile(x$dO511, c(.025,.5,.975))); print(quantile(x$dO457, c(.025,.5,.975)))
cat("share of draws dO457 < 0:", mean(x$dO457 < 0), "; dO511<0:", mean(x$dO511 < 0), "\n")
cat("A full511 boot median vs point; B loo457 pct:", median(x$`full511:A:theta`), quantile(x$`loo457:B:theta`, c(.025,.975)), "\n")
