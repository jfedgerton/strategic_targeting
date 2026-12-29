## sim/game/check_modes.R -- Dec 29 2026: do the solo (alt 1) and coalition (alt 2) rows of the 1/n export hold the same targets and gaps?
suppressMessages(library(data.table))
X <- as.data.table(readRDS("bayes/out_fp_fmid/s1_export.rds")$X)
B <- X[alt == 1L, .(sid, c2, dM = dM_bil, dR = dR_bil, r = seq_len(.N)), by = sid][, sid := NULL]
C <- X[alt == 2L, .(sid, c2, dMc = dM_coal, dRc = dR_coal, r = seq_len(.N)), by = sid][, sid := NULL]
cat("same target in same slot:", mean(B$c2 == C$c2), "\n")
m <- merge(B, C, by = c("sid", "c2", "r"))
cat("matched rows:", nrow(m), "of", nrow(B), "\n")
print(m[, .(cor_dM = cor(dM, dMc), cor_dR = cor(dR, dRc), sd_dM = sd(dM), sd_dMc = sd(dMc), sd_dR = sd(dR), sd_dRc = sd(dRc),
            mean_diff_dM = mean(dMc - dM), mean_diff_dR = mean(dRc - dR), max_abs_diff_dM = max(abs(dMc - dM)), max_abs_diff_dR = max(abs(dRc - dR)))])
print(summary(lm(dMc ~ dM, m))$coef); print(summary(lm(dRc ~ dR, m))$coef)
