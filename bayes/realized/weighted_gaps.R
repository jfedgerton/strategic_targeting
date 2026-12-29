## bayes/realized/weighted_gaps.R -- realized stage-1 gaps weighted as the main frame (lead1n: onset co-starters 1/n), next to the
## unweighted versions used in realized_tests.R / realized_gaps.R (PI Dec 28 2026: match the ABM to the main frame's weighting).
## Gaps per SD of the gap over all stage-1 alternatives; > 0 = target weaker (material) / less embedded (relational).
suppressMessages(library(data.table))
X <- as.data.table(readRDS("bayes/out_fp_fmid/s1_export.rds")$X)
W <- X[grepl("^e", sid) & alt > 0L]
W[, `:=`(gM = fifelse(alt == 1L, dM_bil, dM_coal), gR = fifelse(alt == 1L, dR_bil, dR_coal))]
ch <- W[chosen == 1L]; stopifnot(nrow(ch) == 539L, all(ch$wt > 0))
sM <- sd(W$gM); sR <- sd(W$gR)
av <- merge(W[chosen == 0L, .(sid, alt, gM, gR)], ch[, .(sid, alt)], by = c("sid", "alt"))[,
  .(aM = mean(gM), aR = mean(gR), aW = mean(gM > 0), aL = mean(gR > 0), aD = mean(gM < 0 & gR > 0)), by = sid]
ch <- merge(ch, av, by = "sid"); stopifnot(nrow(ch) == 539L)
out <- ch[, .(rows = .N, weight_sum = sum(wt), disputes = uniqueN(clus),
  weaker_w = weighted.mean(gM > 0, wt), weaker_u = mean(gM > 0), weaker_avail_w = weighted.mean(aW, wt),
  lessemb_w = weighted.mean(gR > 0, wt), lessemb_u = mean(gR > 0), lessemb_avail_w = weighted.mean(aL, wt),
  diag_w = weighted.mean(gM < 0 & gR > 0, wt), diag_avail_w = weighted.mean(aD, wt),
  dM_w = weighted.mean(gM, wt) / sM, dM_u = mean(gM) / sM, dM_avail_w = weighted.mean(aM, wt) / sM,
  dR_w = weighted.mean(gR, wt) / sR, dR_u = mean(gR) / sR, dR_avail_w = weighted.mean(aR, wt) / sR),
  by = .(mode = fifelse(alt == 2L, "Coalition", "Solo"))]
fwrite(out, "bayes/realized/weighted_gaps.csv")
print(t(out))
cat("coalition decision weights:\n"); print(table(round(ch[alt == 2L]$wt, 3)))
