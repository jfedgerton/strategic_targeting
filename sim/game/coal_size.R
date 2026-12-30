## sim/game/coal_size.R -- Dec 29 2026 (Jared): is coalition size associated with target power? Main 1/n stage-1 export, fatal MIDs,
## window 1, BOOKraw. Each onset co-starter is its own stratum (weight 1/n, times 1/k for k first-year targets), so in a coalition-war
## stratum n*k = 1/wt. Log capability of the chosen target: Mj = Mi - dM * S_M (S_M = 3.2682, gaps are attacker - target).
## Prints the columns first, then groups co-starters into coalitions by any dispute-id column it finds. Descriptive only; small N.
suppressMessages(library(data.table)); set.seed(123)
S_M <- 3.2682
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X)
stopifnot(identical(e$spec, "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"))
cat("cols:", paste(names(X), collapse = " "), "\n")
cat("other list items:", paste(setdiff(names(e), "X"), collapse = " "), "\n")
dM_c <- intersect(c("dM_coal", "dM"), names(X))[1]; stopifnot(!is.na(dM_c))
W <- X[alt == 2L & chosen == 1L]
cat(sprintf("coalition-war rows (co-starter x target): %d | strata %d\n", nrow(W), uniqueN(W$sid)))
W[, `:=`(Mi = Mi_coal, Mj = Mi_coal - get(dM_c) * S_M, nk = round(1 / wt, 6))]
idc <- grep("disp|mid|cl_|clus|dyad|war_id|event", names(W), value = TRUE, ignore.case = TRUE)
cat("candidate id columns:", paste(idc, collapse = " "), "\n")
print(W[, .N, by = nk][order(nk)])
for (ic in idc) {
  if (!is.atomic(W[[ic]]) || uniqueN(W[[ic]]) < 5) next
  G <- W[, .(n_costart = uniqueN(sid), lead_M = max(Mi), sum_M = log(sum(exp(unique(Mi)))), target_M = mean(Mj),
             nk_med = median(nk)), by = ic]
  G[, `:=`(target_minus_lead = target_M - lead_M, coal_minus_target = sum_M - target_M)]
  cat(sprintf("\n== grouped by %s: %d coalitions | size: %s\n", ic, nrow(G), paste(names(table(G$n_costart)), table(G$n_costart), sep = ":", collapse = " ")))
  ct <- function(a, b) { r <- suppressWarnings(cor.test(a, b, method = "spearman", exact = FALSE)); sprintf("rho %.2f (p %.3f)", r$estimate, r$p.value) }
  cat("size vs target log capability:          ", ct(G$n_costart, G$target_M), "\n")
  cat("size vs target minus strongest member:  ", ct(G$n_costart, G$target_minus_lead), "\n")
  cat("size vs coalition total minus target:   ", ct(G$n_costart, G$coal_minus_target), "\n")
  print(G[, .(coalitions = .N, target_M = mean(target_M), target_minus_lead = mean(target_minus_lead), coal_minus_target = mean(coal_minus_target)),
          by = .(size = pmin(n_costart, 4L))][order(size)], digits = 3)
  fwrite(G, sprintf("sim/game/data/coal_size_by_%s.csv", ic))
}
