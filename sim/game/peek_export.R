## sim/game/peek_export.R -- Dec 29 2026: structure of the 1/n stage-1 export (for the targeting-game simulation's choice sets)
suppressMessages(library(data.table))
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); cat("list names:", paste(names(e), collapse = " "), "\n")
X <- as.data.table(e$X); cat("dim:", dim(X), "\n"); cat("cols:", paste(names(X), collapse = " "), "\n")
print(X[, .N, by = alt]); cat("SURF:", paste(e$SURF, collapse = " "), "\n")
print(head(X[, c("sid", "alt", "chosen", "wt", e$SURF), with = FALSE], 8))
cat("strata:", uniqueN(X$sid), "| war strata:", uniqueN(X[chosen == 1 & alt != "none" & alt != "stay", sid]), "\n")
for (nm in setdiff(names(e), "X")) { v <- e[[nm]]; if (is.atomic(v) && length(v) <= 20) cat(nm, ":", paste(head(v, 20), collapse = " "), "\n") }
