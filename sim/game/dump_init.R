## sim/game/dump_init.R -- Dec 29 2026: per-stratum leader capability (Mi) and centrality (Rz) of the main 1/n stage-1 frame, for game v2.1.
## Stratum ids s match sim/game/dump_gaps.R (order of first appearance in the export). Writes sim/game/data/s1_init.csv.gz.
suppressMessages(library(data.table))
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X)
stopifnot(identical(e$spec, "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"))
st <- unique(X[, .(sid)])
I <- X[alt == 1L, .(Mi = Mi_bil[1], Rz = Rz_bil[1], nMi = uniqueN(Mi_bil), nRz = uniqueN(Rz_bil)), by = sid]
C <- X[alt == 2L, .(Mic = Mi_coal[1], Rzc = Rz_coal[1]), by = sid]; I <- merge(I, C, by = "sid")
stopifnot(nrow(I) == nrow(st), all(I$nMi == 1L), all(I$nRz == 1L), max(abs(I$Mi - I$Mic)) < 1e-12, max(abs(I$Rz - I$Rzc)) < 1e-12, !anyNA(I$Mi), !anyNA(I$Rz))
I[, s := match(sid, st$sid)]
fwrite(I[order(s), .(s, Mi = round(Mi, 6), Rz = round(Rz, 6))], "sim/game/data/s1_init.csv.gz")
cat(sprintf("strata %d | Mi mean %.3f sd %.3f | Rz mean %.3f sd %.3f | cor %.3f\n", nrow(I), mean(I$Mi), sd(I$Mi), mean(I$Rz), sd(I$Rz), cor(I$Mi, I$Rz)))
