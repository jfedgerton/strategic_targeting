## sim/game/peek_partners.R -- Dec 29 2026: structure of the stage-2 build (main frame, w1, fatal MIDs), to find each coalition attacker's partners
suppressMessages(library(data.table))
BD <- "output_full/stage2/builds/w1_fmid"; stopifnot(dir.exists(BD)); cat("files:", paste(list.files(BD), collapse = " "), "\n")
ONE <- as.data.table(readRDS(file.path(BD, "s2_oneshot_w1.rds"))); cat("ONE cols:", paste(names(ONE), collapse = " "), "\n"); print(table(ONE$y, useNA = "ifany"))
print(head(ONE[y != "none" & y != "out"], 5))
D <- readRDS(file.path(BD, "s2_disputes.rds")); D <- as.data.table(D); cat("disputes cols:", paste(names(D), collapse = " "), " rows", nrow(D), "\n"); print(head(D, 3))
SI <- readRDS(file.path(BD, "s2_surface_inputs.rds")); cat("SI items:", paste(names(SI), collapse = " "), "\n"); print(head(as.data.table(SI$PV), 3))
e <- readRDS("bayes/out_fp_fmid/s1_export.rds"); X <- as.data.table(e$X); W <- X[alt == 2L & chosen == 1L]
cat("export clus in dispute ids:", mean(W$clus %in% D[[intersect(c("dispnum", "disp"), names(D))[1]]]), "\n"); print(head(W[, .(sid, c1, c2, yr, clus, wt)], 5))
