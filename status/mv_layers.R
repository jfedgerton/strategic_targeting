## status/mv_layers.R -- staying-out multiverse cells broken down by the network layers in each cell's relational measure. Read-only.
## PI 2026-12-25: at least one of IGO and defence alliances should always be in the network combination (the time-series anchors); this shows
## the scored statistics for measures with IGO or DEF, without either, with both, and by each layer's presence. Spec format: <weighting>|<layer+layer+...>|<centrality>. Directions: status/mv_status.R (frozen Dec 19).
## Usage (repo root): Rscript status/mv_layers.R [MV=output_full/multiverse_roar] [CFG=t-each_w-unit_d-none_c-full_r0.25_g-raw_v-1_k-all]
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); MV <- if (length(a) >= 1) a[1] else "output_full/multiverse_roar"
CFG <- if (length(a) >= 2) a[2] else "t-each_w-unit_d-none_c-full_r0.25_g-raw_v-1_k-all"
DIRS <- fread(text = "alt,axis,gap,pred,id
coal-bil,M,-1,1,coal-bil stronger (H1 core)
coal,M,-1,1,H2a coal stronger
coal,R,-1,-1,H3a coal avoids central
coal,R,1,1,H3b coal favours isolated
coal-bil,R,-1,-1,H3c coal-bil central (H2 core)
coal-bil,R,1,1,coal-bil isolated
coal,MR,1,1,H3d coal diagonal
coal-bil,MR,1,1,H3e coal-bil diagonal (H3 core)")
sf <- list.files(file.path(MV, "stayout"), pattern = "^s1_stayout_f45\\.csv$", recursive = TRUE, full.names = TRUE)
sf <- sf[grepl(paste0("/", CFG, "/"), sf, fixed = TRUE)]
SO <- rbindlist(lapply(sf, function(f) { x <- fread(f, select = c("stage", "alt", "axis", "gap", "est", "se"))[stage == "S1"]
  sp <- file.path(dirname(f), "spec.txt"); x[, spec := if (file.exists(sp)) readLines(sp, n = 1L) else NA_character_]; x[, win := sub("^.*/stayout/([^/]+)/.*$", "\\1", f)]; x }))
stopifnot(!anyNA(SO$spec))
SO <- merge(SO, DIRS, by = c("alt", "axis", "gap"))[is.finite(est) & is.finite(se) & se > 0][, z := est / se]
SO[, layers := vapply(strsplit(spec, "|", fixed = TRUE), function(p) if (length(p) >= 2) p[2] else NA_character_, "")]
SO[, weighting := vapply(strsplit(spec, "|", fixed = TRUE), `[`, "", 1L)][, family := sub("_.*$", "", weighting)]
L <- sort(unique(unlist(strsplit(unique(SO$layers), "+", fixed = TRUE))))
for (l in L) SO[, (paste0("has_", l)) := vapply(strsplit(layers, "+", fixed = TRUE), function(v) l %in% v, TRUE)]
for (l in c("igo", "def")) if (!paste0("has_", l) %in% names(SO)) { cat("layer", l, "never seen\n"); SO[, (paste0("has_", l)) := FALSE] }
SO[, igo_or_def := has_igo | has_def][, igo_def := has_igo & has_def]
sh <- function(X) X[, .(cells = .N, right_sign = round(mean(sign(est) == pred), 3), one_sided = round(mean(pred * z > 1.645), 3)), by = id]
cat(sprintf("staying-out config %s: %d cells (%d measures; windows %s); layers seen: %s\n", CFG, uniqueN(SO[, paste(spec, win)]), uniqueN(SO$spec),
            paste(sort(unique(SO$win)), collapse = " "), paste(L, collapse = " ")))
cat("\n== cells by weighting family x has IGO or DEF ==\n"); print(dcast(unique(SO[, .(spec, win, family, igo_or_def)])[, .N, by = .(family, igo_or_def)], family ~ igo_or_def, value.var = "N", fill = 0))
cat("\n== IGO OR DEF in the combination (PI rule) ==\n"); print(sh(SO[igo_or_def == TRUE]), row.names = FALSE)
cat("\n== neither IGO nor DEF (excluded by the rule) ==\n"); print(sh(SO[igo_or_def == FALSE]), row.names = FALSE)
cat("\n== both IGO and DEF ==\n"); print(sh(SO[igo_def == TRUE]), row.names = FALSE)
cat("\n== one-sided significant share by layer present / absent (key statistics) ==\n")
K <- c("coal-bil stronger (H1 core)", "H3b coal favours isolated", "H3e coal-bil diagonal (H3 core)")
out <- rbindlist(lapply(L, function(l) SO[id %in% K, .(layer = l, present = get(paste0("has_", l)), z, pred, id)]))
print(dcast(out[, .(sig = round(mean(pred * z > 1.645), 3), n = .N), by = .(id, layer, present)], id + layer ~ present, value.var = c("sig", "n")), row.names = FALSE)
cat("\n== IGO-or-DEF cells, by weighting family (one-sided significant share) ==\n")
print(dcast(SO[igo_or_def == TRUE & id %in% K, .(sig = round(mean(pred * z > 1.645), 3)), by = .(family, id)], family ~ id, value.var = "sig"), row.names = FALSE)
cat("\nMV_LAYERS_DONE\n")
