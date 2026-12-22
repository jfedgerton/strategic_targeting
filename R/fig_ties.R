## R/fig_ties.R -- stage-2 joining by ties to each side, with 95% bootstrap bands (PI 2026-12-11; outline figure "joining by ties").
## Same setup as ME2 in R/marginal_effects.R: stage 2 alone on the joint model's disputes (main-table column 2), main design (ties to both sides).
## Average predicted joins per 1,000 candidates for A / B / O as one tie variable of the candidate moves from its 5th to 95th percentile,
## the other tie variable and everything else at observed values:
##   ties to the attacking side (tie_sum_A) and ties to the target's side (tie_sum_B).
## Bands: percentile 95% over the two-stage dispute Bayesian bootstrap with the common draws (boot_weights, seed 123); each draw refits stage 2
## with row weights; a draw that fails or whose term set differs from the point fit is dropped and counted. Draws saved in blocks of 50 (resumable).
## Usage: Rscript R/fig_ties.R --build=DIR --dump=FILE --positions=FILE --spec=ID --edges_dir=DIR --out=DIR [--n_boot=500] [--cores=2]
suppressPackageStartupMessages({ library(data.table); library(parallel); library(ggplot2) })
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
BUILD <- opt("build"); DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); EDIR <- opt("edges_dir"); OUT <- opt("out")
NB <- as.integer(opt("n_boot", "500")); CORES <- as.integer(opt("cores", "2"))
stopifnot(!is.null(BUILD), !is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(EDIR), !is.null(OUT), NB >= 10)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- 1. inputs (as R/marginal_effects.R) ----
B <- s2_base(BUILD); W_REF <- B$window; dump <- readRDS(DUMPF)
cm <- if (is.null(dump$coorig_months)) 0L else as.integer(dump$coorig_months); smp <- c(stage1 = "fmid", gml = "fmid", mid = "mid")[[B$meta$fatal_def]]
if (!grepl("^init(_lead1|_leadonly|_leadentry)?$", dump$types) || cm != W_REF || dump$sample != smp) stop("dump / build mismatch (window or sample)")
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
E <- s2_spec_edges("core", SPEC, EDIR); D <- s1_prepare(dump, key, R); X <- s2_prepare(B, key, R, E)
KEEP <- unique(c("dispnum", "ccode", "y", "H", "likely", "dM_kA", "dR_kA", "dM_kB", "dR_kB", unlist(S2_REF_DESIGN))); stopifnot(all(KEEP %in% names(X))); X <- X[, ..KEEP]
stopifnot(all(c("tie_sum_A", "tie_sum_B") %in% names(X)), all(is.finite(X$tie_sum_A)), all(is.finite(X$tie_sum_B)))

## ---- 2. the joint model's disputes (finite bbar, as joint_fe_cell) ----
ch <- D[chosen == 1L]; NCH <- sort(table(ch$c2), decreasing = TRUE); REP <- names(NCH)[NCH >= 2]
s1 <- s1_fit_fe(D, dump, names(NCH)); bb <- coef(s1$m); be <- bb[grepl("^tfe", names(bb))]; names(be) <- sub("^tfe", "", names(be))
be <- c(setNames(0, levels(s1$dd$tfe)[1]), be); b <- be[names(be) %in% REP & is.finite(be)]
DJ <- B$TS[, .(dispnum, b = b[as.character(ccode)])][, .(bbar = mean(b, na.rm = TRUE)), by = dispnum][is.finite(bbar), dispnum]
XS <- X[dispnum %in% DJ]
cat(sprintf("stage 2 alone on %d disputes, %d candidate rows\n", uniqueN(XS$dispnum), nrow(XS)))

## ---- 3. curves ----
q <- function(x, p) unname(quantile(x[is.finite(x)], p))
TIES <- c(tie_sum_A = "Ties to the attacking side", tie_sum_B = "Ties to the target's side")
gg <- lapply(names(TIES), function(v) seq(q(XS[[v]], .05), q(XS[[v]], .95), length.out = 15)); names(gg) <- names(TIES)
tie_curve <- function(f, b = f$b) rbindlist(lapply(names(TIES), function(v) rbindlist(lapply(c("A", "B", "O"), function(al)
  data.table(tie = v, alt = al, x = gg[[v]], y = vapply(gg[[v]], function(z) { X1 <- copy(XS); set(X1, j = v, value = z); 1000 * mean(mnl_predict(f, X1, b)[, al]) }, 0))))))
F0 <- fit_mnl(XS, S2_REF_DESIGN, "stage2 alone"); P <- tie_curve(F0)
cat(sprintf("point fit: B ties to attacker %.2f, O ties to attacker %.2f\n", F0$b[["B:tie_sum_A"]], F0$b[["O:tie_sum_A"]]))

## ---- 4. bootstrap (common draws), blocks of 50 ----
disp_all <- sort(unique(c(as.data.table(dump$D)$disp, B$X$dispnum)))
MM <- boot_weights(disp_all, NB)
one <- function(m) tryCatch({
  f0 <- fit_mnl(XS, S2_REF_DESIGN, "boot", vc = FALSE, w = as.numeric(m[as.character(XS$dispnum)]))
  if (!identical(names(f0$b), names(F0$b))) stop("stage-2 term set differs from the point fit")
  tie_curve(f0)$y }, error = function(e) paste("failed:", conditionMessage(e)))
BD <- file.path(OUT, "boot_ties"); dir.create(BD, showWarnings = FALSE); BLK <- 50L
sig <- list(NB = NB, spec = SPEC, gg = gg, md5 = unname(tools::md5sum(c("R/fig_ties.R", file.path("R/lib", c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")),
                                                                      sort(list.files(BUILD, pattern = "\\.rds$", full.names = TRUE)), DUMPF, POSF, s2_edge_file(SPEC, EDIR)))))
DR <- list()
for (k in seq_len(ceiling(NB / BLK))) { ix <- ((k - 1L) * BLK + 1L):min(k * BLK, NB); bf <- file.path(BD, sprintf("draws_%03d.rds", k))
  if (file.exists(bf)) { o <- readRDS(bf); if (identical(o$ix, ix) && identical(o$sig, sig)) { DR[ix] <- o$draws; next } else stop("stale block ", bf, ": delete ", BD, " or use a new --out") }
  dk <- mclapply(MM[ix], one, mc.cores = CORES, mc.preschedule = FALSE)
  saveRDS(list(ix = ix, sig = sig, draws = dk), paste0(bf, ".tmp")); if (!file.rename(paste0(bf, ".tmp"), bf)) stop("could not write ", bf); DR[ix] <- dk
  cat(sprintf("block %d done (%d draws)\n", k, max(ix))) }
ok <- vapply(DR, is.numeric, TRUE); cat(sprintf("bootstrap: %d of %d draws usable\n", sum(ok), NB))
if (sum(ok) < 0.8 * NB) stop("fewer than 80% usable draws: ", paste(head(unique(unlist(DR[!ok])), 3), collapse = " | "))
M <- do.call(rbind, DR[ok]); stopifnot(ncol(M) == nrow(P))
P[, `:=`(lo = apply(M, 2, quantile, .025), hi = apply(M, 2, quantile, .975), draws = sum(ok))]
fwrite(P, file.path(OUT, "me4_stage2_ties.csv"))

## ---- 5. plot (Dark2; A orange, B purple, O teal as in ME3) ----
D2 <- c("#1B9E77", "#D95F02", "#7570B3")
P[, `:=`(alt_lab = factor(alt, levels = c("A", "B", "O"), labels = c("Joins attacker (A)", "Joins target (B)", "Joins as originator (O)")),
         tie_lab = factor(TIES[tie], levels = TIES))]
p <- ggplot(P, aes(x, y, colour = alt_lab, fill = alt_lab)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .2, colour = NA) + geom_line(linewidth = .8) +
  facet_wrap(~ tie_lab, ncol = 2, scales = "free_x", strip.position = "bottom") +
  scale_colour_manual(values = D2[c(2, 3, 1)], name = NULL) + scale_fill_manual(values = D2[c(2, 3, 1)], name = NULL) +
  labs(x = "Candidate's ties to that side (5th to 95th percentile)", y = "Predicted joins per 1,000 candidates",
       caption = "Stage 2 alone on the joint model's disputes. Other tie variable and covariates at observed values.") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.text = element_text(size = 12), strip.background = element_blank(),
                                   strip.placement = "outside", panel.grid.minor = element_blank())
ggsave(file.path(OUT, "ME4_stage2_by_ties.pdf"), p, width = 8.5, height = 4.8); ggsave(file.path(OUT, "ME4_stage2_by_ties.png"), p, width = 8.5, height = 4.8, dpi = 200)
cat("FIG_TIES_DONE", OUT, "\n")
