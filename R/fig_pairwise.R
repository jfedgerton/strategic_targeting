## R/fig_pairwise.R -- pairwise attack-surface figure and table for the main model (PI 2026-12-24 plan step 6), from R/s2_monthly_main.R's
## pairwise_tests.csv and pairwise_maps.csv. One panel per pair: grid of gaps (dM, dR) to the target / the side fought; colour = sign of the
## difference (first minus second), shape = significance (open: not significant; filled circle: pointwise 95%; filled triangle: simultaneous
## 95% over the grid). Within-model pairs compare utilities (same scale); cross-stage pairs compare shapes (the initiator surface minus the
## joiner surface rescaled by the shape test's c_hat; R/lib/s2_pairwise.R pair_cross).
## Table: whole-surface / curvature Wald (within) or the 4-df shape test (cross), the interaction difference, shares of the grid that differ.
## Usage: Rscript R/fig_pairwise.R --in=<monthly_main output folder> --out=<folder>
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
IN <- opt("in"); OUT <- opt("out", IN); stopifnot(!is.null(IN), file.exists(file.path(IN, "pairwise_tests.csv")), file.exists(file.path(IN, "pairwise_maps.csv")))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
TT <- fread(file.path(IN, "pairwise_tests.csv")); MP <- fread(file.path(IN, "pairwise_maps.csv"))
RL <- c(bil = "single initiators", coal = "coalition initiators", A = "attacker-side joiners", B = "defenders", O = "co-originators")
lab_pair <- function(stage, pair) { p <- strsplit(pair, "-", fixed = TRUE)[[1]]
  pre <- switch(stage, S1 = "Stage 1: ", S2 = "Stage 2: ", cross = "Shape: ")
  paste0(pre, RL[[p[1]]], "\nvs ", RL[[p[2]]]) }
ORD <- c("S1|coal-bil", "S2|B-A", "S2|O-A", "S2|O-B", paste0("cross|", c("bil-A", "bil-B", "bil-O", "coal-A", "coal-B", "coal-O")))
MP[, key := paste(stage, pair, sep = "|")]; stopifnot(all(ORD %in% MP$key)); MP <- MP[key %in% ORD]
MP[, panel := factor(mapply(lab_pair, stage, pair), levels = unname(mapply(function(k) { z <- strsplit(k, "|", fixed = TRUE)[[1]]; lab_pair(z[1], z[2]) }, ORD)))]
MP[, sig := factor(fifelse(sig_simul, "simultaneous 95%", fifelse(sig_point, "pointwise 95%", "not significant")), levels = c("not significant", "pointwise 95%", "simultaneous 95%"))]
MP[, sgn := factor(fifelse(est > 0, "first higher", "second higher"), levels = c("first higher", "second higher"))]
pal <- RColorBrewer_dark2 <- c("first higher" = "#1B9E77", "second higher" = "#D95F02")
g <- ggplot(MP, aes(dM, dR)) +
  geom_point(aes(colour = sgn, shape = sig, size = sig), stroke = 0.6) +
  geom_point(data = data.table(dM = 0, dR = 0), shape = 3, size = 2.5, colour = "black") +
  facet_wrap(~ panel, ncol = 4) +
  scale_colour_manual(values = pal, name = "Difference") +
  scale_shape_manual(values = c("not significant" = 1, "pointwise 95%" = 16, "simultaneous 95%" = 17), name = "Significance", drop = FALSE) +
  scale_size_manual(values = c("not significant" = 0.9, "pointwise 95%" = 1.6, "simultaneous 95%" = 2.0), guide = "none") +
  scale_x_continuous(breaks = -2:2) + scale_y_continuous(breaks = -2:2) + coord_equal() +
  labs(x = "Material gap (attacker or joiner minus target or side fought, scale units)", y = "Relational gap") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom", legend.box = "vertical", strip.background = element_blank(), strip.text = element_text(size = 8.5, hjust = 0),
                                   panel.grid.minor = element_blank())
ggsave(file.path(OUT, "fig_pairwise_surfaces.png"), g, width = 9, height = 8.2, dpi = 300)

## ---- table ----------------------------------------------------------------------------------------------------------------------------
star <- function(p) fifelse(is.na(p), "", fifelse(p < .001, "***", fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, "$^\\dagger$", "")))))
pv <- function(st, al, ax) { x <- TT[stage == st & alt == al & axis == ax]; if (!nrow(x)) return(c(est = NA, se = NA, p = NA)); c(est = x$est, se = x$se, p = x$p) }
rows <- list()
for (k in ORD) { z <- strsplit(k, "|", fixed = TRUE)[[1]]; st <- z[1]; pr <- z[2]
  if (st != "cross") { pre <- st; w <- pv(paste0(pre, "PW"), pr, "whole"); cu <- pv(paste0(pre, "PW"), pr, "curvature"); it <- pv(paste0(pre, "P"), pr, "int")
    sp <- TT[stage == paste0(pre, "PM") & alt == pr]
    rows[[length(rows) + 1L]] <- data.table(comparison = gsub("\n", " ", lab_pair(st, pr)), test = "coefficients", whole_or_shape = sprintf("%.1f (%d)%s", w[["est"]], as.integer(w[["se"]]), star(w[["p"]])),
      p_whole = w[["p"]], curvature = sprintf("%.1f%s", cu[["est"]], star(cu[["p"]])), p_curv = cu[["p"]], interaction_diff = sprintf("%.2f (%.2f)%s", it[["est"]], it[["se"]], star(it[["p"]])),
      share_point = sp[axis == "share_sig_point", est], share_simul = sp[axis == "share_sig_simul", est]) } else {
    w <- pv("XSPW", pr, "shape"); it <- pv("XSP", pr, "int_shape"); sp <- TT[stage == "XSPM" & alt == pr]; bd <- TT[stage == "XSP" & alt == pr & axis == "c_boundary", est] != 0   # GPT G-053: either search limit; no regular p-value there
    rows[[length(rows) + 1L]] <- data.table(comparison = gsub("\n", " ", lab_pair(st, pr)), test = "shape", whole_or_shape = if (isTRUE(bd)) sprintf("%.1f$^\\ddagger$", w[["est"]]) else sprintf("%.1f (%d)%s", w[["est"]], as.integer(w[["se"]]), star(w[["p"]])),
      p_whole = w[["p"]], curvature = "--", p_curv = NA_real_, interaction_diff = sprintf("$z$ = %.2f%s", it[["est"]] / it[["se"]], star(it[["p"]])),
      share_point = sp[axis == "share_sig_point", est], share_simul = sp[axis == "share_sig_simul", est]) } }
TB <- rbindlist(rows); fwrite(TB, file.path(OUT, "table_pairwise_surfaces.csv"))
tex <- c("\\begin{table}[!htbp]\\centering\\small", "\\caption{Pairwise attack-surface comparisons, main model}", "\\label{tab:pairwise}",
         "\\begin{tabular}{lllll}", "\\hline", "Comparison & $\\chi^2$ (df) & Curvature $\\chi^2$ (3) & Interaction difference & Grid share differing \\\\", "\\hline",
         TB[, sprintf("%s & %s & %s & %s & %.2f (%.2f) \\\\", comparison, whole_or_shape, curvature, interaction_diff, share_point, share_simul)], "\\hline",
         "\\multicolumn{5}{p{0.95\\linewidth}}{\\footnotesize Within-stage rows test the coefficient difference of the two surfaces (whole surface, 5 df; curvature, 3 df). Shape rows compare the two stages' surfaces after dividing each by its spread over the grid (4 df), with a dispute-clustered joint covariance from stacked dispute-level influence functions. Interaction difference: coefficient on the gap product (within), or the $z$ of the initiator minus the rescaled joiner coefficient (shape). Grid share: share of the grid $d_M, d_R \\in [-2, 2]$ (step 0.25, peer point excluded) where the difference is significant pointwise (simultaneously). $^\\ddagger$ The best rescaling lies at a search limit (the joiner surface flat relative to the initiator's, or the reverse), where the 4-df reference does not hold, so no $p$-value is given. Cross-stage tests are conditional on the stage-1 target effects (theta) that stage 2 takes as given. Stage 1 SEs three-way clustered; stage 2 two-way; shape tests clustered by dispute (war decisions and joining) and by state (sampled no-war state-years of the staying-out model). *** $p<.001$, ** $p<.01$, * $p<.05$, $^\\dagger$ $p<.1$.} \\\\",
         "\\end{tabular}", "\\end{table}")
writeLines(tex, file.path(OUT, "table_pairwise_surfaces.tex"))
cat("FIG_PAIRWISE_DONE", OUT, "\n")
