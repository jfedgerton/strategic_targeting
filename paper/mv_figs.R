## paper/mv_figs.R -- multiverse figures for the paper, from the sweep as gathered so far (rerun after the sweep finishes).
##  fig_mv_speccurve.(pdf|png): specification curves, one panel per estimate of interest; every specification's estimate and
##     95% CI, sorted; colored by one-sided significance in the predicted direction (p < .05); the main specification marked.
##  fig_mv_decisions.(pdf|png): one-decision-at-a-time plot (Ottoman-Byzantine appendix B6 style): the main specification's
##     estimate and CI as a shaded band and dashed line; each row changes one analytic decision from the main specification;
##     the row label carries the one-sided p; facet rows = decision groups, columns = estimates.
## Sources (read only): stage 1 = staying-out cells (output_full/multiverse_roar/stayout/.../s1_stayout_f45.csv, coalition - solo);
##   stage 2 = sweep cells (output_full/multiverse_roar/sweep/<frame>/w<k>_<mid>/*/cells_*.csv, stage S2ALONE, stage 2 alone).
## Writes the long data (mv_estimates.csv) beside the figures. Seed 123 (no randomness used).
## Usage: Rscript paper/mv_figs.R --mv=output_full/multiverse_roar --out=DIR
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
MV <- opt("mv", "output_full/multiverse_roar"); OUT <- opt("out"); stopifnot(!is.null(OUT), dir.exists(MV)); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
set.seed(123)
MAIN <- list(frame = "A_lead1n", window = "1", fatal = "fmid", tie = "each", costart_weight = "1n", drop_disp = "none", controls = "full",
             gaps = "raw", rivalry = "1", measure = "BOOKraw_ptadesta", edges = "igo+def+off+pta+dca", centrality = "pr")
DEC <- names(MAIN)

## ---- 1. stage 1: staying-out cells --------------------------------------------------------------------------------------------
## path: stayout/w<k>_<fatal>/t-<tie>_w-<wt>_d-<drop>_c-<controls>_r<none rate>_g-<gaps>_v-<rivalry>_k-<...>/positions_core_<measure>_n8_c001/<hash>/
f1 <- list.files(file.path(MV, "stayout"), pattern = "^s1_stayout_f45\\.csv$", recursive = TRUE, full.names = TRUE)
stopifnot(length(f1) > 0)
S1 <- rbindlist(lapply(f1, function(f) { x <- fread(f)[alt == "coal-bil" & ((axis == "M" & gap == -1) | (axis == "R" & gap == 1) | (axis == "MR" & gap == 1) | axis == "int")]
  if (!nrow(x)) return(NULL); p <- strsplit(sub(paste0("^", MV, "/stayout/"), "", f), "/")[[1]]
  sp <- file.path(dirname(f), "spec.txt"); spec <- if (file.exists(sp)) trimws(readLines(sp, warn = FALSE)[1]) else NA_character_
  dd <- p[2]; g <- function(re) { m <- regmatches(dd, regexpr(re, dd)); if (length(m)) sub(re, "\\1", m) else NA_character_ }
  x[, .(stage = "S1", alt, axis, gap, est, se, frame = "A_lead1n", window = sub("^w([0-9]+)_.*", "\\1", p[1]), fatal = sub("^w[0-9]+_", "", p[1]),
        tie = g("t-([^_]+)"), costart_weight = g("_w-([^_]+)"), drop_disp = g("_d-([^_]+)"), controls = g("_c-([^_]+)"), gaps = g("_g-([^_]+)"),
        rivalry = g("_v-([^_]+)"), spec_id = spec, file = f)] }), fill = TRUE)
S1 <- S1[!is.na(spec_id)]
## ---- 2. stage 2 alone: sweep cells --------------------------------------------------------------------------------------------
f2 <- list.files(file.path(MV, "sweep"), pattern = "^cells_.*\\.csv$", recursive = TRUE, full.names = TRUE)
stopifnot(length(f2) > 0)
S2 <- rbindlist(lapply(f2, function(f) { x <- fread(f, colClasses = list(character = c("tie", "costart_weight", "drop_disp", "controls", "gaps", "rivalry", "spec_id", "fatal_def")))
  x <- x[stage == "S2ALONE" & status == "OK" & alt %in% c("A", "B") & ((axis == "M" & gap == 1) | (axis == "R" & gap == 1) | axis == "int")]
  if (!nrow(x)) return(NULL)
  x[, .(stage = "S2", alt, axis, gap, est, se, frame = strsplit(sub(paste0("^", MV, "/sweep/"), "", f), "/")[[1]][1], window = as.character(window),
        fatal = fatal_def, tie, costart_weight, drop_disp, controls, gaps, rivalry, spec_id, file = f)] }), fill = TRUE)
E <- rbind(S1, S2, fill = TRUE)
sp <- tstrsplit(E$spec_id, "|", fixed = TRUE); E[, `:=`(measure = sp[[1]], edges = sp[[2]], centrality = sp[[3]])]
## estimates of interest and their predicted signs (H1a, H1b for stage 1 coalition - solo; H2a, H2b for stage 2)
E[, var := fcase(stage == "S1" & axis == "M", "S1 coalition - solo: stronger target", stage == "S1" & axis == "R", "S1 coalition - solo: less central target",
                 stage == "S1" & axis == "MR", "S1 coalition - solo: diagonal", stage == "S1" & axis == "int", "S1 coalition - solo: dM x dR",
                 stage == "S2" & axis == "M", paste0("S2 ", ifelse(alt == "A", "join attacker", "join target"), ": side fought weaker"),
                 stage == "S2" & axis == "R", paste0("S2 ", ifelse(alt == "A", "join attacker", "join target"), ": side fought less central"),
                 stage == "S2" & axis == "int", paste0("S2 ", ifelse(alt == "A", "join attacker", "join target"), ": dM x dR"))]
E[, pred := 1]   # every estimate above is predicted positive (stage-1 gaps at M = -1 mean a stronger target)
E <- E[is.finite(est) & is.finite(se) & se > 0]
E[, p1 := pnorm(-pred * est / se)]; E[, sig := p1 < .05]
E[, is_main := Reduce(`&`, lapply(DEC, function(d) get(d) == MAIN[[d]]))]
stopifnot(all(E[, sum(is_main), by = var]$V1 == 1L))   # exactly one main specification per estimate
fwrite(E[, !"file"], file.path(OUT, "mv_estimates.csv"))
cat(sprintf("specifications per estimate:\n")); print(E[, .(n = .N, share_sig = round(mean(sig), 3), main_est = round(est[is_main], 3)), by = var])

## ---- 3. specification curve ---------------------------------------------------------------------------------------------------
E[, rk := frank(est, ties.method = "first") / .N, by = var]
E[, sig_lab := factor(ifelse(sig, "p < .05, one-sided", "n.s."), levels = c("p < .05, one-sided", "n.s."))]
pal <- c("p < .05, one-sided" = "#1B9E77", "n.s." = "#7570B3")
g1 <- ggplot(E, aes(rk, est)) + geom_hline(yintercept = 0, colour = "grey50", linewidth = .3) +
  geom_linerange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se, colour = sig_lab), alpha = .25, linewidth = .2) +
  geom_point(aes(colour = sig_lab, shape = sig_lab), size = .5) +
  geom_point(data = E[is_main == TRUE], colour = "black", shape = 23, fill = "#D95F02", size = 2.2) +
  facet_wrap(~ var, scales = "free_y", ncol = 4) + scale_colour_manual(values = pal, name = NULL) + scale_shape_manual(values = c(16, 1), name = NULL) +
  labs(x = "Specifications ranked by estimate (share)", y = "Estimate and 95% CI") + theme_bw(base_size = 8) +
  theme(legend.position = "bottom", strip.background = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(OUT, "fig_mv_speccurve.pdf"), g1, width = 7.2, height = 4.2); ggsave(file.path(OUT, "fig_mv_speccurve.png"), g1, width = 7.2, height = 4.2, dpi = 400)

## ---- 4. one decision at a time (B6 style) -------------------------------------------------------------------------------------
GRP <- c(frame = "Frame and tie rule", tie = "Frame and tie rule", costart_weight = "Frame and tie rule", window = "Window and sample", fatal = "Window and sample",
         drop_disp = "Window and sample", controls = "Specification", gaps = "Specification", rivalry = "Specification",
         measure = "Measurement", edges = "Measurement", centrality = "Measurement")
nd <- E[, Reduce(`+`, lapply(DEC, function(d) as.integer(get(d) != MAIN[[d]])))]
O <- E[nd <= 1L]
O[, decision := "Main specification"]
for (d in DEC) O[get(d) != MAIN[[d]], decision := d]
O[, group := ifelse(decision == "Main specification", "Main", GRP[decision])]
O[, value := ifelse(decision == "Main specification", "main", vapply(seq_len(.N), function(i) as.character(get(decision[i])[i]), ""))]
O <- O[, .(est = mean(est), se = mean(se), p1 = mean(p1), n = .N), by = .(var, group, decision, value)]   # a decision value shared by cells: averaged (n shown in CSV)
O[, row := sprintf("%s = %s", decision, value)][decision == "Main specification", row := "Main specification"]
O[, sig := p1 < .05]
M <- O[decision == "Main specification", .(var, m_est = est, m_lo = est - 1.96 * se, m_hi = est + 1.96 * se)]
O <- merge(O, M, by = "var")
O[, group := factor(group, levels = c("Main", unique(GRP)))]
fwrite(O, file.path(OUT, "mv_decisions.csv"))
pick <- c("S1 coalition - solo: diagonal", "S1 coalition - solo: dM x dR", "S2 join target: dM x dR", "S2 join attacker: dM x dR")
P <- O[var %in% pick][, var := factor(var, levels = pick)]
P[, row_p := sprintf("%s  (p = %.3f)", row, p1)]
P[, row_p := factor(row_p, levels = rev(unique(row_p[order(group, row)])))]
g2 <- ggplot(P, aes(est, row_p)) +
  geom_rect(aes(xmin = m_lo, xmax = m_hi, ymin = -Inf, ymax = Inf), fill = "grey90", inherit.aes = FALSE, data = unique(P[, .(var, m_lo, m_hi)])) +
  geom_vline(aes(xintercept = m_est), linetype = "dashed", linewidth = .3, data = unique(P[, .(var, m_est)])) +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = .3) +
  geom_errorbarh(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se, colour = sig), height = 0, linewidth = .4) +
  geom_point(aes(colour = sig, shape = sig), size = 1.2) +
  facet_grid(group ~ var, scales = "free", space = "free_y") +
  scale_colour_manual(values = c(`TRUE` = "#1B9E77", `FALSE` = "#7570B3"), labels = c(`TRUE` = "p < .05, one-sided", `FALSE` = "n.s."), name = NULL) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "p < .05, one-sided", `FALSE` = "n.s."), name = NULL) +
  labs(x = "Estimate and 95% CI (shaded: main specification CI)", y = NULL) + theme_bw(base_size = 7) +
  theme(legend.position = "bottom", strip.background = element_blank(), strip.text.y = element_text(angle = 0), panel.grid.minor = element_blank())
h <- 1.2 + 0.12 * uniqueN(P$row_p)
ggsave(file.path(OUT, "fig_mv_decisions.pdf"), g2, width = 7.2, height = h, limitsize = FALSE); ggsave(file.path(OUT, "fig_mv_decisions.png"), g2, width = 7.2, height = h, dpi = 400, limitsize = FALSE)
cat(sprintf("MV_FIGS_DONE %s (%d stage-1 cells, %d stage-2 sweep files)\n", OUT, length(f1), length(f2)))
