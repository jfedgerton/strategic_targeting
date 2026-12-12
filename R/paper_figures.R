## R/paper_figures.R -- manuscript versions of the figures, drawn from saved pipeline CSVs (PI 2026-12-11). No estimation here.
## Main text = fatal MIDs only; all MIDs go to the appendix (PI 2026-12-11). Writes into --paper/figures/ (PDF + PNG):
##   FIG_stage2_by_gap      ME2: facet_grid, gap (relational, material) in rows x option (A / B / O) in columns (PI 2026-12-11)
##   FIG_target_trait       ME3 with a title
##   FIG_stage2_by_ties     joining by ties to each side (marginal_effects/me4_stage2_ties.csv from R/fig_ties.R), if present
##   FIG_window_headline    headline quantities by originator window, fatal MIDs (main table at window 1, bootstrap cells at 0, 2-6)
##   FIG_theta_window       theta A and B by originator window, fatal MIDs
## Appendix, all MIDs: APP_stage2_by_gap_allmids, APP_target_trait_allmids, APP_stage2_by_ties_allmids (from marginal_effects_mid/),
##   APP_window_headline_allmids; APP_theta_window: theta by window, fatal and all MIDs side by side
## Usage: Rscript R/paper_figures.R --paper=output_init/paper
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
PP <- opt("paper"); stopifnot(!is.null(PP), dir.exists(PP))
FG <- file.path(PP, "figures"); dir.create(FG, showWarnings = FALSE)
D2 <- c("#1B9E77", "#D95F02", "#7570B3")   # Dark2: teal, orange, purple
th <- theme_bw(base_size = 11) + theme(legend.position = "bottom", strip.text = element_text(size = 10.5), panel.grid.minor = element_blank())
sv <- function(p, nm, w, h) { ggsave(file.path(FG, paste0(nm, ".pdf")), p, width = w, height = h); ggsave(file.path(FG, paste0(nm, ".png")), p, width = w, height = h, dpi = 200); cat("wrote", nm, "\n") }
ALT <- c(A = "Joins attacker (A)", B = "Joins target (B)", O = "Joins as originator (O)")

## ---- marginal-effect figures, one set per sample: fatal MIDs (main text, marginal_effects/) and all MIDs (appendix, marginal_effects_mid/) ----
AXL <- c(R = "Relational gap to the opposing side", M = "Material gap to the opposing side")
SMP <- data.table(sm = c("fmid", "mid"), dir = c("marginal_effects", "marginal_effects_mid"), pre = c("FIG_", "APP_"), suf = c("", "_allmids"), lab = c("Fatal MIDs", "All MIDs"))
for (i in seq_len(nrow(SMP))) { S <- SMP[i]; ME <- file.path(PP, S$dir)
  f2 <- file.path(ME, "me2_stage2.csv")
  if (!file.exists(f2)) { if (S$sm == "fmid") stop("missing ", f2); cat("skipped all-MIDs marginal-effect figures (no", f2, ")\n"); next }
  ## stage 2 by gap (PI 2026-12-11: facet_grid, option strips on top, gap strips on the right)
  P2 <- fread(f2); stopifnot(all(c("alt", "axis", "x", "y", "lo", "hi") %in% names(P2)), setequal(unique(P2$alt), c("A", "B", "O")), setequal(unique(P2$axis), c("R", "M")))
  P2[, `:=`(alt_lab = factor(ALT[alt], levels = ALT), axis_lab = factor(AXL[axis], levels = AXL[c("R", "M")]))]
  p <- ggplot(P2, aes(x, y)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = D2[1], alpha = .25) + geom_line(colour = D2[1], linewidth = .8) + geom_vline(xintercept = 0, linetype = 3) +
    facet_grid(axis_lab ~ alt_lab, scales = "free", labeller = labeller(axis_lab = label_wrap_gen(22))) +
    labs(x = "Candidate minus opposing side (5th to 95th percentile)", y = "Predicted joins per 1,000 candidates",
         caption = paste0(S$lab, ". Stage 2 alone on the joint model's disputes. Other gap at observed values; rows where the option is unavailable count as zero joins.")) + th
  sv(p, paste0(S$pre, "stage2_by_gap", S$suf), 9, 6)
  ## target trait, with a title (full model, the only model whose theta is interpreted)
  P3 <- fread(file.path(ME, "me3_joint_theta.csv")); P3[, alt_lab := factor(ALT[alt], levels = ALT)]
  p <- ggplot(P3, aes(x, y, colour = alt_lab, fill = alt_lab, linetype = alt_lab)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .2, colour = NA) + geom_line(linewidth = .8) +
    scale_colour_manual(values = D2[c(2, 3, 1)], name = NULL) + scale_fill_manual(values = D2[c(2, 3, 1)], name = NULL) + scale_linetype_manual(values = c(1, 2, 4), name = NULL) +
    labs(title = paste0("Joining by the dispute's target trait", if (S$sm == "mid") ", all MIDs" else ""), x = "Target trait of the dispute (mean stage-1 target fixed effect, 5th to 95th percentile)",
         y = "Predicted joins per 1,000 candidates") + th
  sv(p, paste0(S$pre, "target_trait", S$suf), 7.5, 5)
  ## ties
  f4 <- file.path(ME, "me4_stage2_ties.csv")
  if (file.exists(f4)) { P4 <- fread(f4)
    P4[, `:=`(alt_lab = factor(ALT[alt], levels = ALT), tie_lab = factor(tie, levels = c("tie_sum_A", "tie_sum_B"), labels = c("Ties to the attacking side", "Ties to the target's side")))]
    p <- ggplot(P4, aes(x, y, colour = alt_lab, fill = alt_lab, linetype = alt_lab)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .2, colour = NA) + geom_line(linewidth = .8) +
      facet_wrap(~ tie_lab, ncol = 2, scales = "free_x") + scale_colour_manual(values = D2[c(2, 3, 1)], name = NULL) + scale_fill_manual(values = D2[c(2, 3, 1)], name = NULL) +
      scale_linetype_manual(values = c(1, 2, 4), name = NULL) +
      labs(x = "Candidate's ties to that side (5th to 95th percentile)", y = "Predicted joins per 1,000 candidates",
           caption = paste0(S$lab, ". Stage 2 alone on the joint model's disputes. Other tie variable and covariates at observed values.")) + th
    sv(p, paste0(S$pre, "stage2_by_ties", S$suf), 8.5, 4.8) } else cat("skipped", paste0(S$pre, "stage2_by_ties", S$suf), "(no", f4, ")\n") }

## ---- by originator window ----
## bootstrap-cell quantity -> main-table (column, row)
QM <- data.table(q = c("S1NF.coal.R.1", "B:tie_opp", "O:tie_sum_A", "A:bbar", "B:bbar"),
                 column = c("(1) Stage 1, between targets", rep("(3) Joint: stage 2", 4)),
                 row = c("coal less central target (relational gap +1)", "join B ties to the opposing side", "join O recruitment ties", "join A theta (target trait)", "join B theta (target trait)"),
                 lab = c("Coalition: less central target", "Join target (B): ties to attacker", "Originator (O): ties to attacker", "theta A", "theta B"))
BC <- fread(file.path(PP, "boot/boot_cells_summary.csv"))
BC <- BC[rule == "1 main measure, window x sample" & q %in% QM$q, .(window, sample, q, est, lo, hi, n_draws = n_draws_ok)]
MT <- rbindlist(lapply(c("fmid", "mid"), function(s) { L <- fread(file.path(PP, "main_table", s, "main_table_long.csv"))
  merge(QM, L, by = c("column", "row"))[, .(window = 1L, sample = s, q, est, lo, hi, n_draws)] }))
W <- rbind(BC, MT); W <- merge(W, QM[, .(q, lab)], by = "q")
stopifnot(nrow(MT) == 2 * nrow(QM), all(sort(unique(W$window)) == 0:6))
W[, smp := factor(sample, levels = c("fmid", "mid"), labels = c("Fatal MIDs", "All MIDs"))]
fwrite(W[order(lab, sample, window)], file.path(FG, "window_quantities.csv"))
## headline quantities by window: fatal MIDs (main text), all MIDs (appendix)
for (sm in c("fmid", "mid")) {
  WH <- W[sample == sm & q %in% c("S1NF.coal.R.1", "B:tie_opp", "O:tie_sum_A", "A:bbar")]; stopifnot(nrow(WH) > 0)
  WH[, lab := factor(lab, levels = QM$lab[c(1, 2, 3, 4)], labels = c('"Coalition: less central target"', '"Join target (B): ties to attacker"', '"Originator (O): ties to attacker"', 'theta[A]~"(target trait)"'))]
  p <- ggplot(WH, aes(window, est)) + geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 1, colour = "grey80") +
    geom_pointrange(aes(ymin = lo, ymax = hi), colour = D2[2], size = .35) + facet_wrap(~ lab, ncol = 2, scales = "free_y", labeller = label_parsed) + scale_x_continuous(breaks = 0:6) +
    labs(x = "Originator window (months after onset)", y = "Estimate with 95% bootstrap interval",
         caption = paste0(if (sm == "fmid") "Fatal MIDs" else "All MIDs", ". Window 1 (grey line) = main table, 2,000 draws; other windows 500 draws. Window 0 has no originator option.")) + th
  sv(p, if (sm == "fmid") "FIG_window_headline" else "APP_window_headline_allmids", 8.5, 6) }
## theta by window: fatal MIDs only (main text); fatal and all MIDs side by side (appendix)
WT <- W[q %in% c("A:bbar", "B:bbar")]; WT[, lab := factor(q, levels = c("A:bbar", "B:bbar"), labels = c('theta[A]*":"~"join attacker"', 'theta[B]*":"~"join target"'))]
p <- ggplot(WT[sample == "fmid"], aes(window, est)) + geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 1, colour = "grey80") +
  geom_pointrange(aes(ymin = lo, ymax = hi), colour = D2[2], size = .35) + facet_wrap(~ lab, ncol = 2, labeller = label_parsed) + scale_x_continuous(breaks = 0:6) +
  labs(x = "Originator window (months after onset)", y = expression(theta~"with 95% bootstrap interval"), caption = "Fatal MIDs. Window 1 (grey line) = main table, 2,000 draws; other windows 500 draws.") + th
sv(p, "FIG_theta_window", 8.5, 4.5)
p <- ggplot(WT, aes(window, est, colour = smp, shape = smp)) + geom_hline(yintercept = 0, linetype = 3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = .45), size = .35) + facet_wrap(~ lab, ncol = 2, labeller = label_parsed) + scale_x_continuous(breaks = 0:6) +
  scale_colour_manual(values = D2[c(2, 3)], name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Originator window (months after onset)", y = expression(theta~"with 95% bootstrap interval"), caption = "Window 1 = main table, 2,000 draws; other windows 500 draws.") + th
sv(p, "APP_theta_window", 8.5, 4.5)
cat("PAPER_FIGURES_DONE", FG, "\n")
