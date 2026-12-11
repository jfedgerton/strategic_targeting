## R/paper_figures.R -- manuscript versions of the figures, drawn from saved pipeline CSVs (PI 2026-12-11). No estimation here.
## Writes into --paper/figures/ (PDF + PNG):
##   FIG_stage2_by_gap      ME2 restyled: 3 columns (A / B / O) x 2 rows (relational, material gap); the axis names are the strip labels
##   FIG_target_trait       ME3 with a title
##   FIG_stage2_by_ties     joining by ties to each side (marginal_effects/me4_stage2_ties.csv from R/fig_ties.R), if present
##   FIG_window_headline    headline quantities by originator window, fatal MIDs (main table at window 1, bootstrap cells at 0, 2-6)
##   FIG_theta_window       theta A and B by originator window, fatal and all MIDs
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

## ---- stage 2 by gap: 3 x 2, strips carry the labels ----
P2 <- fread(file.path(PP, "marginal_effects/me2_stage2.csv")); stopifnot(all(c("alt", "axis", "x", "y", "lo", "hi") %in% names(P2)))
AXL <- c(R = "Relational gap to the opposing side", M = "Material gap to the opposing side")
P2[, panel := factor(paste0(ALT[alt], "\n", AXL[axis]), levels = as.vector(outer(ALT, AXL[c("R", "M")], paste, sep = "\n")))]
p <- ggplot(P2, aes(x, y)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = D2[1], alpha = .25) + geom_line(colour = D2[1], linewidth = .8) + geom_vline(xintercept = 0, linetype = 3) +
  facet_wrap(~ panel, ncol = 3, scales = "free") +
  labs(x = "Candidate minus opposing side (5th to 95th percentile)", y = "Predicted joins per 1,000 candidates",
       caption = "Stage 2 alone on the joint model's disputes. Other gap at observed values; rows where the option is unavailable count as zero joins.") + th
sv(p, "FIG_stage2_by_gap", 9, 6)

## ---- target trait, with a title ----
P3 <- fread(file.path(PP, "marginal_effects/me3_joint_theta.csv")); P3[, alt_lab := factor(ALT[alt], levels = ALT)]
p <- ggplot(P3, aes(x, y, colour = alt_lab, fill = alt_lab)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .2, colour = NA) + geom_line(linewidth = .8) +
  scale_colour_manual(values = D2[c(2, 3, 1)], name = NULL) + scale_fill_manual(values = D2[c(2, 3, 1)], name = NULL) +
  labs(title = "Joining by the dispute's target trait", x = "Target trait of the dispute (mean stage-1 target fixed effect, 5th to 95th percentile)",
       y = "Predicted joins per 1,000 candidates") + th
sv(p, "FIG_target_trait", 7.5, 5)

## ---- ties ----
f4 <- file.path(PP, "marginal_effects/me4_stage2_ties.csv")
if (file.exists(f4)) { P4 <- fread(f4)
  P4[, `:=`(alt_lab = factor(ALT[alt], levels = ALT), tie_lab = factor(tie, levels = c("tie_sum_A", "tie_sum_B"), labels = c("Ties to the attacking side", "Ties to the target's side")))]
  p <- ggplot(P4, aes(x, y, colour = alt_lab, fill = alt_lab)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .2, colour = NA) + geom_line(linewidth = .8) +
    facet_wrap(~ tie_lab, ncol = 2, scales = "free_x") + scale_colour_manual(values = D2[c(2, 3, 1)], name = NULL) + scale_fill_manual(values = D2[c(2, 3, 1)], name = NULL) +
    labs(x = "Candidate's ties to that side (5th to 95th percentile)", y = "Predicted joins per 1,000 candidates",
         caption = "Stage 2 alone on the joint model's disputes. Other tie variable and covariates at observed values.") + th
  sv(p, "FIG_stage2_by_ties", 8.5, 4.8) } else cat("skipped FIG_stage2_by_ties (no", f4, ")\n")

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
WH <- W[sample == "fmid" & q %in% c("S1NF.coal.R.1", "B:tie_opp", "O:tie_sum_A", "A:bbar")]
WH[, lab := factor(lab, levels = QM$lab[c(1, 2, 3, 4)], labels = c('"Coalition: less central target"', '"Join target (B): ties to attacker"', '"Originator (O): ties to attacker"', 'theta[A]~"(target trait)"'))]
p <- ggplot(WH, aes(window, est)) + geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 1, colour = "grey80") +
  geom_pointrange(aes(ymin = lo, ymax = hi), colour = D2[2], size = .35) + facet_wrap(~ lab, ncol = 2, scales = "free_y", labeller = label_parsed) + scale_x_continuous(breaks = 0:6) +
  labs(x = "Originator window (months after onset)", y = "Estimate with 95% bootstrap interval",
       caption = "Fatal MIDs. Window 1 (grey line) = main table, 2,000 draws; other windows 500 draws. Window 0 has no originator option.") + th
sv(p, "FIG_window_headline", 8.5, 6)
WT <- W[q %in% c("A:bbar", "B:bbar")]; WT[, lab := factor(q, levels = c("A:bbar", "B:bbar"), labels = c('theta[A]*":"~"join attacker"', 'theta[B]*":"~"join target"'))]
p <- ggplot(WT, aes(window, est, colour = smp)) + geom_hline(yintercept = 0, linetype = 3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = .45), size = .35) + facet_wrap(~ lab, ncol = 2, labeller = label_parsed) + scale_x_continuous(breaks = 0:6) +
  scale_colour_manual(values = D2[c(2, 3)], name = NULL) +
  labs(x = "Originator window (months after onset)", y = expression(theta~"with 95% bootstrap interval"), caption = "Window 1 = main table, 2,000 draws; other windows 500 draws.") + th
sv(p, "FIG_theta_window", 8.5, 4.5)
cat("PAPER_FIGURES_DONE", FG, "\n")
