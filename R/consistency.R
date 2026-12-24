## R/consistency.R -- directional consistency of every hypothesis across the model multiverse (PI 2026-12-19; docs/consistency_directions.md).
## Reads every cell CSV written by R/s2_05_sweep.R under --sweep_root/<model>/w<W>_<sample>/ (run_multiverse.sh step 2) and scores each
## hypothesis on the point estimate of each fitted cell:
##   predicted sign share (the consistency rule: >= 0.80 of scored specifications), share significant in the predicted direction (|z| > 1.96),
##   share significant in the opposite direction, and where opposite signs occur (by window, sample, positions file and IGO coding).
## Estimations scored per cell: stage-1 alone (S1NF), the joint model's stage 1 (S1, target FE), joint stage 2 (S2), stage 2 alone (S2ALONE);
## model C scores H2 / H3 on originator entry (S2C joint, S2ALONEC alone) and does not score H1.
## Significance uses the cells' analytic (two-way clustered) SEs; the bootstrap is reported separately for the named cells.
## Outputs (--out): consistency_cells.csv (one row per cell x hypothesis x estimation), consistency_by_hypothesis.csv / .tex,
##   consistency_flips.csv (predicted-sign share by dimension), consistency_named.csv (main and IGO-hyperedge measures), fig_speccurve.pdf
## PI 2026-12-23 surface block (consistency_surface.csv / .tex): coalition minus lone in the between-target stage 1 (S1NF; S1NFW for the Wald
##   test) and in the staying-out model (--stayout = run_multiverse.sh step 5's stayout_all.csv): share of cells significant with the main model's
##   sign for the material contrast (M, gap -1, > 0), the diagonal (MR, gap 1, > 0), the interaction difference (int, < 0) and the curvature
##   test (W_curv, chi2 p < .05). Tie-rule seeds pool into one family (A_lead1n_rand); staying-out cells form one family per sampling rate.
## Usage: Rscript R/consistency.R --sweep_root=DIR --directions=docs/consistency_directions.md --main_spec=ID --hyper_spec=ID [--status=complete|incomplete] [--stayout=CSV] --out=DIR
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
STATUS <- opt("status", "complete"); stopifnot(STATUS %in% c("complete", "incomplete"))   # GPT G-028
SOF <- opt("stayout"); ROOT <- opt("sweep_root"); DIRF <- opt("directions"); MAINS <- opt("main_spec"); HYPS <- opt("hyper_spec"); OUT <- opt("out")
stopifnot(!is.null(ROOT), dir.exists(ROOT), !is.null(OUT), file.exists(DIRF), !is.null(MAINS), !is.null(HYPS))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
set.seed(123)

## ---- hypothesis map: frozen copy of docs/consistency_directions.md (checked against its change log date below) ----
dl <- readLines(DIRF); stopifnot(any(grepl("^## Change log", dl)))
HYP <- rbindlist(list(
  data.table(hyp = "H1",  label = "Bilateral initiators avoid weaker targets",            alt = "bil",  axis = "M", gap =  1, sign = -1, stage1 = TRUE),
  data.table(hyp = "H2a", label = "Coalitions favour stronger targets",                   alt = "coal", axis = "M", gap = -1, sign =  1, stage1 = TRUE),
  data.table(hyp = "H2b", label = "Coalitions avoid weaker targets",                      alt = "coal", axis = "M", gap =  1, sign = -1, stage1 = TRUE),
  data.table(hyp = "H3a", label = "Coalitions avoid more central targets",                alt = "coal", axis = "R", gap = -1, sign = -1, stage1 = TRUE),
  data.table(hyp = "H3b", label = "Coalitions favour less central targets",               alt = "coal", axis = "R", gap =  1, sign =  1, stage1 = TRUE),
  data.table(hyp = "H3c", label = "Centrality penalises coalitions more than bilateral initiators", alt = "coal-bil", axis = "R", gap = -1, sign = -1, stage1 = TRUE),
  data.table(hyp = "H3d", label = "Coalitions favour targets that are stronger and less central at once", alt = "coal", axis = "MR", gap = 1, sign = 1, stage1 = TRUE),
  data.table(hyp = "H3e", label = "The stronger-and-less-central diagonal is more attractive to coalitions than to bilateral initiators", alt = "coal-bil", axis = "MR", gap = 1, sign = 1, stage1 = TRUE),
  data.table(hyp = "H4",  label = "Ties to the attacker deter defence",                   alt = "B",    axis = "tie_opp", gap = NA, sign = -1, stage1 = FALSE),
  data.table(hyp = "H5",  label = "Ties to the attacker recruit originators",             alt = "O",    axis = "tie_sum", gap = NA, sign =  1, stage1 = FALSE),
  data.table(hyp = "H6a", label = "Attacker-side joiners avoid the side facing a stronger target", alt = "A", axis = "M", gap = -1, sign = -1, stage1 = FALSE),
  data.table(hyp = "H6b", label = "Target-side joiners avoid the side facing a stronger attacker", alt = "B", axis = "M", gap = -1, sign = -1, stage1 = FALSE),
  data.table(hyp = "H7a", label = "Target trait lowers attacker-side joining",            alt = "A",    axis = "theta", gap = NA, sign = -1, stage1 = FALSE),
  data.table(hyp = "H7b", label = "Target trait lowers target-side joining",              alt = "B",    axis = "theta", gap = NA, sign = -1, stage1 = FALSE)))

## ---- read the cells ----
files <- list.files(ROOT, pattern = "^cells_.*\\.csv$", recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)
C <- rbindlist(lapply(files, function(f) { x <- fread(f); rel <- strsplit(sub(paste0("^", normalizePath(ROOT), "/"), "", normalizePath(f)), "/")[[1]]
  x[, model := rel[1]]; x }), fill = TRUE)
stopifnot(all(c("stage", "alt", "axis", "gap", "est", "se", "status", "spec_id", "positions_file", "window", "sample", "model") %in% names(C)))
cen <- unique(C[, .(model, window, sample, positions_file, spec_id, status)])[, .N, by = .(model, status)]
cat("cell census by model and status:\n"); print(dcast(cen, model ~ status, value.var = "N", fill = 0)); fwrite(dcast(cen, model ~ status, value.var = "N", fill = 0), file.path(OUT, "consistency_census.csv"))
if (STATUS == "incomplete") { writeLines("The sweep had gaps (ERROR / INVALID / FAILED cells): every summary in this folder is PROVISIONAL; see consistency_census.csv.", file.path(OUT, "INCOMPLETE.txt")); cat("WARNING: summarising an INCOMPLETE sweep\n") } else unlink(file.path(OUT, "INCOMPLETE.txt"))
C <- C[status == "OK"]; C[, gap := as.numeric(gap)]

## ---- score every cell x hypothesis x estimation ----
EST <- list(stage1_alone = "S1NF", joint_stage1 = "S1", joint = "S2", stage2_alone = "S2ALONE")
score <- function(h) {
  out <- list()
  for (en in names(EST)) { stg <- EST[[en]]
    if (h$stage1 && !(stg %in% c("S1NF", "S1"))) next
    if (!h$stage1 && !(stg %in% c("S2", "S2ALONE"))) next
    if (h$axis == "theta" && stg != "S2") next
    x <- C[!grepl("^C", model) & stage == stg & alt == h$alt & axis == h$axis & (is.na(h$gap) | gap == h$gap)]
    if (!h$stage1) x <- rbind(x, C[grepl("^C", model) & stage == stg & alt == h$alt & axis == h$axis & (is.na(h$gap) | gap == h$gap)])   # stage 2 is scored for C as well
    if (h$stage1 && h$alt %in% c("coal", "coal-bil")) {   # model B: the coalition hypotheses are scored separately for 1-partner and 2+-partner coalitions
      balt <- if (h$alt == "coal") c("coal1", "coal2p") else c("coal1-bil", "coal2p-bil")
      xb <- C[grepl("^B", model) & stage == stg & alt %in% balt & axis == h$axis & gap == h$gap]
      if (nrow(xb)) { xb[, model := paste0(model, ":", alt)]; x <- rbind(x, xb) } }
    if (nrow(x)) out[[length(out) + 1L]] <- x[, .(model, window, sample, positions_file, spec_id, est, se, estimation = en)] }
  ## model C: H2 / H3 on originator entry against the primary initiator - target gap (H1 not scored)
  if (h$stage1 && h$alt == "coal" && (h$gap == -1 || h$axis == "MR")) for (en in c("joint", "stage2_alone")) {   # review F4: C scores H2a / H3a / H3d only (docs)
    stg <- if (en == "joint") "S2C" else "S2ALONEC"   # was swallowed by the comment above (C recruitment rows were never scored)
    x <- C[grepl("^C", model) & stage == stg & alt == "O" & axis == h$axis & gap == h$gap]
    if (nrow(x)) out[[length(out) + 1L]] <- x[, .(model, window, sample, positions_file, spec_id, est, se, estimation = paste0(en, "_recruitment"))] }
  r <- rbindlist(out); if (!nrow(r)) return(NULL)
  r[, `:=`(hyp = h$hyp, label = h$label, sign = h$sign)]; r }
S <- rbindlist(lapply(seq_len(nrow(HYP)), function(i) score(HYP[i])))
S <- S[is.finite(est)]
S[, `:=`(z = est / se, right_sign = sign(est) == sign)]
S[, `:=`(sig_right = is.finite(z) & abs(z) > 1.96 & right_sign, sig_wrong = is.finite(z) & abs(z) > 1.96 & !right_sign)]
S[, igo := fifelse(grepl("^G[a-z0-9]+_hyper", spec_id), "hyperedge", fifelse(grepl("^G[a-z0-9]+_cos", spec_id), "cosine", fifelse(grepl("igo", spec_id), "count", "no IGO layer")))]   # review F8
fwrite(S, file.path(OUT, "consistency_cells.csv"))

## ---- summaries ----
BY <- S[, .(n_specs = .N, share_right_sign = mean(right_sign), share_sig_right = mean(sig_right), share_sig_wrong = mean(sig_wrong),
            median_est = median(est)), by = .(hyp, label, model, estimation)][order(hyp, model, estimation)]
BY[, consistent := share_right_sign >= 0.80]; BY[, sweep_status := STATUS]
fwrite(BY, file.path(OUT, "consistency_by_hypothesis.csv"))
FL <- rbindlist(lapply(c("window", "sample", "positions_file", "igo"), function(dm)
  S[, .(n = .N, share_right_sign = mean(right_sign), share_sig_wrong = mean(sig_wrong)), by = c("hyp", "model", "estimation", dm)][, dimension := dm][, level := as.character(get(dm))][, (dm) := NULL]), fill = TRUE)
fwrite(FL[order(hyp, model, estimation, dimension, level)], file.path(OUT, "consistency_flips.csv"))
NM <- S[spec_id %in% c(MAINS, HYPS)][order(hyp, model, estimation, spec_id, window, sample)]
fwrite(NM, file.path(OUT, "consistency_named.csv"))

## ---- LaTeX: share with the predicted sign (share significant in the predicted direction), per hypothesis x model, joint and alone ----
tx <- BY[, .(cell = sprintf("%.2f (%.2f)", share_right_sign, share_sig_right)), by = .(hyp, model, estimation)]
tw <- dcast(tx, hyp + estimation ~ model, value.var = "cell", fill = "--")
mods <- setdiff(names(tw), c("hyp", "estimation"))
lines <- c("\\begin{table}[!htbp]\\centering\\small", "\\caption{Directional consistency across the model multiverse}\\label{tab:consistency}",
           paste0("\\begin{tabular}{ll", strrep("c", length(mods)), "}"), "\\hline",
           paste0("Hypothesis & Estimation & ", paste(gsub("_", "\\\\_", mods), collapse = " & "), " \\\\"), "\\hline",
           apply(tw, 1, function(r) paste0(r[["hyp"]], " & ", gsub("_", " ", r[["estimation"]]), " & ", paste(r[mods], collapse = " & "), " \\\\")),
           "\\hline", paste0("\\multicolumn{", 2 + length(mods), "}{p{0.95\\linewidth}}{\\footnotesize Share of specifications whose point estimate has the predicted sign; in parentheses the share significant in the predicted direction (clustered SEs: three-way for stage 1, two-way for stage 2, $|z| > 1.96$; the dispute bootstrap is reported for the named cells). A hypothesis is directionally consistent when the first share is at least 0.80.}\\\\"),
           "\\end{tabular}", "\\end{table}")
writeLines(lines, file.path(OUT, "consistency_by_hypothesis.tex"))

## ---- specification curves (joint estimation; model C recruitment rows for H2 / H3) ----
P <- S[estimation %in% c("joint", "joint_recruitment", "stage1_alone")]   # review F7: stage-1 hypotheses on the between-target S1NF (the doc's main statistic)
P[, family := sub("_(dispwt|dropcoal|lead1|leadonly|leadentry)", "", model)]   # A, B:coal1, B:coal2p, C (colour)
P[, frame := fcase(grepl("_dispwt", model), "dispute-weighted", grepl("_dropcoal", model), "top-6 coalition disputes dropped",   # shape
                    grepl("_lead1", model), "one decision per dispute (main)", grepl("_leadonly", model), "COW originators only",
                    grepl("_leadentry", model), "COW originators, entry-weighted", default = "per event")]
P[, rk := frank(est, ties.method = "first"), by = .(hyp, model, estimation)]
P[, panel := paste0(hyp, ": ", label, ifelse(estimation == "joint_recruitment", " (C: recruitment)", ""))]
P[, panel := gsub("(.{1,38})(\\s|$)", "\\1\n", panel)]   # two-line facet text, no angled labels
g <- ggplot(P, aes(rk, est, colour = family, shape = frame)) + geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_point(size = 0.6, alpha = 0.7) + facet_wrap(~ panel, scales = "free", ncol = 4) + scale_colour_brewer(palette = "Dark2") +
  labs(x = "Specification (ranked within model)", y = "Point estimate", colour = "Model", shape = "Frame") +
  theme_bw(base_size = 8) + theme(legend.position = "bottom", strip.text = element_text(size = 7))
ggsave(file.path(OUT, "fig_speccurve.pdf"), g, width = 10, height = 8)

## ---- surface block (PI 2026-12-23) ----
SURF <- data.table(quantity = c("material (stronger target)", "diagonal (stronger and less central)", "interaction difference", "curvature test"),
                   stage = c("S1NF", "S1NF", "S1NF", "S1NFW"), axis = c("M", "MR", "int", "W_curv"), gap = c(-1, 1, NA, NA), sign = c(1, 1, -1, NA))
fam <- function(m) sub("_s[0-9]+$", "", m)
sv <- function(X, src) rbindlist(lapply(seq_len(nrow(SURF)), function(i) { q <- SURF[i]
  x <- X[stage == q$stage & alt == "coal-bil" & axis == q$axis & (is.na(q$gap) | gap == q$gap) & is.finite(est) & is.finite(se)]
  if (!nrow(x)) return(NULL)
  x[, sig := if (is.na(q$sign)) pchisq(est, se, lower.tail = FALSE) < 0.05 else abs(est / se) > 1.96 & sign(est) == q$sign]
  x[, wrong := if (is.na(q$sign)) FALSE else abs(est / se) > 1.96 & sign(est) != q$sign]
  x[, .(source = src, quantity = q$quantity, n_cells = .N, share_sig_main_sign = mean(sig), share_sig_opposite = mean(wrong), median_est = median(est)), by = family] }))
CS <- C[grepl("lead1n", model)][, family := fam(model)]
SU <- sv(CS, "between targets (S1NF)")
if (!is.null(SOF) && file.exists(SOF)) { SO <- fread(SOF); SO[, `:=`(stage = fifelse(axis %in% c("W_curv", "W_surf"), "S1NFW", "S1NF"), family = paste0("stayout_r", none_rate))]
  SU <- rbind(SU, sv(SO, "staying out")) } else cat("no staying-out summary given (--stayout): surface block has the sweep cells only\n")
if (!is.null(SU) && nrow(SU)) { SU[, sweep_status := STATUS]; fwrite(SU, file.path(OUT, "consistency_surface.csv"))
  st <- dcast(SU[, .(row = paste(source, family, sep = ": "), quantity, cell = sprintf("%.2f (%d)", share_sig_main_sign, n_cells))], row ~ quantity, value.var = "cell", fill = "--")
  qn <- setdiff(names(st), "row")
  writeLines(c("\\begin{table}[!htbp]\\centering\\small", "\\caption{Coalition minus lone attack surfaces across the multiverse}\\label{tab:consistency_surface}",
    paste0("\\begin{tabular}{l", strrep("c", length(qn)), "}"), "\\hline", paste0("Model family & ", paste(qn, collapse = " & "), " \\\\"), "\\hline",
    apply(st, 1, function(r) paste0(gsub("_", "\\\\_", r[["row"]]), " & ", paste(r[qn], collapse = " & "), " \\\\")), "\\hline",
    paste0("\\multicolumn{", 1 + length(qn), "}{p{0.95\\linewidth}}{\\footnotesize Share of cells significant with the main model's sign (number of cells in parentheses). Contrasts: clustered SEs, $|z| > 1.96$; curvature: Wald $\\chi^2_3$, $p < .05$.}\\\\"),
    "\\end{tabular}", "\\end{table}"), file.path(OUT, "consistency_surface.tex"))
  cat("surface block:\n"); print(SU[, .(source, family, quantity, n_cells, share = round(share_sig_main_sign, 2))]) } else cat("no lead1n cells: surface block skipped\n")

cat(sprintf("hypotheses x models x estimations: %d; directionally consistent: %d\n", nrow(BY), sum(BY$consistent)))
print(BY[, .(hyp, model, estimation, n_specs, share_right_sign = round(share_right_sign, 2), share_sig_right = round(share_sig_right, 2), share_sig_wrong = round(share_sig_wrong, 2))])
cat("CONSISTENCY_DONE\n")
