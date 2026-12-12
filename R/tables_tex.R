## R/tables_tex.R -- LaTeX exports of the manuscript tables from the pipeline's CSV outputs (PI 2026-12-11). No estimation here.
## Writes into --paper/tex/:
##   tab_summary.tex             summary statistics (R/table_summary.R -> summary_stats.csv)
##   tab_main.tex                main table (PI 2026-12-11): the five-model ladder of joint models, fatal MIDs (main_table/fmid/main_table_ladder_long.csv)
##   tab_main_allmids.tex        same, all MIDs (appendix)
##   tab_stage_alone.tex         appendix: stage 1 between targets, stage 2 alone and the full joint model, fatal MIDs (main_table/fmid/main_table_long.csv)
##   tab_stage_alone_allmids.tex same, all MIDs
##   tab_perm.tex                permutation tests, fatal MIDs (permutation/fmid/permutation_results.csv); tab_perm_allmids.tex all MIDs (appendix)
##   tab_loo.tex      leave-own-dispute-out check (loo_theta_v2b/loo_theta_boot.csv + loo_boot_draws.rds)
## Coefficient tables: estimate with stars on one line, 95% percentile interval on the line below (portrait).
## Stars: * p < .10, ** p < .05, *** p < .01, two-sided percentile-bootstrap p (2 x the smaller share of draws on either side of 0).
## Usage: Rscript R/tables_tex.R --paper=output_init/paper [--loo=loo_theta_v2b]
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
PP <- opt("paper"); LOO <- opt("loo", "loo_theta_v2b"); stopifnot(!is.null(PP), dir.exists(PP))
TX <- file.path(PP, "tex"); dir.create(TX, showWarnings = FALSE)
NOTE <- "Two-stage dispute bootstrap, 95\\% percentile intervals in brackets. $^{\\dagger}\\,p<.10$, $^{*}\\,p<.05$, $^{**}\\,p<.01$, $^{***}\\,p<.001$ (two-sided percentile-bootstrap $p$, twice the share of usable draws on the far side of zero; $^{***}$ means no usable draw crosses zero)."
num <- function(x, d = 2) { s <- formatC(round(x, d), format = "f", digits = d); s[s == formatC(0, format = "f", digits = d) & x < 0] <- formatC(0, format = "f", digits = d); sub("^-", "$-$", s) }
## marks (PI 2026-12-12): dagger p < .10, * p < .05, ** p < .01, *** p < .001; star_csv is the plain-text form main_table.R writes in its cell column (+ for dagger)
star <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "$^{***}$", ifelse(p < .01, "$^{**}$", ifelse(p < .05, "$^{*}$", ifelse(p < .10, "$^{\\dagger}$", "")))))
star_csv <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", ifelse(p < .10, "+", "")))))
cell_marks <- function(cell) ifelse(grepl("\\]", cell), sub("^.*\\]", "", cell), "")
pboot <- function(x) { x <- x[is.finite(x)]; 2 * min(mean(x > 0), mean(x < 0)) }
wr <- function(lines, f) { writeLines(lines, file.path(TX, f)); cat("wrote", file.path(TX, f), "\n") }

## ---- coefficient tables ----
COLS <- c("(1) Stage 1, between targets", "(2) Stage 2 alone", "(3) Joint: stage 1 within targets", "(3) Joint: stage 2")
GROUPS <- list(c("bil", "Stage 1. Bilateral initiators"), c("coal", "Stage 1. Coalition originators"), c("join A", "Stage 2. Join the attacking side (A)"),
               c("join B", "Stage 2. Join the target's side (B)"), c("join O", "Stage 2. Enter as an originator (O)"))
ROWS <- c("weaker target (material gap +1)", "stronger target (material gap -1)", "less central target (relational gap +1)", "more central target (relational gap -1)",
          "target side weaker (material gap +1)", "target side stronger (material gap -1)", "target side less central (relational gap +1)", "target side more central (relational gap -1)",
          "attacking side weaker (material gap +1)", "attacking side stronger (material gap -1)", "attacking side less central (relational gap +1)", "attacking side more central (relational gap -1)",
          "recruitment ties", "ties to the opposing side", "theta (target trait)")
lab <- function(r) { r <- sub("theta \\(target trait\\)", "$\\\\theta$ (target trait $\\\\bar{b}$)", r); r <- sub(" gap ", " ", r); r <- gsub("\\+1", "$+1$", r); r <- gsub(" -1\\)", " $-1$)", r)
  paste0(toupper(substr(r, 1, 1)), substr(r, 2, nchar(r))) }
coef_table <- function(f, caption, label, extra) {
  L <- fread(f); stopifnot(all(c("column", "row", "est", "lo", "hi", "p_boot", "cell") %in% names(L)), all(L$column %in% COLS))
  ## the stars here must equal the stars the main-table step printed (cell column)
  chk <- cell_marks(L$cell); ours <- ifelse(is.finite(L$lo), star_csv(L$p_boot), ""); if (!identical(chk, ours)) stop("star mismatch with main_table cell column in ", f)
  out <- c("\\begin{table}[p]", "\\centering", "\\renewcommand{\\baselinestretch}{1}\\scriptsize", "\\renewcommand{\\arraystretch}{0.82}", paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"),
           "\\begin{tabular}{l cccc}", "\\toprule",
           " & (1) & (2) & \\multicolumn{2}{c}{(3) Joint model} \\\\ \\cmidrule(lr){4-5}",
           " & Stage 1, & Stage 2 & Stage 1, & Stage 2 \\\\", " & between targets & alone & within targets & \\\\", "\\midrule")
  n_rows <- 0L
  for (g in GROUPS) {
    rr <- unique(L[startsWith(row, paste0(g[1], " ")), row]); rr <- rr[order(match(sub(paste0("^", g[1], " "), "", rr), ROWS))]; stopifnot(length(rr) > 0)
    out <- c(out, paste0("\\multicolumn{5}{l}{\\textit{", g[2], "}} \\\\"))
    for (r in rr) { x <- L[row == r]; e <- vapply(COLS, function(cc) { y <- x[column == cc]; if (nrow(y)) paste0(num(y$est), star(y$p_boot)) else "" }, "")
      i <- vapply(COLS, function(cc) { y <- x[column == cc]; if (nrow(y)) paste0("[", num(y$lo), ", ", num(y$hi), "]") else "" }, "")
      out <- c(out, paste0("\\quad ", lab(sub(paste0("^", g[1], " "), "", r)), " & ", paste(e, collapse = " & "), " \\\\"),
               paste0(" & ", paste(i, collapse = " & "), " \\\\")); n_rows <- n_rows + 1L } }
  stopifnot(n_rows == uniqueN(L$row))
  c(out, "\\bottomrule", "\\end{tabular}", "\\par\\medskip", paste0("\\parbox{\\textwidth}{\\footnotesize\\textit{Note.} ", NOTE, " ", extra, "}"), "\\end{table}") }
N <- fread(file.path(PP, "main_table/fmid/main_table_n.csv")); print(N)
for (f in c("tab_allmids.tex")) if (file.exists(file.path(TX, f))) { file.remove(file.path(TX, f)); cat("removed obsolete", f, "\n") }   # replaced by tab_main_allmids / tab_stage_alone_allmids (2026-12-11)
wr(coef_table(file.path(PP, "main_table/fmid/main_table_long.csv"), "Stage 1 between targets and stage 2 alone, fatal MIDs (main measure, originator window 1 month)", "tab:stagealone",
              "Stage-1 contrasts compare a target at a gap of $+1$ or $-1$ with a target at parity. Recruitment ties are ties to the side the state would join; ties to the opposing side are ties to the side it would fight. Column (3) is the full joint model (Table~\\ref{tab:main}, column 5), which adds the dispute's mean stage-1 target fixed effect ($\\bar{b}$) to stage 2. Sample sizes in Table~\\ref{tab:summary}."),
   "tab_stage_alone.tex")
wr(coef_table(file.path(PP, "main_table/mid/main_table_long.csv"), "Stage 1 between targets and stage 2 alone, all MIDs", "tab:stagealone_allmids", "Same specification as Table~\\ref{tab:stagealone}, estimated on all MIDs."), "tab_stage_alone_allmids.tex")

## ---- main table: the five-model ladder of joint models (PI 2026-12-11); one column per model, stage-1 rows above stage-2 rows ----
LCOLS <- c("(1) Linear gaps", "(2) Gap surface", "(3) + Ties", "(4) + Dyadic controls", "(5) Full model")
LGROUPS <- list(c("bil", "Stage 1 (within targets). Bilateral initiators"), c("coal", "Stage 1 (within targets). Coalition originators"), c("join A", "Stage 2. Join the attacking side (A)"),
                c("join B", "Stage 2. Join the target's side (B)"), c("join O", "Stage 2. Enter as an originator (O)"))
ladder_table <- function(f, fn, caption, label, extra) {
  L <- fread(f); stopifnot(all(c("column", "row", "est", "lo", "hi", "p_boot", "cell") %in% names(L)), setequal(unique(L$column), LCOLS))
  chk <- cell_marks(L$cell); ours <- ifelse(is.finite(L$lo), star_csv(L$p_boot), ""); if (!identical(chk, ours)) stop("star mismatch with main_table cell column in ", f)
  NN <- fread(fn); stopifnot(identical(NN$column, LCOLS), uniqueN(NN$disputes) == 1L, uniqueN(NN$s2_rows) == 1L)
  out <- c("\\begin{table}[p]", "\\centering", "\\renewcommand{\\baselinestretch}{1}\\scriptsize", "\\renewcommand{\\arraystretch}{0.82}", "\\setlength{\\tabcolsep}{4pt}",
           paste0("\\caption{", caption, "}"), paste0("\\label{", label, "}"), "\\begin{tabular}{l ccccc}", "\\toprule",
           " & (1) & (2) & (3) & (4) & (5) \\\\", " & Linear & Gap & $+$ Ties & $+$ Dyadic & Full \\\\", " & gaps & surface & & controls & model \\\\", "\\midrule")
  n_rows <- 0L
  for (g in LGROUPS) {
    rr <- unique(L[startsWith(row, paste0(g[1], " ")), row]); rr <- rr[order(match(sub(paste0("^", g[1], " "), "", rr), ROWS))]; stopifnot(length(rr) > 0, !anyNA(match(sub(paste0("^", g[1], " "), "", rr), ROWS)))
    out <- c(out, paste0("\\multicolumn{6}{l}{\\textit{", g[2], "}} \\\\"))
    for (r in rr) { x <- L[row == r]; e <- vapply(LCOLS, function(cc) { y <- x[column == cc]; if (nrow(y) && is.finite(y$est)) paste0(num(y$est), star(y$p_boot)) else "" }, "")
      i <- vapply(LCOLS, function(cc) { y <- x[column == cc]; if (nrow(y) && is.finite(y$lo)) paste0("[", num(y$lo), ", ", num(y$hi), "]") else "" }, "")
      out <- c(out, paste0("\\quad ", lab(sub(paste0("^", g[1], " "), "", r)), " & ", paste(e, collapse = " & "), " \\\\"), paste0(" & ", paste(i, collapse = " & "), " \\\\")); n_rows <- n_rows + 1L } }
  stopifnot(n_rows == uniqueN(L$row))
  yn <- function(v) paste(ifelse(v, "Yes", "No"), collapse = " & ")
  out <- c(out, "\\midrule", paste0("Stage-1 controls & ", yn(c(F, F, F, T, T)), " \\\\"), paste0("Stage-2 dyadic controls & ", yn(c(F, F, F, T, T)), " \\\\"),
           paste0("Stage-2 side composition & ", yn(c(F, F, F, F, T)), " \\\\"),
           paste0("Stage-1 events & ", paste(format(NN$s1_events, big.mark = ","), collapse = " & "), " \\\\"), paste0("Stage-2 disputes & ", paste(format(NN$disputes, big.mark = ","), collapse = " & "), " \\\\"),
           paste0("Stage-2 candidate rows & ", paste(format(NN$s2_rows, big.mark = ","), collapse = " & "), " \\\\"), paste0("Usable bootstrap draws & ", paste(format(NN$draws_usable, big.mark = ","), collapse = " & "), " \\\\"))
  c(out, "\\bottomrule", "\\end{tabular}", "\\par\\medskip",
    paste0("\\parbox{\\textwidth}{\\footnotesize\\textit{Note.} ", NOTE, " ", max(NN$draws_attempted), " draws attempted per model with the same dispute weights in every column;",
           " draws whose stage-1 fit does not converge are dropped, so the usable draws (bottom row) differ across columns. Intervals and stars are reported only when at least 80\\% of draws are usable",
           if (any(NN$draws_usable < 0.8 * NN$draws_attempted)) paste0(" (not met in column", if (sum(NN$draws_usable < 0.8 * NN$draws_attempted) > 1) "s" else "", " ",
             paste0("(", which(NN$draws_usable < 0.8 * NN$draws_attempted), ")", collapse = ", "), ", which show point estimates only)") else "", ". ", extra, "}"), "\\end{table}") }
LNOTE <- paste("All columns are the joint two-stage model: stage 1 with target fixed effects (within targets), stage 2 with the dispute's mean stage-1 target fixed effect ($\\bar{b}$), on the same disputes.",
               "Each column adds one block: (1) linear gaps; (2) squared gaps and their product; (3) ties to both sides (recruitment ties: to the side the state would join; ties to the opposing side: to the side it would fight);",
               "(4) the stage-1 controls and the same directed controls toward the opposing side in stage 2 (both stages change, so a move from (3) to (4) cannot be split between them); (5) the side composition (ATOP pact with the side joined, its capability share, the size of each side).",
               "All columns include the likely-joiner indicator. $\\theta$ is interpreted only in column (5); in (1)--(4) $\\bar{b}$ also absorbs the omitted terms. Contrasts compare a gap of $+1$ or $-1$ with parity; in (1) the gaps enter linearly, so the two contrasts are equal and opposite by construction.")
wr(ladder_table(file.path(PP, "main_table/fmid/main_table_ladder_long.csv"), file.path(PP, "main_table/fmid/main_table_ladder_n.csv"),
                "Target selection and joining in fatal MIDs (main measure, originator window 1 month)", "tab:main", LNOTE), "tab_main.tex")
wr(ladder_table(file.path(PP, "main_table/mid/main_table_ladder_long.csv"), file.path(PP, "main_table/mid/main_table_ladder_n.csv"),
                "Target selection and joining in all MIDs", "tab:main_allmids", "Same models as Table~\\ref{tab:main}, estimated on all MIDs."), "tab_main_allmids.tex")

## ---- summary statistics ----
S <- fread(file.path(PP, "tex/summary_stats.csv")); stopifnot(all(c("q1", "median", "q3") %in% names(S)))   # quartiles required (PI standard 2026-12-12); rerun R/table_summary.R if missing
PAN <- c(A = "Panel A. Stage 1, initiator-event $\\times$ candidate target", B = "Panel B. Stage 2, candidate $\\times$ dispute (joint-model disputes)", C = "Panel C. Counts")
o <- c("\\begin{table}[p]", "\\centering", "\\renewcommand{\\baselinestretch}{1}", "\\scriptsize", "\\renewcommand{\\arraystretch}{0.9}", "\\caption{Summary statistics, fatal MIDs}", "\\label{tab:summary}",
       "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{l r r r r r r r r}", "\\toprule", "Variable & $N$ & Mean & SD & Min & Q1 & Median & Q3 & Max \\\\", "\\midrule")
for (p in c("A", "B", "C")) { o <- c(o, paste0("\\multicolumn{9}{l}{\\textit{", PAN[[p]], "}} \\\\"))
  for (k in which(S$panel == p)) { s <- S[k]
    o <- c(o, if (p == "C") paste0("\\quad ", s$label, " & ", format(s$n, big.mark = ","), " & & & & & & & \\\\")
              else paste0("\\quad ", s$label, " & ", format(s$n, big.mark = ","), " & ", num(s$mean), " & ", num(s$sd), " & ", num(s$min), " & ", num(s$q1), " & ", num(s$median), " & ", num(s$q3), " & ", num(s$max), " \\\\")) } }
wr(c(o, "\\bottomrule", "\\end{tabular}", "\\par\\medskip",
     "\\parbox{\\textwidth}{\\footnotesize\\textit{Note.} Main measure, originator window 1 month. Predictors and controls of the full model (Table~\\ref{tab:main}, column 5); squared gaps and interaction terms are omitted (functions of the listed variables). Gaps are scaled (material, log CINC share; relational, log PageRank). Stage-2 side terms are measured toward the closest member (geography), the share of democratic members (democracy) or any member (binary indicators). Continuous stage-1 controls (log capital distance, log prior MIDs) are centred over the stage-1 rows; stage-2 terms are not centred. $\\bar{b}$ is centred over repeat targets, so its dispute-level mean need not be zero.}",
     "\\end{table}"), "tab_summary.tex")

## ---- permutation tests ----
QL <- c("S1NF.coal.R.1" = "Coalition, less central target", "S1NF.coal.R.-1" = "Coalition, more central target", "S1NF.diff.R.1" = "Coalition minus bilateral, less central",
        "S1NF.diff.R.-1" = "Coalition minus bilateral, more central", "S1NF.bil.R.1" = "Bilateral, less central target", "S1NF.bil.R.-1" = "Bilateral, more central target",
        "B:ties_to_attacker" = "Join target (B), ties to attacker", "O:ties_to_attacker" = "Originator (O), ties to attacker", "A:ties_to_attacker" = "Join attacker (A), ties to attacker",
        "A:theta" = "$\\theta_A$", "B:theta" = "$\\theta_B$")
## one table per sample (PI 2026-12-11: fatal MIDs in the main text, all MIDs in the appendix)
for (sm in c("fmid", "mid")) {
  P <- fread(file.path(PP, "permutation", sm, "permutation_results.csv")); P <- P[quantity %in% names(QL)]; P[, ord := match(quantity, names(QL))]; P <- P[order(test, ord)]
  stopifnot(nrow(P) > 0, uniqueN(P$n_perm) == 1L)
  o <- c("\\begin{table}[p]", "\\centering", "\\renewcommand{\\baselinestretch}{1}", "\\scriptsize",
         paste0("\\caption{Permutation tests for the headline results, ", if (sm == "fmid") "fatal MIDs" else "all MIDs", "}"), paste0("\\label{tab:perm", if (sm == "mid") "_allmids" else "", "}"),
         "\\begin{tabular}{c l c c c c}", "\\toprule", "Test & Quantity & Observed & Perm.\\ mean & 95\\% perm.\\ range & $p$ \\\\", "\\midrule",
         P[, paste0(test, " & ", QL[quantity], " & ", num(observed), " & ", num(perm_mean), " & [", num(perm_lo), ", ", num(perm_hi), "] & ", formatC(p_perm, format = "f", digits = 3), " \\\\")])
  wr(c(o, "\\bottomrule", "\\end{tabular}", "\\par\\medskip",
       paste0("\\parbox{\\textwidth}{\\footnotesize\\textit{Note.} ", P$n_perm[1], " permutations per test, seed $123+i$. Two-sided $p$ against the permutation distribution. Tests: (1) relational gaps shuffled within stage-1 events; (2) ties to the attacker shuffled within disputes; (3) $\\bar{b}$ shuffled across disputes; (4) target fixed effects shuffled across repeat targets, $\\bar{b}$ rebuilt. $\\theta_O$ omitted (see text).",
              if (sm == "mid") " Test (1) is run on fatal MIDs only." else "", "}"),
       "\\end{table}"), if (sm == "fmid") "tab_perm.tex" else "tab_perm_allmids.tex") }

## ---- leave-own-dispute-out check ----
if (!file.exists(file.path(PP, LOO, "loo_theta_boot.csv"))) { cat("skipped tab_loo.tex (no", file.path(PP, LOO), "; run the leave-out check first)\n") } else {
LT <- fread(file.path(PP, LOO, "loo_theta_boot.csv")); DRW <- readRDS(file.path(PP, LOO, "loo_boot_draws.rds"))$rows
CL <- c(full511 = "Full $\\bar{b}$, 511", loo511 = "Leave-out, 511", full457 = "Full $\\bar{b}$, 457", loo457 = "Leave-out, 457")
cellL <- function(cc, al) { y <- LT[column == cc & quantity == paste0(al, ":theta")]; stopifnot(nrow(y) == 1); x <- DRW[[paste0(cc, ":", al, ":theta")]]; stopifnot(!is.null(x))
  paste0(num(y$est), star(pboot(x)), " [", num(y$pct_lo), ", ", num(y$pct_hi), "]") }
o <- c("\\begin{table}[p]", "\\centering", "\\renewcommand{\\baselinestretch}{1}", "\\footnotesize", "\\caption{Leave-own-dispute-out check on $\\bar{b}$: $\\theta$ by joining option}", "\\label{tab:loo}",
       "\\begin{tabular}{l cccc}", "\\toprule", paste0(" & ", paste(CL, collapse = " & "), " \\\\"), "\\midrule",
       vapply(c("A", "B", "O"), function(al) paste0(al, " & ", paste(vapply(names(CL), cellL, "", al = al), collapse = " & "), " \\\\"), ""))
wr(c(o, "\\bottomrule", "\\end{tabular}", "\\par\\medskip",
     paste0("\\parbox{\\textwidth}{\\footnotesize\\textit{Note.} ", NOTE, " ", max(LT$n_draws), " usable draws, same weights as the main table, leave-out refits inside every draw. The ``Full $\\bar{b}$, 511'' column uses this draw subset, so its intervals differ slightly from Table~\\ref{tab:main}. 457 = disputes informative for the check (excludes 27 whose target is a repeat target only through their own choices and 27 with no stage-1 events).}"),
     "\\end{table}"), "tab_loo.tex")
}
cat("TABLES_TEX_DONE", TX, "\n")
