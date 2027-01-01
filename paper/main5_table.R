## paper/main5_table.R -- the paper's main table: five models on the settled specification, one row set, LaTeX + CSV.
## Columns (PI 2027-01-01):
##   (1) Stage 1      staying-out conditional logit, point fit, three-way clustered SEs     R/s1_stayout.R            --s1
##   (2) Stage 2      monthly joining MNL alone (no target trait), two-way clustered SEs   paper/s2_alone.R          --s2
##   (3) Joint bootstrap   two-stage model (stage 1 between targets -> target FE -> theta -> stage 2), dispute Bayesian bootstrap
##                                                                                          R/s2_monthly_main.R --B   --joint
##   (4) Latent additive effects          Bayes rung 2a (sender effect shared across stages + stage-2 dispute effect)   --lae
##   (5) Additive and multiplicative effects (AME)   Bayes rung 2c (rung 2b + K = 1 sender x target term)             --ame
## Rows: by stage, then predictor type. Stage 1: coalition - solo contrasts, attack surface (solo, coalition), initiator traits,
## dyadic controls. Stage 2 (A join the attacker, B join the target; O co-originate goes to the appendix table): attack surface,
## ties, target trait theta, side and dispute controls.
## Cells: estimate (SE): (1)-(2) analytic; (3) point and bootstrap SD; (4)-(5) posterior mean and SD (contrast rows: SD from the
## 95% interval / 3.92). Marks *** .001, ** .01, * .05, dagger .1; one-sided in the predicted direction where pred != 0, else
## two-sided. (3): share of draws past 0; (4)-(5): posterior P(> 0); (1)-(2): normal.
## Stops if a column's inputs are missing unless --draft=1 (then the column prints "not yet run").
## Usage: Rscript paper/main5_table.R --s1=DIR --s2=DIR --joint=DIR --lae=DIR --ame=DIR --out=DIR [--draft=0] [--headline=c5]
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
DIRS <- list(c1 = opt("s1"), c2 = opt("s2"), c3 = opt("joint"), c4 = opt("lae"), c5 = opt("ame")); OUT <- opt("out"); DRAFT <- opt("draft", "0") == "1"
stopifnot(!is.null(OUT), all(!vapply(DIRS, is.null, TRUE))); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
COLS <- c(c1 = "(1) Stage 1", c2 = "(2) Stage 2", c3 = "(3) Joint bootstrap", c4 = "(4) Latent additive effects", c5 = "(5) Additive and multiplicative effects")
need <- list(c1 = c("s1_stayout_coef.csv", "s1_stayout_f45.csv"), c2 = c("s2_alone_coef.csv", "s2_alone_n.csv"),
             c3 = c("monthly_main_table.csv", "monthly_main_draws.rds"), c4 = c("rung2a_compare.csv", "rung2a_contrasts.csv", "rung2a_draws.rds"),
             c5 = c("rung2c_compare.csv", "rung2c_contrasts.csv", "rung2c_draws.rds"))
have <- vapply(names(DIRS), function(k) all(file.exists(file.path(DIRS[[k]], need[[k]]))), TRUE)
if (!all(have)) { msg <- paste("missing inputs for", paste(COLS[!have], collapse = "; ")); if (DRAFT) message("DRAFT: ", msg) else stop(msg) }

## ---- 1. one long table per column: key, est, se, p_pos = P(estimate > 0) (or its normal analogue) ------------------------------
## contrast keys (stage 1, coalition - solo): C:M-1 target one unit stronger, C:R+1 one unit less central, C:R-1 more central,
## C:diag stronger and less central (dM = -1, dR = +1), C:int = -(coalition - solo dMR): at the diagonal dM x dR = -1, so positive = more than additive. Other keys = coefficient names.
ppos_z <- function(est, se) pnorm(est / se)
L <- list()
if (have[["c1"]]) { d <- DIRS$c1
  cf <- fread(file.path(d, "s1_stayout_coef.csv")); stopifnot("se_disp" %in% names(cf)); cf <- cf[, .(key = term, est, se = se_disp)]   # PI 2027-01-01: dispute-clustered SEs (the most conservative of the three stored)
  f5 <- fread(file.path(d, "s1_stayout_f45.csv"))[alt == "coal-bil"]
  f5[, key := fcase(axis == "M" & gap == -1, "C:M-1", axis == "R" & gap == 1, "C:R+1", axis == "R" & gap == -1, "C:R-1",
                    axis == "MR" & gap == 1, "C:diag", axis == "int_neg", "C:int", default = NA_character_)]
  stopifnot("se_disp" %in% names(f5)); f5 <- f5[!is.na(key), .(key, est, se = se_disp)]; stopifnot(nrow(f5) == 5L, !anyDuplicated(f5$key))
  L$c1 <- rbind(cf, f5)[, p_pos := ppos_z(est, se)] }
if (have[["c2"]]) L$c2 <- fread(file.path(DIRS$c2, "s2_alone_coef.csv"))[, .(key = term, est, se)][, p_pos := ppos_z(est, se)]
if (have[["c3"]]) { d <- DIRS$c3
  SM <- fread(file.path(d, "monthly_main_table.csv")); DR <- readRDS(file.path(d, "monthly_main_draws.rds"))
  DR <- if (is.list(DR) && !is.null(DR$M)) DR$M else DR; stopifnot(is.matrix(DR))
  f45 <- grep("^F45\\.[^.]+\\.coal-bil\\.", SM$quantity, value = TRUE); tag <- unique(sub("^F45\\.([^.]+)\\..*", "\\1", f45))
  tag <- intersect(tag, c("lead", "lead_nodrop", "main"))[1]; stopifnot(!is.na(tag))   # the main stage-1 fit's tag (not the F-02 side-gap columns)
  mapc <- setNames(c("C:M-1", "C:R+1", "C:R-1", "C:diag", "C:int"), paste0("F45.", tag, ".coal-bil.", c("M.-1", "R.1", "R.-1", "MR.1", "int_neg.NA")))
  SM <- SM[quantity %in% names(mapc) | grepl("^[ABO]:", quantity)][quantity %in% colnames(DR)]
  SM[, key := ifelse(quantity %in% names(mapc), mapc[quantity], quantity)]
  L$c3 <- SM[, { x <- DR[, quantity]; x <- x[is.finite(x)]; n <- length(x)
                 .(est = point, se = sd(x), p_pos = (sum(x > 0) + 0.5) / (n + 1)) }, by = .(key, quantity)][, quantity := NULL] }
bayes <- function(d, tag) { cm <- fread(file.path(d, sprintf("%s_compare.csv", tag)))
  dr <- as.data.frame(readRDS(file.path(d, sprintf("%s_draws.rds", tag))))
  stopifnot(all(cm$variable %in% names(dr)))
  ## stage-2 Bayes coefficients are on fit_mnl's scaled parameterization (bayes/export_rung0.R): b_scaled = b * pscale, pscale = se_scaled / se.
  ## Back to the original scale (the scale of columns 2 and 3); the sign and P(> 0) are unchanged. Stage-1 terms are not scaled.
  r2 <- as.data.table(readRDS(file.path(d, "rung0_standata.rds"))$ref2); stopifnot(all(c("term", "se", "se_scaled") %in% names(r2)), all(r2$se > 0))
  ps <- setNames(r2$se_scaled / r2$se, r2$term)
  co <- cm[, .(key = term, stage, est = mean, se = sd, p_pos = vapply(variable, function(v) mean(dr[[v]] > 0), 0))]
  stopifnot(all(co[stage == "S2", key] %in% names(ps)))
  co[stage == "S2", `:=`(est = est / ps[key], se = se / ps[key])]; co[, stage := NULL]
  ct <- fread(file.path(d, sprintf("%s_contrasts.csv", tag)))[contrast == "coal-solo"]
  ct[, key := fcase(point == "M-1", "C:M-1", point == "R+1", "C:R+1", point == "R-1", "C:R-1", point == "diag", "C:diag", default = NA_character_)]
  ct <- ct[!is.na(key), .(key, est = mean, se = (`q97.5` - `q2.5`) / 3.92, p_pos = p_gt0)]
  vb <- cm[term == "dMR_bil", variable]; vc <- cm[term == "dMR_coal", variable]; stopifnot(length(vb) == 1L, length(vc) == 1L)
  x <- dr[[vb]] - dr[[vc]]   # -(coalition - solo dMR): positive = stronger x less central more than additive (at the diagonal dM x dR = -1)
  out <- rbind(co, ct, as.data.table(list(key = "C:int", est = mean(x), se = sd(x), p_pos = mean(x > 0))))
  stopifnot(!anyDuplicated(out$key), nrow(ct) == 4L); out }
if (have[["c4"]]) L$c4 <- bayes(DIRS$c4, "rung2a")
if (have[["c5"]]) L$c5 <- bayes(DIRS$c5, "rung2c")

## ---- 2. the row set: stage, block, label, key, pred (predicted sign; 0 = two-sided) ------------------------------------------
R1 <- function(block, label, key, pred = 0) as.data.table(list(stage = "Stage 1: attack (staying out, solo or coalition)", block = block, label = unname(label), key = key, pred = pred))
SURF <- c(dM = "$\\Delta M$", dM2 = "$\\Delta M^2$", dR = "$\\Delta R$", dR2 = "$\\Delta R^2$", dMR = "$\\Delta M \\times \\Delta R$")
INIT <- c(k = "Intercept", Mi = "Capability", Rz = "Centrality", maj_i = "Major power", dem_i = "Democracy", mid_any = "Any MID at $t-1$", lnsys = "Log system size")
DYAD <- c(contig = "Contiguity", lcap = "Log capability ratio", tdem = "Target democracy", demx = "Joint democracy", ally = "Alliance",
          tmaj = "Target major power", majx = "Joint major power", mid1 = "Dyadic MID at $t-1$", lprior = "Prior dyadic MIDs (log)", rival_tm1 = "Strategic rivalry")
ROWS <- rbind(
  R1("Coalition minus solo (H1a, H1b)", c("Stronger target ($\\Delta M=-1$)", "Less central target ($\\Delta R=+1$)", "More central target ($\\Delta R=-1$)",
     "Stronger and less central (diagonal)", "Stronger $\\times$ less central ($-\\Delta M \\times \\Delta R$)"), c("C:M-1", "C:R+1", "C:R-1", "C:diag", "C:int"), c(1, 1, -1, 1, 1)),
  R1("Attack surface, solo", SURF, paste0(names(SURF), "_bil")), R1("Attack surface, coalition", SURF, paste0(names(SURF), "_coal")),
  R1("Initiator traits, solo", INIT, paste0(names(INIT), "_bil")), R1("Initiator traits, coalition", INIT, paste0(names(INIT), "_coal")),
  R1("Dyadic controls", DYAD, names(DYAD)))
s2rows <- function(al) { own <- if (al == "B") "B" else "A"; opp <- if (al == "B") "A" else "B"; s <- if (al == "B") "sB_" else "sA_"
  nm <- c(A = "join the attacker", B = "join the target", O = "co-originate")[[al]]
  r <- function(block, label, key, pred = 0) as.data.table(list(stage = paste0("Stage 2: ", nm, " (vs. stay out)"), block = block, label = unname(label), key = paste0(al, ":", key), pred = pred))
  ctl <- c(land_side = "Land border, side fought", lcap = "Log capability, side fought", dem_side = "Democracy, side fought", dem_x = "Joint democracy, side fought",
           defoff_side = "Defense/offense pact, side fought", major_side = "Major power, side fought", major_x = "Joint major power, side fought",
           mid_tm1_side = "MID at $t-1$, side fought", prior_side = "Prior MIDs, side fought")
  rbind(r("Attack surface, joiner minus side fought (H2a, H2b)", SURF, paste0(s, names(SURF)), c(1, 0, 1, 0, 1)),
        r("Ties (H2c)", c("Ties to own side", "Ties to opposing side"), c(paste0("mean_tie_", own), paste0("mean_tie_", opp)), c(1, -1)),
        r("Target trait", c("Target attractiveness ($\\theta$)", "No stage-1 estimate for target"), c("bbar", "bbar_none")),
        r("Side and dispute controls", c(ctl, "Alliance with own side", "Capability share, own side", "Log size, attacker side", "Log size, target side",
                                        "Likely joiner", "Month 0", "Months 1--3", "Months 4--12"),
          c(paste0(names(ctl), "_", opp), paste0("ally_side_", own), paste0("share_", own, "_m"), "log_n_A", "log_n_B", "likely", "dur0", "dur1_3", "dur4_12"))) }
ROWS <- rbind(ROWS, s2rows("A"), s2rows("B"), s2rows("O")); stopifnot(!anyDuplicated(ROWS$key))

## ---- 3. cells -------------------------------------------------------------------------------------------------------------------
mark <- function(p) fifelse(p < .001, "^{***}", fifelse(p < .01, "^{**}", fifelse(p < .05, "^{*}", fifelse(p < .1, "^{\\dagger}", ""))))
TAB <- copy(ROWS); is1 <- startsWith(TAB$stage, "Stage 1")
for (k in names(COLS)) {
  if (!have[[k]]) { TAB[, (k) := if (DRAFT) "\\textit{not yet run}" else NA_character_]; next }
  x <- L[[k]]; stopifnot(!anyDuplicated(x$key))
  m <- x[match(ROWS$key, x$key)]; m[, pred := ROWS$pred]
  m[, p := fifelse(pred == 0, 2 * pmin(p_pos, 1 - p_pos), fifelse(pred > 0, 1 - p_pos, p_pos))]
  cell <- ifelse(is.na(m$est), "", sprintf("$%.2f%s$ \\scriptsize{(%.2f)}", m$est, mark(m$p), m$se))
  if (k == "c1") cell[!is1] <- ""; if (k == "c2") cell[is1] <- ""
  TAB[, (k) := cell]; TAB[, paste0(k, c("_est", "_se", "_p")) := .(m$est, m$se, m$p)]
  extra <- setdiff(x$key, ROWS$key); if (length(extra)) message(sprintf("%s: %d estimated terms not in the table: %s", COLS[[k]], length(extra), paste(extra, collapse = ", ")))
  app <- if (k == "c1") is1 else if (k == "c2") !is1 else rep(TRUE, nrow(TAB))
  bad <- TAB[app & pred != 0 & get(k) == "", key]; if (length(bad)) message(sprintf("WARNING %s: hypothesis rows without an estimate: %s", COLS[[k]], paste(bad, collapse = ", "))) }
fwrite(TAB[, c("stage", "block", "label", "key", "pred", grep("_(est|se|p)$", names(TAB), value = TRUE)), with = FALSE], file.path(OUT, "tab_main5.csv"))

## ---- 4. N rows -----------------------------------------------------------------------------------------------------------------
nrow_tex <- character(0)
if (have[["c1"]]) { lg <- readLines(file.path(DIRS$c1, "s1_stayout.log"), warn = FALSE); m <- regmatches(lg, regexpr("[0-9]+ decisions \\([0-9]+ coalition", lg))
  stopifnot(length(m) >= 1L); v <- as.integer(regmatches(m[1], gregexpr("[0-9]+", m[1]))[[1]])
  nrow_tex <- sprintf("Attack decisions (coalition) & %d (%d) & & & & \\\\", v[1], v[2]) }
if (have[["c2"]]) { n2 <- fread(file.path(DIRS$c2, "s2_alone_n.csv"))
  nrow_tex <- c(nrow_tex, sprintf("Disputes / joins A, B, O (stage 2) & & %d / %d, %d, %d & & & \\\\", n2[quantity == "disputes", value], n2[quantity == "joined_A", value], n2[quantity == "joined_B", value], n2[quantity == "joined_O", value])) }

## ---- 5. LaTeX, in the style of the PI's Rwanda women-in-violence paper (Table 2 there): caption above, column groups with spanner
## rules, bold underlined panel headers, each estimate with its SE on the line below, N at the bottom, significance footnote.
##  tab_main5.tex     Table 1, the headline model (--headline, default c5 = AME), panel H1 (solo | coalition | coalition - solo) and
##                    panel H2 (join attacker | join target | co-originate). Every H1 and H2 coefficient, nulls included.
##  tab_robust5.tex   Table 2, the hypothesis quantities across the five models, panels H1 and H2.
##  tab_app5_*.tex    appendix, every coefficient of every model (stage 1; stage 2 attacker and target; stage 2 co-originate).
HEAD <- opt("headline", "c5"); stopifnot(HEAD %in% names(COLS))
gen <- sprintf("%% Generated by paper/main5_table.R on %s -- do not edit by hand.", format(Sys.time(), "%Y-%m-%d %H:%M"))
getc <- function(k, key) { if (!have[[k]]) return(c(if (DRAFT) "--" else "", ""))
  i <- match(key, TAB$key); if (is.na(i)) return(c("", "")); e <- TAB[[paste0(k, "_est")]][i]
  if (is.na(e)) return(c("", "")); c(sprintf("$%.2f%s$", e, mark(TAB[[paste0(k, "_p")]][i])), sprintf("(%.2f)", TAB[[paste0(k, "_se")]][i])) }
row2 <- function(label, cells) c(sprintf("%s & %s \\\\", label, paste(vapply(cells, `[`, "", 1), collapse = " & ")),
                                 sprintf(" & %s \\\\", paste(vapply(cells, `[`, "", 2), collapse = " & ")))
blank <- c("", "")
panel <- function(title, nc) sprintf("\\multicolumn{%d}{@{}l}{\\underline{\\textbf{%s}}}\\\\", nc, title)
subp <- function(title, nc) sprintf("\\multicolumn{%d}{@{}l}{\\textit{%s}}\\\\", nc, title)
FOOT <- paste0("$^{\\dagger}p<0.1$; $^{*}p<0.05$; $^{**}p<0.01$; $^{***}p<0.001$, one-sided in the predicted direction for rows tied to a hypothesis ",
  "and two-sided otherwise. Standard errors in parentheses (bootstrap SD in column 3, posterior SD in columns 4 and 5). ",
  "Stronger $\\times$ less central is $-$($\\beta_{\\Delta M \\times \\Delta R}$, coalition minus solo). At the diagonal $\\Delta M \\times \\Delta R = -1$, ",
  "so a positive value means the combination is worth more than its parts. Gaps are attacker minus target, and in stage 2 the joiner minus the side it would fight.")
SPEC_NOTE <- "Settled specification (lead-initiator frame, co-starters weighted $1/n$, one-month originator window, fatal MIDs, book relational measure, strategic rivalry)."
wrap <- function(cap, lab, colspec, header, body, bottom, file) writeLines(c(gen, "\\begin{table}[p]\\centering", sprintf("\\caption{%s}", cap), sprintf("\\label{%s}", lab),
  "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}", sprintf("\\begin{tabular}{@{}%s@{}}", colspec), "\\toprule", if (length(header)) c(header, "\\midrule"), body,
  "\\midrule", bottom, "\\bottomrule", "\\end{tabular}", "\\par\\smallskip", sprintf("\\begin{minipage}{\\linewidth}\\scriptsize %s\\end{minipage}", FOOT), "\\end{table}"), file.path(OUT, file))
n1 <- if (have[["c1"]]) { lg <- readLines(file.path(DIRS$c1, "s1_stayout.log"), warn = FALSE); m <- regmatches(lg, regexpr("[0-9]+ decisions \\([0-9]+ coalition", lg))
  as.integer(regmatches(m[1], gregexpr("[0-9]+", m[1]))[[1]]) } else c(NA, NA)
n2 <- if (have[["c2"]]) { x <- fread(file.path(DIRS$c2, "s2_alone_n.csv")); setNames(x$value, x$quantity) } else NULL
SURF_L <- c(dM = "$\\Delta M$", dM2 = "$\\Delta M^2$", dR = "$\\Delta R$", dR2 = "$\\Delta R^2$", dMR = "$\\Delta M \\times \\Delta R$")
CON <- c(`C:M-1` = "Stronger target ($\\Delta M=-1$)", `C:R+1` = "Less central target ($\\Delta R=+1$)", `C:R-1` = "More central target ($\\Delta R=-1$)",
         `C:diag` = "Stronger and less central (diagonal)", `C:int` = "Stronger $\\times$ less central ($-\\Delta M \\times \\Delta R$)")
JK <- list(A = c(s = "A:sA_", own = "A:mean_tie_A", opp = "A:mean_tie_B"), B = c(s = "B:sB_", own = "B:mean_tie_B", opp = "B:mean_tie_A"), O = c(s = "O:sA_", own = "O:mean_tie_A", opp = "O:mean_tie_B"))
JN <- c(A = "Join the attacker", B = "Join the target", O = "Co-originate")

## Table 1: headline model ---------------------------------------------------------------------------------------------------------
k <- HEAD
b1 <- c(panel("H1: attack choice, relative to staying out:", 4), " & Solo & Coalition & Coalition $-$ solo \\\\", "\\cmidrule(lr){2-4}", subp("Attack surface", 4))
for (v in names(SURF_L)) b1 <- c(b1, row2(SURF_L[[v]], list(getc(k, paste0(v, "_bil")), getc(k, paste0(v, "_coal")), blank)))
b1 <- c(b1, subp("Coalition minus solo at target types (H1a, H1b)", 4))
for (v in names(CON)) b1 <- c(b1, row2(CON[[v]], list(blank, blank, getc(k, v))))
b2 <- c("\\midrule", panel("H2: joining, relative to staying out:", 4), sprintf(" & %s \\\\", paste(JN, collapse = " & ")), "\\cmidrule(lr){2-4}", subp("Attack surface, joiner minus side fought (H2a, H2b)", 4))
for (v in names(SURF_L)) b2 <- c(b2, row2(SURF_L[[v]], lapply(names(JK), function(a) getc(k, paste0(JK[[a]][["s"]], v)))))
b2 <- c(b2, subp("Ties (H2c)", 4), row2("Ties to own side", lapply(names(JK), function(a) getc(k, JK[[a]][["own"]]))),
        row2("Ties to opposing side", lapply(names(JK), function(a) getc(k, JK[[a]][["opp"]]))))
bot1 <- sprintf("Attack decisions (coalition) & \\multicolumn{3}{c}{%s} \\\\", if (is.na(n1[1])) "" else sprintf("%d (%d)", n1[1], n1[2]))
if (!is.null(n2)) bot1 <- c(bot1, sprintf("Disputes / joins (attacker, target, co-originate) & \\multicolumn{3}{c}{%d / %d, %d, %d} \\\\", n2[["disputes"]], n2[["joined_A"]], n2[["joined_B"]], n2[["joined_O"]]))
wrap(sprintf("Targeting and joining, %s. %s Controls are included and reported in Appendix Tables~\\ref{tab:app5_s1}--\\ref{tab:app5_s2o}.", sub("^\\([0-9]\\) ", "", COLS[[k]]), SPEC_NOTE),
     "tab:main5", "lccc", NULL, c(b1, b2), bot1, "tab_main5.tex")

## Table 2: hypothesis quantities across the five models ----------------------------------------------------------------------------
KS <- names(COLS)
h2 <- c(" & \\multicolumn{2}{c}{Separate stages} & \\multicolumn{3}{c}{Joint stages} \\\\", "\\cmidrule(lr){2-3}\\cmidrule(lr){4-6}",
        " & Stage 1 & Stage 2 & Bootstrap & Latent additive & Additive and \\\\", " & & & & effects & multiplicative effects \\\\", " & (1) & (2) & (3) & (4) & (5) \\\\")
r1 <- panel("H1: coalition initiators relative to solo initiators:", 6)
for (v in names(CON)) r1 <- c(r1, row2(CON[[v]], lapply(KS, getc, key = v)))
r2 <- c("\\midrule", panel("H2: joiners relative to staying out:", 6))
for (a in names(JK)) { r2 <- c(r2, subp(JN[[a]], 6),
  row2("$\\Delta M$ (H2a)", lapply(KS, getc, key = paste0(JK[[a]][["s"]], "dM"))), row2("$\\Delta R$ (H2a)", lapply(KS, getc, key = paste0(JK[[a]][["s"]], "dR"))),
  row2("$\\Delta M \\times \\Delta R$ (H2b)", lapply(KS, getc, key = paste0(JK[[a]][["s"]], "dMR"))),
  row2("Ties to own side (H2c)", lapply(KS, getc, key = JK[[a]][["own"]])), row2("Ties to opposing side (H2c)", lapply(KS, getc, key = JK[[a]][["opp"]]))) }
bot2 <- sprintf("Attack decisions (coalition) & %s & & \\multicolumn{3}{c}{same} \\\\", if (is.na(n1[1])) "" else sprintf("%d (%d)", n1[1], n1[2]))
wrap(paste("The hypothesis quantities across five models.", SPEC_NOTE, "(1) Staying-out conditional logit, dispute-clustered SEs. (2) Monthly joining model without the target trait, two-way clustered SEs. (3) Two-stage model (stage 1 between targets, target fixed effects give $\\theta$ for stage 2) with a dispute Bayesian bootstrap. (4) and (5) Bayesian joint models."),
     "tab:robust5", "lccccc", h2, c(r1, r2), bot2, "tab_robust5.tex")

## Appendix: every coefficient, five models, stage and block panels -------------------------------------------------------------------
app <- function(T, cap, lab, file, bottom) { body <- character(0); st0 <- ""; bl0 <- ""
  for (i in seq_len(nrow(T))) { r <- T[i]; cells <- lapply(KS, getc, key = r$key)
    if (all(vapply(cells, function(z) z[1] %in% c("", "--"), TRUE))) next
    if (r$stage != st0) { body <- c(body, if (st0 != "") "\\midrule", panel(paste0(r$stage, ":"), 6)); st0 <- r$stage; bl0 <- "" }
    if (r$block != bl0) { body <- c(body, subp(r$block, 6)); bl0 <- r$block }
    body <- c(body, row2(r$label, cells)) }
  wrap(paste(cap, SPEC_NOTE), lab, "lccccc", h2, body, bottom, file) }
app(TAB[is1], "Stage 1, all coefficients (appendix to Table~\\ref{tab:main5}).", "tab:app5_s1", "tab_app5_s1.tex", bot2)
app(TAB[grepl("attacker|join the target", stage)], "Stage 2, joining the attacker or the target, all coefficients (appendix to Table~\\ref{tab:main5}).", "tab:app5_s2", "tab_app5_s2.tex", bot2)
app(TAB[grepl("co-originate", stage)], "Stage 2, co-originating, all coefficients (appendix to Table~\\ref{tab:main5}).", "tab:app5_s2o", "tab_app5_s2o.tex", bot2)
cat(sprintf("MAIN5_TABLE_DONE %s (%d rows; columns run: %s)\n", OUT, nrow(TAB), paste(names(COLS)[have], collapse = " ")))
