## Joint stage 1-2 model, step 1: build the data (main setup).
## Stage 1: one decision per dispute (earliest COW originator lead event), coalition = partner on side A within 1 month of onset.
## Stage 2: monthly design as in rebuild_main.R (live sides, mean ties, side sizes, combined share), theta (bbar) removed.
## Output: .cache/joint/jd.rds (list: s1, s2, TS, states, cols)
source("/root/claude-science-work/claude-042486f3/scripts/s2_setup.R")
set.seed(123)
OUTJ <- "/root/claude-science-work/claude-042486f3/.cache/joint"; dir.create(OUTJ, showWarnings = FALSE, recursive = TRUE)
CL  <- as.data.table(readRDS(file.path(BUILD, "s2_classification_w0_6.rds")))[W == W_REF]
ROS <- as.data.table(readRDS(file.path(BUILD, "s2_rosters_carry.rds")))
DT  <- as.data.table(readRDS(file.path(BUILD, "s2_disputes.rds")))
MON <- as.data.table(readRDS(file.path(BUILD, "s2_monthly_w1.rds")))
PV  <- as.data.table(B$SI$PV)[, .(ccode, year, cs = exp(M))]
D0  <- as.data.table(dump$D)

## ---- stage 1: one lead decision per dispute, onset <= 1 month coalition flag
ch <- D0[chosen == 1L, .(ev_id, disp, c1, c2, yr, type, orig_joiner)]
sideA <- unique(CL[side_rel == "A", .(disp = dispnum, ccode, m_entry)]); stopifnot(!anyNA(sideA$m_entry))
fl <- ch[orig_joiner == FALSE][order(ev_id)][, .SD[1], by = disp]; stopifnot(!anyDuplicated(fl$disp))
n1 <- sideA[m_entry <= 1, .(n = uniqueN(ccode)), by = disp]
fl[, type_on := as.integer(n1$n[match(disp, n1$disp)] > 1L)][is.na(type_on), type_on := 0L]
stopifnot(identical(fl$type_on, as.integer(fl$type)))        # onset <= 1 == realized flag (onset sweep, 508/508)
DD <- copy(D0[ev_id %in% fl$ev_id])   # pipeline unit weights kept (14 of 508 decisions < 1), as in the onset sweep
stopifnot(DD[, uniqueN(w), by = ev_id][, all(V1 == 1L)], all(DD$w > 0 & DD$w <= 1))
d6 <- dump; d6$D <- DD
owd <- setwd(RD); Dx <- s1_prepare(d6, key, R); setwd(owd)
X1c <- c(s1_terms(d6), d6$Z_cols)
setorder(Dx, ev_id, c2)
stopifnot(Dx[, sum(chosen), by = ev_id][, all(V1 == 1L)], uniqueN(Dx$ev_id) == 508L, !anyNA(Dx[, ..X1c]))
cat("stage 1:", nrow(Dx), "rows,", uniqueN(Dx$ev_id), "decisions,", Dx[chosen == 1 & type == 1, .N], "coalition; K1 =", length(X1c), "\n")
## reference fit (no RE): must match the onset sweep row (coal-bil MR 1.91)
mref <- s1_fit_nofe(Dx, d6); b <- coef(mref); k <- names(b) %in% s1_terms(d6)
cref <- s1_diff_contrasts(b[k], s1_vc3w(mref, Dx)[k, k], d6$roles); print(cref)

## ---- stage 2: monthly design without theta
RM <- merge(ROS[, .(dispnum, m, ccode, side_rel)], DT[, .(dispnum, onset_lo)], by = "dispnum"); RM[, year := s2_mk_year(onset_lo + m) - 1L]
RM <- merge(RM, PV, by = c("ccode", "year"), all.x = TRUE)
SA <- dcast(RM[, .(n = .N, S = sum(cs, na.rm = TRUE)), by = .(dispnum, m, side_rel)], dispnum + m ~ side_rel, value.var = c("n", "S"), fill = 0)
drop_v <- c("tie_sum_A", "tie_sum_B", "share_A", "share_B", "n_side_A", "n_side_B")
onset_vars <- setdiff(unique(unlist(S2_REF_DESIGN)), drop_v)
M <- merge(MON[tie_nocov == 0, .(dispnum, ccode, m, y = y_m, avail_A, avail_B, avail_orig, onset_lo, tie_sum_A, tie_sum_B)],
           X[, c("dispnum", "ccode", onset_vars), with = FALSE], by = c("dispnum", "ccode"))
M <- merge(M, SA, by = c("dispnum", "m"))
chk <- merge(M[, .(dispnum, m, ccode)], ROS[, .(dispnum, m, ccode, on = 1L)], by = c("dispnum", "m", "ccode"), all.x = TRUE); stopifnot(all(is.na(chk$on)))
M <- M[S_A > 0 & S_B > 0]
M[, `:=`(share_A_m = S_A / (S_A + S_B), share_B_m = S_B / (S_A + S_B), mean_tie_A = tie_sum_A / n_A, mean_tie_B = tie_sum_B / n_B, log_n_A = log(n_A), log_n_B = log(n_B),
         dur0 = as.numeric(m == 0), dur1_3 = as.numeric(m >= 1 & m <= 3), dur4_12 = as.numeric(m >= 4 & m <= 12))]
base <- function(o) setdiff(S2_REF_DESIGN[[o]], drop_v)
dsn <- list(A = c(base("A"), "mean_tie_A", "mean_tie_B", "share_A_m", "log_n_A", "log_n_B", "dur1_3", "dur4_12"),
            B = c(base("B"), "mean_tie_B", "mean_tie_A", "share_B_m", "log_n_A", "log_n_B", "dur0", "dur1_3", "dur4_12"),
            O = c(base("O"), "mean_tie_A", "mean_tie_B", "share_A_m", "log_n_A", "log_n_B", "dur0"))
stopifnot(!anyNA(M[, unique(unlist(dsn)), with = FALSE]), all(M$y %in% c("out", "A", "B", "orig")))
stopifnot(all(M[y == "A", avail_A == 1]), all(M[y == "B", avail_B == 1]), all(M[y == "orig", avail_orig == 1]))
cat("stage 2:", nrow(M), "rows; outcomes", paste(names(table(M$y)), table(M$y), collapse = " "), "; disputes", uniqueN(M$dispnum), "\n")

## ---- target side at onset (as bbar) and the shared state index
TS <- unique(as.data.table(B$TS)[, .(dispnum, ccode)])
stopifnot(all(unique(M$dispnum) %in% TS$dispnum))

## ---- audit fixes (Dec 21, AUDIT_joint_model.md)
## J-07: originator entry only for likely-tier candidates, as the pipeline's mnl_avail (s2_fit.R:9)
cat("J-07: O events with likely != 1:", M[y == "orig" & likely != 1, .N], "| O-available rows with likely != 1:", M[avail_orig == 1 & likely != 1, .N], "\n")
stopifnot(M[y == "orig" & likely != 1, .N] == 0L)
M[likely != 1, avail_orig := 0L]
## J-06: stage 2 restricted to disputes with a stage-1 decision; the lead's chosen target must be on the target side at onset
chs <- Dx[chosen == 1L, .(disp, c2)]
cat("J-06: stage-2 disputes", uniqueN(M$dispnum), "| without a stage-1 decision", length(setdiff(unique(M$dispnum), chs$disp)),
    "| stage-1 disputes without stage-2 rows", length(setdiff(chs$disp, unique(M$dispnum))), "\n")
miss_ts <- chs[!TS, on = .(disp = dispnum, c2 = ccode)]
cat("J-06: chosen target not on the onset target side:", nrow(miss_ts), "of", nrow(chs), "\n"); if (nrow(miss_ts)) print(head(miss_ts, 20))
stopifnot(nrow(miss_ts) == 0L)
cot <- merge(Dx[chosen == 0L, .(disp, c2)], TS, by.x = c("disp", "c2"), by.y = c("dispnum", "ccode"))
cat("J-06: onset co-targets scored as rejected stage-1 alternatives:", nrow(cot), "rows in", uniqueN(cot$disp), "disputes (reported, not changed)\n")
M <- M[dispnum %in% chs$disp]
cat("stage 2 after J-06/J-07:", nrow(M), "rows; outcomes", paste(names(table(M$y)), table(M$y), collapse = " "), "; disputes", uniqueN(M$dispnum), "\n")
states <- sort(unique(c(Dx$c2, TS$ccode)))
cat("states with a u:", length(states), "| ever chosen in stage 1:", uniqueN(Dx[chosen == 1, c2]), "| chosen >= 2:", sum(table(Dx[chosen == 1, c2]) >= 2), "\n")

saveRDS(list(s1 = Dx[, c("ev_id", "disp", "init", "c2", "chosen", "type", "w", X1c), with = FALSE], X1c = X1c, roles = d6$roles, cref = cref, bref = b,
             s2 = M[, unique(c("dispnum", "ccode", "m", "y", "avail_A", "avail_B", "avail_orig", "likely", unlist(dsn))), with = FALSE], dsn = dsn,
             TS = TS, states = states), file.path(OUTJ, "jd.rds"))
cat("saved", file.path(OUTJ, "jd.rds"), "\n")
