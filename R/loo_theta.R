## R/loo_theta.R -- leave-own-dispute-out check on theta (PI 2026-11-29; weekly audit S3). Point fits only.
## Concern: bbar for dispute d uses stage-1 target FE estimated from ALL events, including dispute d's own initiator and promoted-originator
## choices, which are also outcomes in stage 2 (y = orig). That can build a mechanical link into theta (theta_O most of all).
## Check: for each dispute d in the joint sample, refit the stage-1 target-FE model without d's events, rebuild the repeat-target set
## (chosen >= 2 times in the remaining events), centre and clip (+-5) as in joint_fe_cell(), and compute d's bbar from that fit.
## Then refit the joint stage 2 (main design + bbar) three ways:
##   full      : bbar from the full stage-1 fit (the main estimate)
##   full_same : bbar from the full fit, restricted to disputes that also have a leave-out bbar (same sample as loo)
##   loo       : leave-own-dispute-out bbar
## SEs are conditional on bbar (naive for a generated regressor); compare point estimates. Output: loo_theta.csv, loo_bbar.csv.
## Usage: Rscript R/loo_theta.R --build=DIR --dump=FILE --positions=FILE --spec=ID --edges_dir=DIR --out=DIR [--cores=8]
suppressPackageStartupMessages({ library(data.table); library(parallel); library(survival) })
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
BUILD <- opt("build"); DUMPF <- opt("dump"); POSF <- opt("positions"); SPEC <- opt("spec"); EDIR <- opt("edges_dir"); OUT <- opt("out")
CORES <- as.integer(opt("cores", "8")); NTEST <- as.integer(opt("n_test", "0"))   # --n_test=k: leave out only the first k disputes (sandbox timing test)
stopifnot(!is.null(BUILD), !is.null(DUMPF), !is.null(POSF), !is.null(SPEC), !is.null(EDIR), !is.null(OUT), CORES >= 1L)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); t0 <- Sys.time()
say <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

## ---- 1. inputs (as main_table.R / permutation.R) ----
B <- s2_base(BUILD); W_REF <- B$window; dump <- readRDS(DUMPF)
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
X <- s2_prepare(B, key, R, s2_spec_edges("core", SPEC, EDIR)); D <- s1_prepare(dump, key, R)
stopifnot("disp" %in% names(D), "dispnums" %in% names(D), "dispnum" %in% names(X), "dispnum" %in% names(B$TS))
## C-001: an event is dispute d's own if d is any of its source disputes (dispnums, ";"-separated; disp is only the primary one), as 09_influence.R drop_ev
loo_hits <- function(D, d) { if (!"dispnums" %in% names(D)) stop("stage-1 dump has no dispnums"); vapply(strsplit(D$dispnums, ";", fixed = TRUE), function(x) as.character(d) %in% x, TRUE) }

## ---- 2. b from a stage-1 FE fit on a set of events (the joint_fe_cell rules: repeat targets, centred, clipped) ----
b_from <- function(Dx) {
  ch <- Dx[chosen == 1L]; n <- sort(table(ch$c2), decreasing = TRUE); rep0 <- names(n)[n >= 2]
  s1 <- s1_fit_fe(Dx, dump, names(n)); b1 <- coef(s1$m)
  be <- b1[grepl("^tfe", names(b1))]; names(be) <- sub("^tfe", "", names(be)); be <- c(setNames(0, levels(s1$dd$tfe)[1]), be)
  b <- be[names(be) %in% rep0 & is.finite(be)]; pmin(pmax(b - mean(b), -5), 5) }
bbar_of <- function(b, d) { cc <- as.character(B$TS[dispnum == d, ccode]); v <- mean(b[cc], na.rm = TRUE); if (is.finite(v)) v else NA_real_ }

## ---- 3. full-sample bbar ----
b_full <- b_from(D)
BF <- B$TS[, .(b = b_full[as.character(ccode)]), by = .(dispnum)][, .(bbar = mean(b, na.rm = TRUE)), by = dispnum][is.finite(bbar)]
DISP <- sort(intersect(BF$dispnum, unique(X$dispnum)))
say("full fit: %d repeat targets with b; %d disputes in the joint sample", length(b_full), length(DISP))
stopifnot(length(DISP) > 50L)
DISP_LOO <- if (NTEST > 0L) head(DISP, NTEST) else DISP

## ---- 4. leave-own-dispute-out bbar (one stage-1 refit per dispute) ----
t1 <- Sys.time()
L <- mclapply(DISP_LOO, function(d) tryCatch({
  h <- loo_hits(D, d); Dd <- D[!h]; stopifnot(nrow(Dd) < nrow(D) || !any(h))
  data.table(dispnum = d, bbar_loo = bbar_of(b_from(Dd), d), n_ev_dropped = uniqueN(D[h, ev_id]), err = NA_character_)
}, error = function(e) data.table(dispnum = d, bbar_loo = NA_real_, n_ev_dropped = uniqueN(D[loo_hits(D, d), ev_id]), err = conditionMessage(e))),
mc.cores = CORES, mc.preschedule = FALSE)
say("leave-out refits took %.1f min", as.numeric(difftime(Sys.time(), t1, units = "mins")))
LB <- rbindlist(L); LB <- merge(LB, BF[, .(dispnum, bbar_full = bbar)], by = "dispnum", all.x = TRUE)
n_err <- sum(!is.na(LB$err)); n_na <- sum(is.na(LB$bbar_loo))
say("leave-out refits: %d disputes, %d refit errors, %d without a leave-out bbar (target no longer a repeat target)", nrow(LB), n_err, n_na)
if (n_err > 0.05 * nrow(LB)) stop(sprintf("too many leave-out refit errors (%d of %d); first: %s", n_err, nrow(LB), LB[!is.na(err)]$err[1]))
fwrite(LB, file.path(OUT, "loo_bbar.csv"))

## ---- 5. joint stage 2 three ways ----
DJ <- lapply(S2_REF_DESIGN, c, "bbar")
fit3 <- function(bt, lab) { Xj <- merge(X, bt, by = "dispnum"); f <- fit_mnl(Xj, DJ, lab); se <- sqrt(diag(f$V))
  q <- c("A:bbar", "B:bbar", "O:bbar", "B:tie_sum_A", "O:tie_sum_A")
  data.table(fit = lab, quantity = c("A:theta", "B:theta", "O:theta", "B:ties_to_attacker", "O:ties_to_attacker"),
             est = unname(f$b[q]), se_naive = unname(se[q]), n_disputes = uniqueN(Xj$dispnum), n_rows = nrow(Xj), n_O = sum(Xj$y == "orig")) }
keep <- LB[is.finite(bbar_loo), dispnum]
if (NTEST > 0L) { print(fit3(BF[dispnum %in% DISP], "full")); print(LB); say("LOO_THETA_TEST_DONE (stage 2 on the leave-out sample skipped in test mode)"); quit(save = "no") }
RES <- rbind(fit3(BF[dispnum %in% DISP], "full"),
             fit3(BF[dispnum %in% keep], "full_same"),
             fit3(LB[dispnum %in% keep, .(dispnum, bbar = bbar_loo)], "loo"))
fwrite(RES, file.path(OUT, "loo_theta.csv"))
print(dcast(RES, quantity ~ fit, value.var = "est")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
say("cor(bbar_full, bbar_loo) = %.2f on %d disputes", cor(LB$bbar_full, LB$bbar_loo, use = "complete.obs"), length(keep))
say("LOO_THETA_DONE %s (%.1f min)", OUT, as.numeric(difftime(Sys.time(), t0, units = "mins")))
