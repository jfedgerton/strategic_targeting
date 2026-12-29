## bayes/export_rung0.R -- real-data inputs for Bayes rung 0 (bayes/rung0.stan), plan doc "Bayes plan", Dec 25 2026.
## Writes nothing into R/ or roar/ and changes no pipeline code (the running multiverse fingerprints R/, R/lib/, roar/).
## Stage 1 = the MAIN staying-out model: R/s1_stayout.R itself is called (co-starter weights 1/n, config/settled.R; --export writes the
##   sampled design with the McFadden correction and the matching frequentist fit b_sampled, the exact rung-0 comparator).
## Stage 2 = the MAIN monthly stage 2, one-way: the same steps as R/s2_monthly_main.R sections 1-3 for the point fit (inputs, tie rule "each",
##   rivalry on, raw gaps, s2_monthly_design, stage-1 between-target FE -> theta -> bbar), then s2_monthly_fit (two-way clustered SEs).
##   The Stan design uses fit_mnl's own kept columns and its centring / scaling, so Stan's coefficients are on fit_mnl's scaled parameter
##   (par_scaled) and compare one to one. Stay-out rows are subsampled at --rate2 (seed --seed) with offset log(1 / rate2) on every join utility.
## Usage (repo root): Rscript bayes/export_rung0.R --build=DIR --dump=<lead1n dump> --exclude_dump=<onset dump> --positions=FILE --spec=ID
##        --edges_dir=DIR --dyads=<DY.rds> --out=DIR [--rate2=0.05] [--seed=123] [--export_k=20]
suppressPackageStartupMessages({ library(data.table); library(survival) })
RD <- normalizePath("R"); stopifnot(dir.exists(RD), file.exists("bayes/rung0.stan"))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R", "s2_pairwise.R")) source(file.path(RD, "lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
known <- c("build", "dump", "exclude_dump", "positions", "spec", "edges_dir", "dyads", "out", "rate2", "seed", "export_k")
fl <- sub("^--([A-Za-z0-9_]+)=.*$", "\\1", args); if (any(!fl %in% known) || anyDuplicated(fl)) stop("unknown or duplicated option: ", paste(fl, collapse = " "))
BUILD <- opt("build"); DUMPF <- opt("dump"); EXF <- opt("exclude_dump"); POSF <- opt("positions"); SPEC <- opt("spec"); EDIR <- opt("edges_dir")
DYF <- opt("dyads"); OUT <- opt("out"); RATE2 <- as.numeric(opt("rate2", "0.05")); SEED <- as.integer(opt("seed", "123")); EXK <- as.integer(opt("export_k", "20"))
stopifnot(!is.null(BUILD), file.exists(DUMPF), file.exists(EXF), file.exists(POSF), !is.null(SPEC), dir.exists(EDIR), file.exists(DYF), !is.null(OUT), RATE2 > 0, RATE2 <= 1)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
say <- function(...) { s <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)); cat(s, "\n"); cat(s, "\n", file = file.path(OUT, "export_rung0.log"), append = TRUE) }
source("config/settled.R")   # settled main-spec decisions (PI); stop on any mismatch
stopifnot(identical(SPEC, SETTLED$spec))
say("R %s | data.table %s | survival %s | spec %s", getRversion(), packageVersion("data.table"), packageVersion("survival"), SPEC)

## ---- stage 1: the main staying-out fit with --export (co-starter weights 1/n, rivalry on, raw gaps, all controls) -----------------------------------
S1OUT <- file.path(OUT, "s1"); S1EXP <- file.path(OUT, "s1_export.rds")
rc <- system2("Rscript", shQuote(c("R/s1_stayout.R", paste0("--dump=", DUMPF), paste0("--positions=", POSF), paste0("--spec=", SPEC), paste0("--build=", BUILD),
                           paste0("--dyads=", DYF), paste0("--exclude_dump=", EXF), paste0("--out=", S1OUT), paste0("--costart_weight=", SETTLED$costart_weight), "--B=0",
                           paste0("--seed=", SEED), paste0("--export=", S1EXP), paste0("--export_k=", EXK))))   # shQuote: system2 goes through the shell, and the spec holds "|"
if (rc != 0L || !file.exists(S1EXP)) stop("R/s1_stayout.R failed (exit ", rc, "); see ", file.path(S1OUT, "s1_stayout.log"))
E1 <- readRDS(S1EXP); X1 <- as.data.table(E1$X)
stopifnot(identical(E1$opts$costart_weight, SETTLED$costart_weight), X1[, sum(chosen), by = sid][, all(V1 == 1L)], X1[, uniqueN(wt), by = sid][, all(V1 == 1L)])
check_main_weights(X1[chosen == 1L & alt > 0L, wt], X1[chosen == 1L & alt > 0L, clus], "bayes/export_rung0.R stage-1 export")
say("stage-1 war-decision weights: %s", paste(names(table(round(X1[chosen == 1L & alt > 0L, wt], 3))), table(round(X1[chosen == 1L & alt > 0L, wt], 3)), sep = " x", collapse = ", "))
setorder(X1, sid, alt, c2); X1[, r := .I]
COLS1 <- c(E1$SURF, E1$ZC, E1$INIT); stopifnot(all(COLS1 %in% names(X1)), all(COLS1 %in% names(E1$b_sampled)), !anyNA(X1[, ..COLS1]))
G1 <- X1[, .(g_start = min(r), g_end = max(r), g_ch = r[chosen == 1L], w1 = wt[1]), by = sid]
stopifnot(all(G1$g_end - G1$g_start + 1L == X1[, .N, by = sid]$N))
sI <- rbind(match(paste0(c("dM", "dM2", "dR", "dR2", "dMR"), "_bil"), COLS1), match(paste0(c("dM", "dM2", "dR", "dR2", "dMR"), "_coal"), COLS1))
stopifnot(!anyNA(sI))
say("stage 1: %d rows, %d strata (%d war decisions), %d columns; b_sampled coal-bil dMR %.3f", nrow(X1), nrow(G1), X1[chosen == 1L & alt > 0L, .N], length(COLS1),
    E1$b_sampled["dMR_coal"] - E1$b_sampled["dMR_bil"])

## ---- stage 2: as R/s2_monthly_main.R sections 1-3 (point fit, one-way) -----------------------------------------------------------------
B <- s2_base(BUILD); W_REF <- B$window; dump <- readRDS(DUMPF); ROLES <- dump$roles
stopifnot(identical(ROLES, c("bil", "coal")), dump$variant == "lead1n")
pz <- readRDS(POSF); key <- as.data.table(pz$key); stopifnot(SPEC %in% colnames(pz$R)); R <- pz$R[, SPEC]
mp <- B$meta; SAME_M <- !is.null(mp$poscol) && identical(mp$poscol, SPEC)
E <- s2_spec_edges("core", SPEC, EDIR); X <- s2_prepare(B, key, R, E); D <- s1_prepare(dump, key, R)
D <- add_rival_tm1(D); dump$Z_cols <- c(dump$Z_cols, "rival_tm1")
D <- s1_tie_rule(D, "each", key, R, as.data.table(B$SI$PV)[, .(ccode, year, M)], ROLES, 123L)
ref_order <- names(sort(table(D[chosen == 1L, c2]), decreasing = TRUE))
MD <- s2_monthly_design(B, X, E, same_measure = SAME_M)
REP <- { n <- table(D[chosen == 1L, c2]); names(n)[n >= 2] }
s1 <- s1_fit_fe(D, dump, ref_order); bb <- coef(s1$m); be <- bb[grepl("^tfe", names(bb))]; names(be) <- sub("^tfe", "", names(be))
refb <- setdiff(intersect(ref_order, as.character(unique(D[chosen == 1L, c2]))), names(be))[1]; be <- c(setNames(0, refb), be)
th <- be[names(be) %in% REP & is.finite(be)]; th <- pmin(pmax(th - mean(th), -5), 5)
F2 <- s2_monthly_fit(MD, B$TS, th, vc = TRUE, label = "rung0_reference")
say("stage 2 reference: %d rows, %d disputes, joins A %d B %d O %d; window %d", F2$n, F2$n_disp, F2$n_A, F2$n_B, F2$n_O, W_REF)
## the same rows, design (after fit_mnl's drops), centring and scaling as the reference fit
M <- merge(MD$M, bbar_table(B$TS, th), by = "dispnum"); stopifnot(nrow(M) == F2$n)
alts <- names(F2$design); stopifnot(identical(alts, c("A", "B", "O")))
AV <- mnl_avail_monthly(M, alts)
yy <- c(out = 0L, A = 1L, B = 2L, orig = 3L)[M$y]; stopifnot(!anyNA(yy), all(AV[cbind(which(yy > 0), yy[yy > 0])]))
set.seed(SEED); keep <- yy > 0L | runif(nrow(M)) < RATE2
Zs <- function(al) { vs <- F2$design[[al]]; Z <- sweep(sweep(as.matrix(M[keep, ..vs]), 2, F2$center[vs]), 2, F2$scale[vs], "/"); dimnames(Z) <- list(NULL, vs); Z }
ZA <- Zs("A"); ZB <- Zs("B"); ZO <- Zs("O")
sidx <- function(al) { i <- match(paste0(SURF_TERMS[[al]], c("dM", "dM2", "dR", "dR2", "dMR")), F2$design[[al]]); stopifnot(!anyNA(i)); i }
## comparator on the same (scaled) parameterization: par_scaled, its names, and SEs scaled the same way (V is on the original scale)
nm <- names(F2$b); se2 <- sqrt(diag(F2$V)); ref2 <- data.table(term = nm, b_scaled = F2$par_scaled, se_scaled = unname(se2 * F2$pscale), b = unname(F2$b), se = unname(se2))
say("stage 2 Stan rows: %d of %d kept (stay-out rate %.3f, offset %.3f); columns A %d B %d O %d", sum(keep), nrow(M), RATE2, log(1 / RATE2), ncol(ZA), ncol(ZB), ncol(ZO))

sd_ <- list(N1 = nrow(X1), K1 = length(COLS1), X1 = unname(as.matrix(X1[, ..COLS1])), off1 = X1$samp_off, G1 = nrow(G1),
            g_start = G1$g_start, g_end = G1$g_end, g_ch = G1$g_ch, w1 = G1$w1, sI = sI,
            N2 = sum(keep), KA = ncol(ZA), KB = ncol(ZB), KO = ncol(ZO), ZA = unname(ZA), ZB = unname(ZB), ZO = unname(ZO),
            avA = as.integer(AV[keep, "A"]), avB = as.integer(AV[keep, "B"]), avO = as.integer(AV[keep, "O"]), y2 = unname(yy[keep]),
            w2 = rep(1, sum(keep)), off2 = log(1 / RATE2), sA = sidx("A"), sB = sidx("B"), sO = sidx("O"),
            prior_sd = 2.5, prior_sd_int = 10, is_const1 = as.integer(grepl("^k_", COLS1)), use_s1 = 1L, use_s2 = 1L)
stopifnot(!anyNA(sd_$X1), !anyNA(sd_$ZA), !anyNA(sd_$ZB), !anyNA(sd_$ZO), all(is.finite(sd_$off1)))
## identifiers for rung 2a (Dec 27; bayes/fit_rung2a.R builds the state and dispute indices from these): the stage-1 decider (c1) and whether
## the row is an attack row; the stage-2 candidate (ccode) and dispute (dispnum) of every kept row. Rung 0 ignores them.
stopifnot(all(c("c1", "alt") %in% names(X1)), all(c("ccode", "dispnum") %in% names(M)), !anyNA(X1$c1), !anyNA(M$ccode[keep]), !anyNA(M$dispnum[keep]))
ids <- list(s1_c1 = X1$c1, s1_att = as.integer(X1$alt > 0L), s1_c2 = X1$c2, s1_yr = X1$yr, s2_ccode = M$ccode[keep], s2_disp = M$dispnum[keep])   # s1_c2 / s1_yr: target and year (rung 2b target effect; c2 = 0 on the stay-out row)
saveRDS(list(sd = sd_, cols1 = COLS1, ref1 = E1$b_sampled[COLS1], cols2 = F2$design, ref2 = ref2, spec = SPEC, build = BUILD, dump = basename(DUMPF),
             rate2 = RATE2, seed = SEED, export_k = EXK, n2_full = nrow(M), stage1_opts = E1$opts, ids = ids,
             f2_b = F2$b, f2_V = F2$V, f2_center = F2$center, f2_scale = F2$scale), file.path(OUT, "rung0_standata.rds"))   # f2_b / f2_V (Dec 27): full stage-2 fit, original scale, for the tournament fingerprints
say("RUNG0_EXPORT_DONE -> %s", file.path(OUT, "rung0_standata.rds"))
