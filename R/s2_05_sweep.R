## R/s2_05_sweep.R -- the stage-2 parallel multiverse (PI 2026-11-22): the joint two-stage FE model (R/lib/s2_cell.R) for every relational
## measure in the given positions files, on one window x sample (one stage-2 build + its stage-1 init dump). Each measure uses its OWN
## positions (stage-1 dR, stage-2 surface gaps) and its OWN edges (stage-2 ties; option A, measure-specific ties).
## Point fits only (two-way clustered SEs); the bootstrapped sub-multiverse is R/s2_07_boot_cells.R (cells picked by R/s2_06_pick_boot_cells.R or R/grid_pick_boot_cells.R).
## Resumable: one CSV per (positions file x chunk); a chunk whose CSV exists is skipped. A failing cell is written as status ERROR, never dropped.
## Usage:
##   Rscript R/s2_05_sweep.R --build=DIR --dump=long_init_...rds --edges_dir=DIR --out=DIR --positions=f1.rds,f2.rds,...
##          [--validation=measure_validation.csv --set=all|plausible] [--chunk=50] [--cores=4] [--max_cells=0]
suppressPackageStartupMessages({ library(data.table); library(parallel) })
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); RD <- dirname(normalizePath(this_file))
for (f in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R", "s2_pairwise.R", "s2_positions.R", "grid.R")) source(file.path(RD, "lib", f))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
known <- c("build", "dump", "edges_dir", "out", "positions", "validation", "set", "chunk", "cores", "max_cells", "design", "s2alone", "specs", "tie", "tie_seed", "costart_weight", "drop_disp", "controls", "gaps", "rivalry")
fl <- sub("^--([a-z0-9_]+)=.*$", "\\1", args); if (any(!fl %in% known) || anyDuplicated(fl)) stop("unknown or duplicated option: ", paste(fl, collapse = " "))
BUILD <- opt("build"); DUMPF <- opt("dump"); EDIR <- opt("edges_dir"); OUT <- opt("out"); POSF <- strsplit(opt("positions", ""), ",")[[1]]
DESIGN <- opt("design", "ref"); stopifnot(DESIGN %in% c("ref", "C")); S2ALONE <- opt("s2alone", "0") == "1"; ONLYSPECS <- if (is.null(opt("specs"))) NULL else strsplit(opt("specs"), ";", fixed = TRUE)[[1]]   # named measures only (robustness frames)   # PI 2026-12-19: "C" = model C (pooled stage-1 dump + S2_DESIGN_C)
CSW <- opt("costart_weight", "1n"); DROPX <- if (is.null(opt("drop_disp"))) character(0) else strsplit(opt("drop_disp"), ",")[[1]]; CTRL <- opt("controls", "full")
RIV <- opt("rivalry", "1"); stopifnot(RIV %in% c("0", "1")); GAPS <- opt("gaps", "raw"); stopifnot(CSW %in% c("1n", "unit"), CTRL %in% c("full", "none"), GAPS %in% c("raw", "capped"))   # gaps (PI 2026-12-24): capped = 1st / 99th percentile cap (R/lib/s2_cell.R s1_cap_gaps / s2_cap_gaps)   # PI 2026-12-24 decision options (s1_options); controls = the stage-1 dyadic Z
TIE <- opt("tie", "each"); TIE_SEED <- as.integer(opt("tie_seed", "123")); stopifnot(TIE %in% TIE_RULES)   # PI 2026-12-23: co-starter tie rule (lead1n frame only)
VAL <- opt("validation"); SET <- opt("set", "all"); CHUNK <- as.integer(opt("chunk", "50")); CORES <- as.integer(opt("cores", "4")); MAXC <- as.integer(opt("max_cells", "0"))
stopifnot(!is.null(BUILD), !is.null(DUMPF), !is.null(EDIR), !is.null(OUT), length(POSF) > 0, all(file.exists(POSF)), SET %in% c("all", "plausible"), SET == "all" || !is.null(VAL))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOG <- file.path(OUT, "s2_sweep.log")
logf <- function(...) { s <- sprintf(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = LOG, append = TRUE) }

B <- s2_base(BUILD); W_REF <- B$window; dump <- readRDS(DUMPF)
## the stage-1 dump must be the init frame of the same window and sample as the stage-2 build
cm <- if (is.null(dump$coorig_months)) 0L else as.integer(dump$coorig_months)
smp <- c(stage1 = "fmid", gml = "fmid", mid = "mid")[[B$meta$fatal_def]]
## PI 2026-12-19 / G-031: model and lead-frame variants of the init frame (_lead1/_leadonly/_leadentry, PI 2026-12-21) (06_make_variants.R: _count, _dispwt, _dropcoalN, _pool) are allowed; model C needs the pooled frame
if (!grepl("^init(_dispwt|_dropcoal[0-9]+|_lead1|_lead1n|_leadonly|_leadentry|_leadseq)?(_count|_pool)?$", dump$types) || cm != W_REF || dump$sample != smp) stop(sprintf("dump (%s, window %d, %s) does not match the build (init[variant], window %d, %s)", dump$types, cm, dump$sample, W_REF, smp))
if ((DESIGN == "C") != grepl("_pool$", dump$types)) stop("--design=C requires the pooled (_pool) dump and the pooled dump requires --design=C")
if (TIE != "each" && !identical(dump$variant, "lead1n")) stop("--tie needs the lead1n frame (06_make_variants.R --variant=lead1n)")
PVT <- as.data.table(B$SI$PV)[, .(ccode, year, M)]
DROPD <- if (is.null(dump$dropped_disputes)) character(0) else as.character(dump$dropped_disputes)
DROPD <- union(DROPD, DROPX)   # --drop_disp leaves both stages
if (RIV == "1") dump$Z_cols <- c(dump$Z_cols, "rival_tm1")   # PI 2026-12-24: strategic rivalry in the main stage-1 controls (R/lib/s2_cell.R add_rival_tm1)
if (CTRL == "none") dump$Z_cols <- character(0)   # dropcoal: the same disputes leave stage 2
logf("stage-2 sweep %s | build %s (window %d, fatal_def %s) | dump %s (%s) | design %s | stage-2 alone %s | set %s | cores %d", format(Sys.time()), BUILD, W_REF, B$meta$fatal_def, basename(DUMPF), dump$types, DESIGN, S2ALONE, SET, CORES)
arm_of <- function(f) { b <- basename(f); if (grepl("^positions_igo_arm", b)) "igo" else if (grepl("^positions_core_", b)) "core" else if (grepl("^positions_dipl_", b)) "dipl" else stop("cannot tell arm of ", b) }
edge_file_of <- function(f) { b <- sub("\\.rds$", "", basename(f)); if (startsWith(b, "positions_core_G")) file.path(EDIR, "grid_layers.rds") else if (startsWith(b, "positions_core_BOOKc12_")) file.path(EDIR, "edges_book_c12.rds") else if (startsWith(b, "positions_core_BOOKraw_")) file.path(EDIR, "edges_book_raw.rds") else if (arm_of(f) == "igo") file.path(EDIR, "edges_igo_arm.rds") else file.path(EDIR, paste0(sub("^positions_", "edges_", b), ".rds")) }
FPF <- c(s2_code_files(RD), script = normalizePath(this_file), s2_build_files(BUILD, "build"), dump = DUMPF, setNames(POSF, paste0("pos:", basename(POSF))),
         setNames(vapply(POSF, edge_file_of, ""), paste0("edges:", basename(vapply(POSF, edge_file_of, "")))), if (!is.null(VAL)) c(validation = VAL))
s2_fingerprint_check(OUT, FPF[!duplicated(names(FPF))])
## GPT G-041: the format string has a slot for the decision options (it had four slots for five arguments)
## review F10: the model settings are part of an output folder's identity (not hashed files): a folder records them once and refuses others
mf <- file.path(OUT, "model_settings.txt"); ms <- sprintf("design=%s | stage2=monthly | s2alone=%s | specs=%s%s%s", DESIGN, S2ALONE, if (is.null(ONLYSPECS)) "all" else paste(ONLYSPECS, collapse = ";"),
              if (identical(dump$variant, "lead1n")) sprintf(" | tie=%s%s", TIE, if (TIE == "rand") paste0(" seed=", TIE_SEED) else "") else "",
              sprintf(" | costart_weight=%s | drop_disp=%s | controls=%s | gaps=%s | rivalry=%s", CSW, if (length(DROPX)) paste(DROPX, collapse = ",") else "none", CTRL, GAPS, RIV))
if (file.exists(mf)) { if (!identical(readLines(mf), ms)) stop(sprintf("%s was produced with other model settings (%s); use a new --out", OUT, readLines(mf))) } else writeLines(ms, mf)
if (!is.null(ONLYSPECS) && !any(vapply(POSF, function(f) any(ONLYSPECS %in% colnames(readRDS(f)$R)), TRUE))) stop("--specs matched no measure in the positions files")
PLAUS <- if (SET == "plausible") { v <- fread(VAL); v[plausible == TRUE, paste(basename(file), spec_id)] } else NULL

one_cell <- function(spec, R, key, arm) {
  t0 <- proc.time()[[3]]
  r <- tryCatch({
    E <- s2_spec_edges(arm, spec, EDIR); D0 <- s1_prepare(dump, key, R); if (identical(dump$variant, "lead1n")) D0 <- s1_tie_rule(D0, TIE, key, R, PVT, dump$roles, TIE_SEED)
    D0 <- s1_options(D0, CSW, DROPX); if (RIV == "1") D0 <- add_rival_tm1(D0); if (GAPS == "capped") D0 <- s1_cap_gaps(D0, dump$roles)
    D <- s1_add_tie(D0, E, dump$roles); X <- s2_prepare(B, key, R, E, with_c = DESIGN == "C"); ndr <- attr(X, "dropped")
    nd <- 0L; if (length(DROPD)) { nd <- X[as.character(dispnum) %in% DROPD, uniqueN(dispnum)]; X <- X[!as.character(dispnum) %in% DROPD] }
    nc <- 0L; if (DESIGN == "C") { nc <- X[!(is.finite(cO_dM) & is.finite(cO_dR)), uniqueN(dispnum)]; X <- X[is.finite(cO_dM) & is.finite(cO_dR)] }
    if (GAPS == "capped") X <- s2_cap_gaps(X)   # after the dispute drops: the percentiles are over the fitted stage-2 rows
    ## PI 2026-12-24: stage 2 is the main model's monthly MNL (R/lib/s2_cell.R s2_monthly_design), on the same disputes as X
    DS2 <- if (DESIGN == "C") S2_DESIGN_C else S2_REF_DESIGN
    MD <- s2_monthly_design(B, X, E, same_measure = identical(B$meta$poscol, spec), design = DS2)
    o <- joint_fe_cell(D, dump, X, B$TS, design = DS2, s2alone = S2ALONE, MD = MD)
    ## PI 2026-12-24: realized positions in every cell (R/lib/s2_positions.R): each role's chosen opponent relative to its options (rank) and in
    ## absolute terms; stages POS (per role) and POSP (per pair; ranks for coal-bil only). Unweighted; same code as R/paper_positions.R.
    PS1 <- pos_stage1(D, B$SI$sM, dump$roles); PS2 <- pos_stage2(MD$M, B$SI$sM, OD_POS)
    o <- rbind(o, pos_summary(rbind(PS1[, .(role, dM, dR, pM, pR, ratio)], PS2[, .(role, dM, dR, pM, pR, ratio)])), fill = TRUE)
    o[, `:=`(status = "OK", s2_rows_dropped = ndr, s2_disp_dropped_variant = nd, s2_disp_no_primary_gap = nc, msg = "")]
    o[, `:=`(tie = if (TIE == "rand") paste0("rand", TIE_SEED) else TIE, costart_weight = CSW, drop_disp = if (length(DROPX)) paste(DROPX, collapse = ",") else "none", controls = CTRL, gaps = GAPS, rivalry = RIV)]; o
  }, error = function(e) data.table(stage = NA_character_, alt = NA_character_, axis = NA_character_, gap = NA_real_, est = NA_real_, se = NA_real_,
                                    status = if (grepl("^position constant", conditionMessage(e))) "SKIPPED" else if (grepl("fit invalid|no convergence", conditionMessage(e))) "INVALID" else "ERROR",
                                    msg = conditionMessage(e)))   # SKIPPED and INVALID are final results (as in R/07); ERROR is retried once
  r[, `:=`(spec_id = spec, secs = round(proc.time()[[3]] - t0, 1))]; r
}

invisible(s2_monthly_inputs(B))   # the build's monthly files, read once before forking (PI 2026-12-24)
OD_POS <- pos_onset_dates()   # MID onset dates for the joiners' option sets, read once before forking
n_done <- 0L
for (pf in POSF) {
  arm <- arm_of(pf); pz <- readRDS(pf); key <- as.data.table(pz$key); specs <- colnames(pz$R)
  if (startsWith(basename(pf), "positions_core_G")) grid_check_provenance(pz, file.path(EDIR, "grid_layers.rds"))   # GPT P2-5
  if (!is.null(PLAUS)) specs <- specs[paste(basename(pf), specs) %in% PLAUS]
  if (!is.null(ONLYSPECS)) specs <- intersect(specs, ONLYSPECS)   # a positions file without a named measure is skipped; the whole call must match >= 1 (checked below)
  if (MAXC > 0) specs <- head(specs, MAXC)
  if (!length(specs)) { logf("%s: no measures selected", basename(pf)); next }
  ch <- split(specs, ceiling(seq_along(specs) / CHUNK)); tag <- sub("\\.rds$", "", basename(pf))
  logf("%s (%s arm): %d measures in %d chunks", basename(pf), arm, length(specs), length(ch))
  rm(list = ls(.edge_cache), envir = .edge_cache); invisible(s2_spec_edges(arm, specs[1], EDIR))   # one edge file per positions file: load once, before forking
  run_specs <- function(sp) { res <- mclapply(sp, function(s) one_cell(s, pz$R[, s], key, arm), mc.cores = CORES, mc.preschedule = FALSE)
    bad <- vapply(res, function(x) !is.data.table(x), TRUE)
    if (any(bad)) res[bad] <- lapply(which(bad), function(i) data.table(status = "ERROR", msg = paste("worker failed:", as.character(res[[i]])), spec_id = sp[i]))
    rbindlist(res, fill = TRUE) }
  for (ci in seq_along(ch)) {
    f <- file.path(OUT, sprintf("cells_%s_w%d_%s_c%03d.csv", tag, W_REF, smp, ci)); fs <- sub("\\.csv$", ".specs", f)
    if (file.exists(f)) { if (!file.exists(fs) || !identical(readLines(fs), ch[[ci]])) stop("chunk ", basename(f), " exists but holds a different spec list (changed set, --chunk or --max_cells); use a new --out")
      prev <- fread(f); er <- unique(prev[status == "ERROR", spec_id]); if (!length(er)) next
      ## one retry of ERROR cells (e.g. a worker killed for memory); SKIPPED cells (constant positions) are final
      logf("  chunk %d: retrying %d ERROR cells", ci, length(er)); rr <- run_specs(er)
      ## an error that repeats with the same message is deterministic: FAILED (final, reported), not retried forever (recheck P1)
      pm <- prev[status == "ERROR", .(pmsg = msg[1]), by = spec_id]; rr <- merge(rr, pm, by = "spec_id", all.x = TRUE)
      rr[status == "ERROR" & !is.na(pmsg) & msg == pmsg, status := "FAILED"]; rr[, pmsg := NULL]
      rr[, `:=`(positions_file = basename(pf), arm = arm, window = W_REF, sample = smp, fatal_def = B$meta$fatal_def)]
      res <- rbind(prev[!spec_id %in% er], rr, fill = TRUE); s2_write_atomic(res, f); next }
    t0 <- Sys.time()
    res <- run_specs(ch[[ci]])
    res[, `:=`(positions_file = basename(pf), arm = arm, window = W_REF, sample = smp, fatal_def = B$meta$fatal_def)]
    writeLines(ch[[ci]], paste0(fs, ".tmp")); if (!file.rename(paste0(fs, ".tmp"), fs)) stop("could not write ", fs); s2_write_atomic(res, f)
    n_err <- uniqueN(res[status == "ERROR", spec_id]); n_done <- n_done + length(ch[[ci]])
    logf("  chunk %d/%d: %d measures, %d errors, %d skipped (constant positions), %d invalid fits, %.1f min", ci, length(ch), length(ch[[ci]]), n_err, uniqueN(res[status == "SKIPPED", spec_id]), uniqueN(res[status == "INVALID", spec_id]), as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }
}
## completion (GPT P2-4): DONE only if no ERROR cell remains in this call's chunks; otherwise exit 3 ("finished with gaps"; rerun retries them)
ALLC <- rbindlist(lapply(list.files(OUT, pattern = "^cells_.*\\.csv$", full.names = TRUE), fread), fill = TRUE)
ALLC <- ALLC[positions_file %in% basename(POSF) & window == W_REF & sample == smp]
st <- ALLC[, .(status = status[1]), by = .(positions_file, spec_id)]
logf("census: %s", paste(sprintf("%s %d", names(table(st$status)), table(st$status)), collapse = ", "))
## GPT P2-8: INVALID and FAILED cells are gaps too (reported, not retried); SKIPPED (constant positions) is checked against the expected list in grid_summary.R
if (any(st$status %in% c("ERROR", "INVALID", "FAILED"))) { logf("S2_SWEEP_GAPS: %s", paste(sprintf("%s %d", names(table(st$status[st$status %in% c("ERROR", "INVALID", "FAILED")])), table(st$status[st$status %in% c("ERROR", "INVALID", "FAILED")])), collapse = ", ")); quit(status = 3) }
logf("S2_SWEEP_DONE (%d measures fitted this call)", n_done)
