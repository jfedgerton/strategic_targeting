## review/tests/test_C003_sig.R -- finding C-003: the permutation cache signature SIG (R/permutation.R) must change whenever an input that
## changes the result changes: --spec, the edge file the spec reads under --edges_dir, R/lib/sry.R, R/lib/grid.R, and every stage-2 build
## file s2_base() reads (s2_meta, s2_oneshot_w<W>, s2_classification_w0_6, s2_rosters_carry, s2_surface_inputs, s2_main_edges).
## Run from the repo root: Rscript review/tests/test_C003_sig.R
## Method: copy R/ into a temp dir, build tiny synthetic input files, evaluate ONLY the SIG assignment parsed from R/permutation.R, then
## perturb one input at a time and require SIG to differ (expected answer = "differs", fixed by hand; SIG itself is not recomputed another way).
f <- "R/permutation.R"; if (!file.exists(f)) stop("run from the repo root (", f, " not found)")
ex <- parse(f, keep.source = FALSE)
is_sig <- vapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("SIG")), TRUE)
if (sum(is_sig) != 1L) stop("FAIL: expected exactly one top-level `SIG <- ...` in R/permutation.R, found ", sum(is_sig))
sig_expr <- ex[[which(is_sig)]]
set.seed(123)
td <- tempfile("c003_"); dir.create(file.path(td, "R", "lib"), recursive = TRUE)
stopifnot(file.copy(f, file.path(td, "R")), file.copy(list.files("R/lib", full.names = TRUE, pattern = "\\.R$"), file.path(td, "R", "lib")))
owd <- setwd(td); on.exit(setwd(owd), add = TRUE)
dir.create("build"); dir.create("edges")
bfiles <- c("s2_meta.rds", "s2_oneshot_w1.rds", "s2_classification_w0_6.rds", "s2_rosters_carry.rds", "s2_surface_inputs.rds", "s2_main_edges.rds")
for (b in bfiles) saveRDS(list(b, runif(3)), file.path("build", b))
for (e in c("edges_book_raw.rds", "edges_book_c12.rds", "grid_layers.rds")) saveRDS(list(e, runif(3)), file.path("edges", e))
saveRDS(runif(3), "dump.rds"); saveRDS(runif(3), "pos.rds")
env <- new.env()
for (l in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) tryCatch(sys.source(file.path("R/lib", l), envir = env), error = function(e) stop("FAIL: could not source R/lib/", l, ": ", conditionMessage(e)))
sig <- function(spec = "BOOKraw_ptadesta|igo+def+off+pta+dca|pr") {
  assign("BUILD", "build", env); assign("DUMPF", "dump.rds", env); assign("POSF", "pos.rds", env); assign("SPEC", spec, env); assign("EDIR", "edges", env)
  eval(sig_expr, env); get("SIG", env) }
touch <- function(p) { x <- readLines(p, warn = FALSE); writeLines(c(x, "## c003 perturbation"), p) }
bump <- function(p) saveRDS(list(p, runif(3)), p)
base <- sig(); ok <- TRUE
chk <- function(label, new) { same <- identical(new, base); cat(sprintf("%-55s %s\n", label, if (same) "UNCHANGED -> FAIL" else "changes (ok)")); if (same) ok <<- FALSE }
chk("--spec changed (same edge file)", sig("BOOKraw_other|igo+def|pr"))
chk("--spec changed to another edge file (BOOKc12)", sig("BOOKc12_x|igo|pr"))
stopifnot(identical(sig(), base))   # deterministic
bump("edges/edges_book_raw.rds"); chk("edge file edges_book_raw.rds changed", sig())
for (b in bfiles) { bump(file.path("build", b)); chk(paste("build file", b, "changed"), sig()); base <- sig() }
for (l in c("sry.R", "grid.R")) { touch(file.path("R/lib", l)); chk(paste("R/lib/", l, " changed", sep = ""), sig()); base <- sig() }
## controls that must still be covered
saveRDS(runif(3), "dump.rds"); chk("dump changed", sig()); base <- sig()
saveRDS(runif(3), "pos.rds"); chk("positions changed", sig()); base <- sig()
## an edge file the spec does NOT read must not matter (no spurious invalidation)
b0 <- sig(); bump("edges/edges_book_c12.rds"); if (!identical(sig(), b0)) { cat("FAIL: SIG changed when an unrelated edge file changed\n"); ok <- FALSE }
if (!ok) stop("test_C003_sig: FAILED")
cat("test_C003_sig: PASS\n")
