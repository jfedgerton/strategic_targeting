## review/tests/check_C003_caches.R -- C-003 impact: do the existing perm_draws_*.rds caches in output_init/paper/permutation/{fmid,mid}
## match the OLD signature (HEAD's R/permutation.R) and would they be rejected under the NEW one (working tree)? Reads the caches, writes nothing.
## Run from the repo root. Fails loudly if a cache or input is missing.
O <- "output_init"; PP <- file.path(O, "paper"); SPEC <- "BOOKraw_ptadesta|igo+def+off+pta+dca|pr"
POSF <- file.path(O, "positions", "positions_core_BOOKraw_ptadesta.rds"); EDIR <- file.path(O, "stage2", "edges")
for (l in c("s2.R", "s2_fit.R", "sry.R", "s2_cell.R")) source(file.path("R/lib", l))
grab <- function(lines) { ex <- parse(text = lines, keep.source = FALSE)
  ex[[which(vapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("SIG")), TRUE))]] }
old_src <- system2("git", c("show", "HEAD:R/permutation.R"), stdout = TRUE); if (!length(old_src)) stop("could not read HEAD:R/permutation.R")
## the old SIG hashed the CURRENT file R/permutation.R; to reproduce the old key we hash HEAD's copy at the same relative path in a temp tree
old_expr <- grab(old_src); new_expr <- grab(readLines("R/permutation.R"))
td <- tempfile("c003c_"); dir.create(file.path(td, "R", "lib"), recursive = TRUE); writeLines(old_src, file.path(td, "R", "permutation.R"))
stopifnot(file.copy(list.files("R/lib", full.names = TRUE, pattern = "\\.R$"), file.path(td, "R", "lib")))
out <- list()
for (SM in c("fmid", "mid")) {
  BUILD <- normalizePath(file.path(PP, "builds", paste0("w1_", SM))); DUMPF <- normalizePath(file.path(O, "dumps", sprintf("long_init_bon_w1d_relyear_%s.rds", SM)))
  POSF_ <- normalizePath(POSF); EDIR_ <- normalizePath(EDIR)
  cf <- list.files(file.path(PP, "permutation", SM), pattern = "^perm_draws_\\d+\\.rds$", full.names = TRUE); if (!length(cf)) stop("no caches for ", SM)
  e <- new.env(); assign("BUILD", BUILD, e); assign("DUMPF", DUMPF, e); assign("POSF", POSF_, e); assign("SPEC", SPEC, e); assign("EDIR", EDIR_, e)
  owd <- setwd(td); eval(old_expr, e); old_sig <- get("SIG", e); setwd(owd)
  eval(new_expr, e); new_sig <- get("SIG", e)
  for (c in cf) { z <- readRDS(c)
    out[[length(out) + 1]] <- data.frame(sample = SM, cache = basename(c), n = z$n, matches_old_SIG = identical(z$sig, old_sig), reused_under_new_SIG = identical(z$sig, new_sig)) } }
print(do.call(rbind, out), row.names = FALSE)
