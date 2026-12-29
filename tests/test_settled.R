## tests/test_settled.R -- fails if any MAIN path drifts from config/settled.R (PI Dec 28 2026: "so I don't have to do this again").
## Run from the repo root: Rscript tests/test_settled.R. Checks code, not data (data invariants are enforced inside the export scripts).
source("config/settled.R")
fail <- character(0); chk <- function(ok, msg) if (!isTRUE(ok)) fail <<- c(fail, msg)
SKIP_MV <- "--skip_mv" %in% commandArgs(trailingOnly = TRUE)   # only while the Dec 24 multiverse runs on Roar (mv_lib.sh may not change there)
mv <- readLines("mv_lib.sh"); so <- grep('^SO_MAIN=', mv, value = TRUE)
if (SKIP_MV) cat("SKIPPED: mv_lib.sh SO_MAIN check (multiverse running; the branch copy is 1n)\n") else chk(length(so) == 1L && grepl(sprintf('"main\\|%s\\|%s\\|', SETTLED$tie, SETTLED$costart_weight), so), "mv_lib.sh SO_MAIN is not the settled tie rule / co-starter weight")
## one-at-a-time cells change ONE option from main, so they keep the settled co-starter weight (missed until Dec 28: the staying-out ones were unit)
if (!SKIP_MV) { oat <- unlist(regmatches(mv, gregexpr("one-at-a-time\\|[^ \"]*", mv))); l1 <- grep("A_lead1n_one", mv, value = TRUE); a1 <- unlist(regmatches(l1, gregexpr("each\\|(1n|unit)\\|[^ \"]*", l1)))
  chk(length(oat) > 0 && all(grepl(sprintf("^one-at-a-time\\|each\\|%s\\|", SETTLED$costart_weight), oat)), "mv_lib.sh: a staying-out one-at-a-time cell does not use the settled co-starter weight")
  chk(length(a1) > 0 && all(grepl(sprintf("^each\\|%s\\|", SETTLED$costart_weight), a1)), "mv_lib.sh: an A_lead1n one-at-a-time cell does not use the settled co-starter weight") }
ex <- paste(readLines("bayes/export_rung0.R"), collapse = "\n")
chk(grepl('--costart_weight=", SETTLED$costart_weight', ex, fixed = TRUE), "bayes/export_rung0.R does not take the co-starter weight from config/settled.R")
chk(grepl("check_main_weights(", ex, fixed = TRUE), "bayes/export_rung0.R does not check the main-frame weights")
ff <- paste(readLines("sim/bargain_tournament/freeze_fingerprints.R"), collapse = "\n")
chk(grepl("SETTLED$costart_weight", ff, fixed = TRUE), "freeze_fingerprints.R does not check the settled co-starter weight")
so1 <- readLines("R/s1_stayout.R"); chk(any(grepl('opt\\("costart_weight", "1n"\\)', so1)), "R/s1_stayout.R default co-starter weight is not 1n")
## Bayes fits must keep the war strata's co-starter weights (only no-war strata are reset under the sampling offset)
for (f in Sys.glob("bayes/fit_rung*.R")) { x <- paste(readLines(f), collapse = "\n")
  chk(!grepl("sd_$w1 <- rep(1", x, fixed = TRUE), paste(f, "resets every stage-1 stratum weight to 1 (drops the 1/n co-starter weights)"))
  if (grepl("s1_weights", x, fixed = TRUE)) chk(grepl("sd_$w1[!war_g] <- 1", x, fixed = TRUE), paste(f, "does not keep the war-stratum weights")) }
## no file may call a unit-weight fit "main"
hits <- system("grep -rIn --include=*.R --include=*.sh --include=*.py --include=*.sbatch -iE 'unit co-starter weights?.*main|main.*unit co-starter weights?|staying-out stage 1 \\(unit weights' R bayes sim roar config tests mv_lib.sh config.sh 2>/dev/null | grep -v tests/test_settled.R || true", intern = TRUE)
chk(length(hits) == 0L, paste("a file labels unit co-starter weights as main:", paste(hits, collapse = " | ")))
if (length(fail)) { cat("SETTLED CHECK FAILED\n", paste("-", fail, collapse = "\n"), "\n"); quit(status = 1) }
cat("settled decisions: all main paths match config/settled.R\n")
