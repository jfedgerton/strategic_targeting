## roar/mv_gather.R -- after the Roar arrays: task census, the staying-out and two-way summaries (as run_multiverse.sh steps 4-5), and the
## directional-consistency summary (R/consistency.R, as step 3). A census with failed, gap or missing tasks marks the summary incomplete.
## Usage: Rscript roar/mv_gather.R --mv=<multiverse folder> --main_spec=<MAIN_SPEC>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
MV <- opt("mv"); MAINS <- opt("main_spec"); stopifnot(!is.null(MV), !is.null(MAINS), dir.exists(file.path(MV, "roar")))
RQ <- file.path(MV, "roar"); SUM <- file.path(MV, "summary"); dir.create(SUM, showWarnings = FALSE)
commit <- readLines(file.path(RQ, "commit.txt"))
## ---- 1. census over the three task lists ----
cen <- rbindlist(lapply(c("sweep", "so", "tw"), function(k) { f <- file.path(RQ, sprintf("tasks_%s.tsv", k)); if (!file.exists(f) || file.size(f) == 0) return(NULL)
  t <- fread(f, sep = "\t", header = FALSE, col.names = c("key", "kind", "cmd"), quote = ""); sk <- gsub("/", "__", t$key)
  okc <- vapply(file.path(RQ, "status", paste0(sk, ".ok")), function(x) file.exists(x) && any(readLines(x) == paste("commit", commit)), TRUE)
  data.table(list = k, task = t$key, state = fifelse(okc, "ok", fifelse(file.exists(file.path(RQ, "status", paste0(sk, ".gaps"))), "gaps",
                                                       fifelse(file.exists(file.path(RQ, "status", paste0(sk, ".fail"))), "fail", "missing")))) }))
fwrite(cen, file.path(SUM, "roar_census.csv")); print(dcast(cen[, .N, by = .(list, state)], list ~ state, value.var = "N", fill = 0))
## run time and memory of finished tasks (for sizing reruns)
tm <- rbindlist(lapply(list.files(file.path(RQ, "status"), "\\.ok$", full.names = TRUE), function(f) { l <- readLines(f)
  g <- function(k) { x <- sub(paste0("^", k, " "), "", grep(paste0("^", k, " "), l, value = TRUE)); if (length(x)) x else NA_character_ }
  data.table(task = sub("\\.ok$", "", basename(f)), secs = as.numeric(g("secs")), maxrss_kb = suppressWarnings(as.numeric(g("maxrss_kb")))) }))
if (nrow(tm)) { fwrite(tm, file.path(SUM, "roar_task_times.csv")); cat(sprintf("task time: median %.1f min, max %.1f min; max memory %s MB\n", median(tm$secs) / 60, max(tm$secs) / 60,
                                                                             if (all(is.na(tm$maxrss_kb))) "NA" else round(max(tm$maxrss_kb, na.rm = TRUE) / 1024))) }
## ---- 2. staying-out summary (every finished cell; tier from tier.txt) ----
SOD <- file.path(MV, "stayout"); oks <- list.files(SOD, "\\.ok$", recursive = TRUE, full.names = TRUE)
oks <- oks[file.exists(file.path(sub("\\.ok$", "", oks), "s1_stayout_f45.csv"))]
X <- rbindlist(lapply(sub("\\.ok$", "", oks), function(od) { p <- strsplit(sub(paste0("^", SOD, "/"), "", od), "/")[[1]]
  m <- regmatches(p[1], regexec("^w([0-9]+)_(fmid|mid)$", p[1]))[[1]]
  cbind(fread(file.path(od, "s1_stayout_f45.csv")), tier = readLines(file.path(od, "tier.txt")), config = p[2], window = as.integer(m[2]), sample = m[3],
        positions = sub("_c[0-9]+$", "", p[3]), spec_id = readLines(file.path(od, "spec.txt"))) }), fill = TRUE)
fwrite(X, file.path(SUM, "stayout_all.csv")); cat("STAYOUT_SUMMARY", length(oks), "cells\n")
## ---- 3. two-way summary ----
TWD <- file.path(MV, "twoway_lead1n"); fs <- Sys.glob(file.path(TWD, "*_w*_*", "monthly_main_point.csv"))
if (length(fs)) { W <- rbindlist(lapply(fs, function(f) { m <- regmatches(basename(dirname(f)), regexec("^(main|hyper)_w([0-9])_(fmid|mid)$", basename(dirname(f))))[[1]]
  cbind(fread(f)[grepl("^TW:S1|^S1NF.coal-bil|^TW:[ABO]:(bbar|mean_tie)", quantity)], measure = m[2], window = as.integer(m[3]), sample = m[4]) }))
  fwrite(W, file.path(SUM, "twoway_lead1n_named.csv")); cat("TWOWAY_SUMMARY", length(fs), "cells\n") }
## ---- 4. directional consistency ----
st <- if (all(cen$state == "ok")) "complete" else "incomplete"
rc <- system2("Rscript", c("R/consistency.R", paste0("--lead1n_manifest=", file.path(RQ, "lead1n_manifest.txt")), paste0("--status=", st), paste0("--sweep_root=", file.path(MV, "sweep")),
                           "--directions=docs/consistency_directions.md", shQuote(paste0("--main_spec=", MAINS)), shQuote("--hyper_spec=Graw_hyper_book|igo+def+off+dca+pta|pr"),
                           paste0("--stayout=", file.path(SUM, "stayout_all.csv")), paste0("--out=", SUM)))
if (rc != 0) stop("consistency summary failed")
cat(sprintf("MV_GATHER_DONE (%s; %d of %d tasks ok)\n", st, sum(cen$state == "ok"), nrow(cen)))
