## roar/mv_gather.R -- after the Roar arrays: task census, the staying-out and two-way summaries (as run_multiverse.sh steps 4-5), and the
## directional-consistency summary (R/consistency.R, as step 3). A census with failed, gap or missing tasks marks the summary incomplete.
## Usage: Rscript roar/mv_gather.R --mv=<multiverse folder> --main_spec=<MAIN_SPEC>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
MV <- opt("mv"); MAINS <- opt("main_spec"); stopifnot(!is.null(MV), !is.null(MAINS), dir.exists(file.path(MV, "roar")))
RQ <- file.path(MV, "roar"); SUM <- file.path(MV, "summary"); dir.create(SUM, showWarnings = FALSE)
## GPT G-060: every summary is rebuilt from this run alone; outputs of an earlier gather are removed first
unlink(c(list.files(SUM, pattern = "^(consistency_|fig_speccurve|roar_|stayout_all|twoway_lead1n)", full.names = TRUE)))
## ---- 1. census over the three task lists: a task is ok only when its status records the line's fingerprint (GPT G-059 / G-060) ----
cen <- rbindlist(lapply(c("sweep", "so", "tw"), function(k) { f <- file.path(RQ, sprintf("tasks_%s.tsv", k)); if (!file.exists(f) || file.size(f) == 0) return(NULL)
  t <- fread(f, sep = "\t", header = FALSE, col.names = c("key", "kind", "cmd", "fp"), quote = ""); sk <- gsub("/", "__", t$key)
  okc <- mapply(function(x, fpx) file.exists(x) && any(readLines(x) == paste("fp", fpx)), file.path(RQ, "status", paste0(sk, ".ok")), t$fp)
  data.table(list = k, task = t$key, state = fifelse(okc, "ok", fifelse(file.exists(file.path(RQ, "status", paste0(sk, ".gaps"))), "gaps",
                                                       fifelse(file.exists(file.path(RQ, "status", paste0(sk, ".fail"))), "fail", "missing")))) }))
stopifnot(!anyDuplicated(cen$task))
## a staying-out task counts as ok only if every cell it lists (cells.txt) still has its .ok
for (k in cen[list == "so" & state == "ok", task]) { cf <- file.path(MV, k, "cells.txt")
  if (!file.exists(cf) || !all(file.exists(paste0(readLines(cf), ".ok")))) cen[task == k, state := "cells_missing"] }
fwrite(cen, file.path(SUM, "roar_census.csv")); print(dcast(cen[, .N, by = .(list, state)], list ~ state, value.var = "N", fill = 0))
okt <- function(k) cen[list == k & state == "ok", task]
## run time and memory of this run's finished tasks (for sizing reruns)
tm <- rbindlist(lapply(cen[state == "ok", task], function(k) { l <- readLines(file.path(RQ, "status", paste0(gsub("/", "__", k), ".ok")))
  g <- function(x) { v <- sub(paste0("^", x, " "), "", grep(paste0("^", x, " "), l, value = TRUE)); if (length(v)) v else NA_character_ }
  data.table(task = k, secs = as.numeric(g("secs")), maxrss_kb = suppressWarnings(as.numeric(g("maxrss_kb")))) }))
if (nrow(tm)) { fwrite(tm, file.path(SUM, "roar_task_times.csv")); cat(sprintf("task time: median %.1f min, max %.1f min; max memory %s MB\n", median(tm$secs) / 60, max(tm$secs) / 60,
                                                                             if (all(is.na(tm$maxrss_kb))) "NA" else round(max(tm$maxrss_kb, na.rm = TRUE) / 1024))) }
## ---- 2. sweep cells: only this run's ok tasks, through a tree of links (GPT G-060: old chunk folders and failed tasks stay out) ----
SWC <- file.path(SUM, "sweep_current"); unlink(SWC, recursive = TRUE); dir.create(SWC)
for (k in okt("sweep")) { dst <- file.path(SWC, sub("^sweep/", "", k)); dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.symlink(normalizePath(file.path(MV, k)), dst)) }
## ---- 3. staying-out summary: the cells listed by this run's ok tasks (cells.txt), each with its .ok ----
cells <- unlist(lapply(okt("so"), function(k) readLines(file.path(MV, k, "cells.txt"))))
cells <- cells[file.exists(paste0(cells, ".ok")) & file.exists(file.path(cells, "s1_stayout_f45.csv"))]
SOD <- file.path(MV, "stayout"); SOF <- file.path(SUM, "stayout_all.csv"); unlink(SOF)
X <- rbindlist(lapply(cells, function(od) { p <- strsplit(sub(paste0("^", SOD, "/"), "", od), "/")[[1]]
  m <- regmatches(p[1], regexec("^w([0-9]+)_(fmid|mid)$", p[1]))[[1]]
  cbind(fread(file.path(od, "s1_stayout_f45.csv")), tier = readLines(file.path(od, "tier.txt")), config = p[2], window = as.integer(m[2]), sample = m[3],
        positions = sub("_n[0-9]+_c[0-9]+$", "", p[3]), spec_id = readLines(file.path(od, "spec.txt"))) }), fill = TRUE)
if (nrow(X)) fwrite(X, SOF)   # GPT G-062: no staying-out cell -> no file, and the consistency summary runs without it
cat("STAYOUT_SUMMARY", length(cells), "cells\n")
## ---- 4. two-way summary: this run's ok tasks only ----
TWF <- file.path(SUM, "twoway_lead1n_named.csv"); unlink(TWF)
fs <- file.path(MV, okt("tw"), "monthly_main_point.csv"); fs <- fs[file.exists(fs)]
if (length(fs)) { W <- rbindlist(lapply(fs, function(f) { m <- regmatches(basename(dirname(f)), regexec("^(main|hyper)_w([0-9])_(fmid|mid)$", basename(dirname(f))))[[1]]
  cbind(fread(f)[grepl("^TW:S1|^S1NF.coal-bil|^TW:[ABO]:(bbar|mean_tie)", quantity)], measure = m[2], window = as.integer(m[3]), sample = m[4]) }))
  fwrite(W, TWF) }
cat("TWOWAY_SUMMARY", length(fs), "cells\n")
## ---- 4. directional consistency ----
st <- if (all(cen$state == "ok")) "complete" else "incomplete"
if (!length(okt("sweep"))) { cat("no sweep task finished: no consistency summary\n"); cat(sprintf("MV_GATHER_DONE (%s; %d of %d tasks ok)\n", st, sum(cen$state == "ok"), nrow(cen))); quit(save = "no") }
rc <- system2("Rscript", c("R/consistency.R", paste0("--lead1n_manifest=", file.path(RQ, "lead1n_manifest.txt")), paste0("--status=", st), paste0("--sweep_root=", SWC),
                           "--directions=docs/consistency_directions.md", shQuote(paste0("--main_spec=", MAINS)), shQuote("--hyper_spec=Graw_hyper_book|igo+def+off+dca+pta|pr"),
                           if (file.exists(SOF)) paste0("--stayout=", SOF), paste0("--out=", SUM)))
if (rc != 0) stop("consistency summary failed")
cat(sprintf("MV_GATHER_DONE (%s; %d of %d tasks ok)\n", st, sum(cen$state == "ok"), nrow(cen)))
