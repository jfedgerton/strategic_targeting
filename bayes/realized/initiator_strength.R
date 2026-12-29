## bayes/realized/initiator_strength.R -- are coalition initiators stronger than solo initiators? (PI Dec 28 2026)
## Direct check (not via choice sets): the initiator's own log capability (Mi), embeddedness z (Rz) and major-power status, by mode,
## from the stage-1 export's initiator controls; plus the initiator's capability percentile within its year, against the no-war
## state-year pool (stay-out strata, one row per sampled state-year; the 0.25 sampling is uniform, so no weights) plus the war initiators. War-clustered bootstrap CIs for the
## coalition - solo difference (2000 draws, seed 123).
suppressMessages(library(data.table)); set.seed(123); NB <- 2000L
X <- as.data.table(readRDS("bayes/out_fp_fmid/s1_export.rds")$X)
ch <- X[grepl("^e", sid) & chosen == 1L & alt > 0L]; stopifnot(nrow(ch) == 539L)
ch[, `:=`(coal = alt == 2L, Mi = fifelse(alt == 1L, Mi_bil, Mi_coal), Rz = fifelse(alt == 1L, Rz_bil, Rz_coal),
          maj = fifelse(alt == 1L, maj_i_bil, maj_i_coal))]
## reference pool: stay-out strata rows carry the state-year's own initiator controls in the _bil columns (k_bil == 1)
nw <- unique(X[!grepl("^e", sid) & k_bil == 1L, .(c1, yr, Mi = Mi_bil)])   # one row per sampled no-war state-year
cat(sprintf("war initiators %d (coalition %d); no-war state-years %d\n", nrow(ch), sum(ch$coal), nrow(nw)))
stopifnot(nrow(nw) > 1000, all(is.finite(ch$Mi)))
ref <- unique(rbind(nw, ch[, .(c1, yr, Mi)]))
RY <- split(ref$Mi, ref$yr)
ch[, pct := mapply(function(y, m) mean(RY[[as.character(y)]] < m), yr, Mi)]
cboot <- function(d, f) { cl <- unique(d$clus); sp <- split(seq_len(nrow(d)), d$clus)
  replicate(NB, { s <- sample(cl, length(cl), TRUE); f(d[unlist(sp[as.character(s)], use.names = FALSE)]) }) }
out <- rbindlist(lapply(c("Mi", "Rz", "maj", "pct"), function(v) {
  f <- function(z) mean(z[coal == TRUE][[v]]) - mean(z[coal == FALSE][[v]]); b <- cboot(ch, f)
  data.table(var = v, solo = mean(ch[coal == FALSE][[v]]), coalition = mean(ch[coal == TRUE][[v]]), diff = f(ch),
             lo = quantile(b, .025), hi = quantile(b, .975)) }))
fwrite(out, "bayes/realized/initiator_strength.csv"); print(out)
