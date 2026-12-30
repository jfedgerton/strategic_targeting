## sim/game/joiner_profile.R -- Dec 30 2026 (Jared): are attack-side joiners picked by contiguity and ties, with strong states joining across regions?
## Stage-2 one-shot risk set of the main build (w1, fatal MIDs): every third party in every dispute, y = A (joined the initiator's side), B, orig, out.
## Descriptive join rates for side A only; plus a logit of joining side A on tie to side A, contiguity to either side, major power and their mix.
suppressMessages(library(data.table)); set.seed(123)
ONE <- as.data.table(readRDS("output_full/stage2/builds/w1_fmid/s2_oneshot_w1.rds"))
ONE[, `:=`(joinA = as.integer(y == "A"), contig = as.integer(any_contig), maj = as.integer(major), tied = as.integer(tie_max_A > 0))]
cat(sprintf("third-party rows %d | disputes %d | joined A %d | joined B %d\n", nrow(ONE), uniqueN(ONE$dispnum), sum(ONE$y == "A"), sum(ONE$y == "B")))
print(ONE[, .(rows = .N, joinedA = sum(joinA), rate_per_1000 = round(1000 * mean(joinA), 2)), by = .(major = maj, contiguous = contig, tied_to_A = tied)][order(-major, -contiguous, -tied_to_A)])
J <- ONE[joinA == 1L]
cat(sprintf("joiners of side A: major %.2f | contiguous to a side %.2f | tied to side A %.2f | majors that are non-contiguous %.2f | minors that are contiguous %.2f\n",
            mean(J$maj), mean(J$contig), mean(J$tied), mean(J[maj == 1L, contig == 0L]), mean(J[maj == 0L, contig == 1L])))
m <- glm(joinA ~ tie_max_A * maj + contig * maj, family = binomial, data = ONE)
print(round(summary(m)$coefficients, 3))
cat("JOINER_PROFILE_DONE\n")
