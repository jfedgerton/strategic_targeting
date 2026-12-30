## sim/game/peek_edges.R -- Dec 30 2026: structure of the main build's edge list (for the game's real-partner step R1)
suppressMessages(library(data.table))
E <- readRDS("output_full/stage2/builds/w1_fmid/s2_main_edges.rds"); cat("class:", class(E), "\n"); E <- as.data.table(E)
cat("cols:", paste(names(E), collapse = " "), "| rows", nrow(E), "\n"); print(head(E, 5)); print(summary(E[, sapply(E, is.numeric), with = FALSE]))
f <- "output_full/stage2/edges/edges_book_raw.rds"; if (file.exists(f)) { G <- readRDS(f); cat("book_raw class:", class(G), "names:", paste(head(names(G), 20), collapse = " "), "\n")
  if (is.data.frame(G)) print(head(G, 3)) else if (is.list(G)) str(G[[1]], max.level = 1) }
