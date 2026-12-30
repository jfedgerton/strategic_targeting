## sim/game/window_h1a.R -- Dec 29 2026 (Jared): does "coalitions target stronger" hold when coalitions are coded more strictly at onset?
## Reads finished staying-out multiverse cells (no new fits): BOOKraw positions, fatal MIDs, tie rule each, weights 1/n and unit, every window
## w0 (onset only) ... w6 (partners within 6 months promote a lone initiator to coalition). Prints coal - bil at M-1, R+1 and the diagonal.
suppressMessages(library(data.table))
S <- "output_full/multiverse_roar/stayout"; out <- list()
for (W in 0:6) for (wt in c("1n", "unit")) {
  d <- file.path(S, sprintf("w%d_fmid", W), sprintf("t-each_w-%s_d-none_c-full_r0.25_g-raw_v-1_k-all", wt))
  f <- Sys.glob(file.path(d, "positions_core_BOOKraw_ptadesta*", "*", "s1_stayout_f45.csv"))
  if (!length(f)) { out[[length(out) + 1]] <- data.table(window = W, weights = wt, status = "not run yet"); next }
  r <- fread(f[1]); if (W == 0 && wt == "1n") { cat("cols:", paste(names(r), collapse = " "), "\n"); print(head(r[alt == "coal-bil"], 3)) }
  x <- r[alt == "coal-bil" & ((axis == "M" & gap == -1) | (axis == "R" & gap == 1) | axis %in% c("MR", "diag"))]
  x[, `:=`(window = W, weights = wt, status = "ok", n_files = length(f))]; out[[length(out) + 1]] <- x
}
R <- rbindlist(out, fill = TRUE); fwrite(R, "sim/game/data/window_h1a.csv")
keep <- intersect(c("window", "weights", "status", "axis", "gap", "est", "estimate", "se", "p", "p1", "p_one", "n_coal", "n_war"), names(R))
print(R[, ..keep], nrows = 200)
