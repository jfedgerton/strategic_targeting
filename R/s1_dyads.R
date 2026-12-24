## R/s1_dyads.R -- directed dyad-year file for the staying-out model (R/s1_stayout.R --dyads). PI 2026-12-23: rebuilds the Dec 21 file (noninit/DY.rds),
## whose code was not saved, from the sources and rules of the v2 data build (v2/R/01_build_data.R section 6, peacesciencer 1.2.0):
##   frame      : create_dyadyears(system = "cow", directed = TRUE); row (c1 -> c2, yr) carries every control at ty = yr - 1
##   contig_tm1 : land contiguity, conttype == 1 (NA -> 0)                       lcapdist_raw : log1p(capital distance, km)
##   dem_i/dem_j: polity2 >= 6 (NA -> 0)                                          maj_i/maj_j  : COW major power (NA -> 0)
##   ally_tm1   : ATOP defence or offence pact (NA -> 0)
##   mid_tm1    : the pair was on opposing sides of a MID active in ty (cow_mid_dirdisps, joiners included; active_pair_years)
##   n10        : MIDs of the pair (distinct disputes, counted at the pair's first year in each) with that year in [yr - 14, yr - 5]: the main
##                model's log_dy_prior_mids window (lag-3 cell: 10 years before the change window; matches the lead1n dump exactly, PI 2026-12-24,
##                audit F09). The name n10 is kept for R/s1_stayout.R.
##   eligibility (not regressors; PI 2026-12-24, audit F08): sys_i_t / sys_j_t = COW system member in yr; mid_cont = the pair was in the SAME
##                MID (dispnum) active in both ty and yr (the year-level stand-in for the main frame's already-fighting cut)
## Output: list(DY = data.table keyed a, b, yr; a < b the undirected pair), as R/s1_stayout.R reads it.
## Usage: Rscript R/s1_dyads.R --out=<DY.rds> [--first=1816] [--last=2014] [--check=<old DY.rds>]
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(peacesciencer) })
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a) else default }
OUT <- opt("out"); FIRST <- as.integer(opt("first", "1816")); LAST <- as.integer(opt("last", "2014")); CHK <- opt("check")
stopifnot(!is.null(OUT), FIRST < LAST)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), sprintf(...), "\n", sep = "")
say("peacesciencer %s | ty %d-%d", as.character(packageVersion("peacesciencer")), FIRST, LAST - 1L)

## ---- dyad-years at ty (the year the controls are measured) ----
dy <- create_dyadyears(system = "cow", directed = TRUE, mry = FALSE, subset_years = FIRST:(LAST - 1L)) |>
  add_contiguity() |> add_cow_majors() |> add_atop_alliance() |> add_democracy() |> add_capital_distance() |>
  mutate(across(c(ccode1, ccode2, year), as.integer))
dy <- as.data.table(dy)
stopifnot(!anyNA(dy$capdist), all(dy$capdist >= 0), !anyDuplicated(dy[, .(ccode1, ccode2, year)]))
D <- dy[, .(c1 = ccode1, c2 = ccode2, ty = year,
            contig_tm1 = as.integer(fcoalesce(as.integer(conttype), 0L) == 1L), lcapdist_raw = log1p(capdist),
            dem_i = as.integer(fcoalesce(polity21 >= 6, FALSE)), dem_j = as.integer(fcoalesce(polity22 >= 6, FALSE)),
            ally_tm1 = as.integer(fcoalesce(atop_defense == 1, FALSE) | fcoalesce(atop_offense == 1, FALSE)),
            maj_i = fcoalesce(as.integer(cowmaj1), 0L), maj_j = fcoalesce(as.integer(cowmaj2), 0L))]
D[, yr := ty + 1L]
say("directed dyad-years: %d (ty %d-%d)", nrow(D), min(D$ty), max(D$ty))

## ---- MID history from cow_mid_dirdisps (joiners included, as the v2 build) ----
dd <- as.data.table(peacesciencer::cow_mid_dirdisps)[, .(dispnum = as.integer(dispnum), ccode1 = as.integer(ccode1), ccode2 = as.integer(ccode2), year = as.integer(year))]
act <- unique(rbind(dd[, .(c1 = ccode1, c2 = ccode2, ty = year)], dd[, .(c1 = ccode2, c2 = ccode1, ty = year)]))[, mid_tm1 := 1L]
D <- merge(D, act, by = c("c1", "c2", "ty"), all.x = TRUE); D[is.na(mid_tm1), mid_tm1 := 0L]
first <- dd[, .(fy = min(year)), by = .(ccode1, ccode2, dispnum)]
first <- unique(rbind(first[, .(c1 = ccode1, c2 = ccode2, dispnum, fy)], first[, .(c1 = ccode2, c2 = ccode1, dispnum, fy)]))
first <- first[, .(fy = min(fy)), by = .(c1, c2, dispnum)]                    # one onset per directed pair and dispute
## n10 for row yr: onsets with fy in [yr - 14, yr - 5] (non-equi join)
q <- D[, .(c1, c2, yr)][, `:=`(lo = yr - 14L, hi = yr - 5L)]
nn <- first[q, on = .(c1, c2, fy >= lo, fy <= hi), nomatch = NULL, .(c1 = i.c1, c2 = i.c2, yr = i.yr, dispnum)][, .(n10 = uniqueN(dispnum)), by = .(c1, c2, yr)]
D <- merge(D, nn, by = c("c1", "c2", "yr"), all.x = TRUE); D[is.na(n10), n10 := 0L]
## eligibility columns
sy <- as.data.table(create_stateyears(system = "cow", subset_years = (FIRST + 1L):LAST))[, .(ccode = as.integer(ccode), year = as.integer(year))]
sk <- paste(sy$ccode, sy$year)
D[, `:=`(sys_i_t = as.integer(paste(c1, yr) %in% sk), sys_j_t = as.integer(paste(c2, yr) %in% sk))]
## mid_cont: the SAME dispute (dispnum) is active for the pair in ty and in yr (GPT G-042: pair activity alone conflated consecutive disputes)
ad <- unique(rbind(dd[, .(c1 = ccode1, c2 = ccode2, dispnum, year)], dd[, .(c1 = ccode2, c2 = ccode1, dispnum, year)]))
cont <- unique(merge(ad, ad[, .(c1, c2, dispnum, year = year - 1L)], by = c("c1", "c2", "dispnum", "year"))[, .(c1, c2, yr = year + 1L, a_t = 1L)])
D <- merge(D, cont, by = c("c1", "c2", "yr"), all.x = TRUE); D[, mid_cont := as.integer(!is.na(a_t))][, a_t := NULL]
stopifnot(all(D$mid_tm1[D$mid_cont == 1L] == 1L))
D[, `:=`(a = pmin(c1, c2), b = pmax(c1, c2))]
setcolorder(D, c("a", "b", "yr", "c2", "ty", "c1", "contig_tm1", "lcapdist_raw", "dem_i", "dem_j", "ally_tm1", "maj_i", "maj_j", "mid_tm1", "n10", "sys_i_t", "sys_j_t", "mid_cont"))
setkey(D, a, b, yr)
stopifnot(all(D$ty == D$yr - 1L), !anyDuplicated(D[, .(c1, c2, yr)]), !anyNA(D))
say("eligible at t: initiator %d, target %d, not in a continuing MID %d of %d rows", sum(D$sys_i_t), sum(D$sys_j_t), sum(D$mid_cont == 0L), nrow(D))
say("mid_tm1 = 1 on %d rows; n10 > 0 on %d rows; ally %d; contig %d", sum(D$mid_tm1), sum(D$n10 > 0), sum(D$ally_tm1), sum(D$contig_tm1))

## ---- optional check against an earlier file ----
if (!is.null(CHK)) {
  O <- as.data.table(readRDS(CHK)$DY); say("check file: %d rows, yr %d-%d; rebuilt %d rows", nrow(O), min(O$yr), max(O$yr), nrow(D))
  m <- merge(O, D, by = c("c1", "c2", "yr"), suffixes = c(".o", ".n"))
  say("rows in both %d | only in check file %d | only in rebuild %d", nrow(m), nrow(O) - nrow(m), nrow(D[yr %between% range(O$yr)]) - nrow(m))
  for (v in c("contig_tm1", "lcapdist_raw", "dem_i", "dem_j", "ally_tm1", "maj_i", "maj_j", "mid_tm1", "n10")) {
    x <- m[[paste0(v, ".o")]]; y <- m[[paste0(v, ".n")]]; dif <- if (is.double(x)) abs(x - y) > 1e-9 else x != y
    say("  %-12s differs on %d rows (%.4f%%)", v, sum(dif), 100 * mean(dif)) }
}
saveRDS(list(DY = D), OUT); say("S1_DYADS_DONE %s", OUT)
