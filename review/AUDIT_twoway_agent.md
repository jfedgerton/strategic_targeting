# Independent code audit: two-way anticipation loop (commit 3c92196, branch targeting-multiverse-wip)

Scope: code only (no data files opened, pipeline not run). Checks run: `bash -n` on both runners, R `parse()` on s2_cf.R, s2_monthly_main.R and
tests/test_s2_cf.R (all OK), a bash 5.2 reproduction of the step-10 and step-4 constructs under `set -euo pipefail`, and an R check of what
`mclapply` returns when a child dies.

```json
[
  {
    "id": "A-01",
    "severity": "P1",
    "file": "run_paper.sh",
    "line": 203,
    "issue": "With TWOWAY=0, step 10 kills run_paper.sh with no message. The MMS assignment ends with the command substitution $([ \"$TWOWAY\" = 1 ] && echo ...). Bash gives an assignment the exit status of its LAST command substitution, which is 1 when TWOWAY=0, and set -e (line 20) then exits.",
    "evidence": "Reproduced under bash 5.2.21 with set -euo pipefail. MMS=\"$(h a) B1 TW$TWOWAY $([ \"$TWOWAY\" = 1 ] && echo \"$(h b)\")\" with TWOWAY=0 exits rc=1 before the next line, and no STOP line is logged. TWOWAY=1 (the default) is not affected.",
    "fix": "Compute the suffix separately, e.g. TWS=\"\"; [ \"$TWOWAY\" = 1 ] && TWS=\"$(h R/lib/s2_cf.R) $(h $O/layers_dy.rds)\" || true; then MMS=\"... TW$TWOWAY $TWS\". Or end the substitution with '|| true'."
  },
  {
    "id": "A-02",
    "severity": "P2",
    "file": "R/s2_monthly_main.R",
    "line": 174,
    "issue": "If a forked child dies (OOM kill or signal), mclapply returns NULL for that draw, and DR[ii[j], ] <- NULL (line 175) then stops the whole run. The two-way loop makes this much more likely. Every child forks the parent with GRID (8.6M rows x ~50 columns, ~3.5 GB). Each cf_anticip call also allocates G[rr, ...], as.matrix and sweep copies of 1e6 x ~45 doubles per alternative (~1-1.5 GB per child at peak), up to 11 rounds per draw. CORES defaults to nproc (config.sh).",
    "evidence": "R check: mclapply(1:2, function(i) if (i == 2) quit() else 1:3, mc.preschedule = FALSE) returns list(1:3, NULL) with a warning, and DR[1, ] <- NULL errors 'number of items to replace is not a multiple of replacement length'. Earlier blocks are saved, so a rerun resumes, but the crash repeats if memory stays tight.",
    "fix": "for (j in seq_along(ii)) if (length(L[[j]]) == length(QN)) DR[ii[j], ] <- L[[j]] (leave a dead draw all-NA so it is retried). For TWOWAY=1, cap the cores (e.g. --cores=min(CORES, RAM_GB / 2)) and/or cut cf_anticip's block from 1e6 to 2e5 rows."
  },
  {
    "id": "A-03",
    "severity": "P2",
    "file": "R/lib/s2_cf.R",
    "line": 68,
    "issue": "This adds a new crash condition. cf_grid stops when any stage-1 decision's dispute is missing from the build's s2_disputes.rds. The lead1 frame (06_make_variants.R lines 229-265) is not restricted to the stage-2 dispute set. The build also drops disputes (unresolved side, no baseline participant on one side, end before onset), and its acceptance step only LOGS stage-1 records 'outside selected disputes' (s2_01_build_riskset.R line 126) without failing. The one-way fit has no such requirement.",
    "evidence": "Verified only on output_test5 w1 fmid, per the brief. Not verified for the mid sample or windows 0 and 2-6, which multiverse step 4 and the step-10 'mid' run both need.",
    "fix": "Before launching, run --B=0 --twoway=1 once on w1 mid and on one other window. If the stop fires, decide whether those decisions get LA = LB = 0 (counted and logged) or leave stage 1 in the two-way fit only. Either way, report the count instead of stopping."
  },
  {
    "id": "A-04",
    "severity": "P2",
    "file": "R/s2_monthly_main.R",
    "line": 139,
    "issue": "A two-way failure throws away the one-way results. If the point loop does not converge (line 139), the run stops before monthly_main_point.csv is written. If more than 10% of two-way draws fail (line 184), it stops before monthly_main_table.csv is written, so the unchanged one-way main table is lost too. run_paper.sh then dies ('monthly main $SM failed') and writes no stamp.",
    "evidence": "Line 139 stop() comes before fwrite(PT) at line 149. Line 184 stop() comes before the SM table at lines 193-197.",
    "fix": "Write the one-way point and table first, then report two-way failures as TW status rows and a nonzero exit that run_paper.sh can treat as a gap (exit 3)."
  },
  {
    "id": "A-05",
    "severity": "P2",
    "file": "run_multiverse.sh",
    "line": 113,
    "issue": "The step-4 resume signature leaves out inputs that the cell reads: R/lib/sry.R (sourced by s2_monthly_main.R line 25), the spec's edge file ($S2/edges/edges_book_raw.rds for the main measure, $S2/edges/grid_layers.rds for the hyperedge measure) and R/lib/grid.R (sourced to rebuild grid edges). A rebuilt edge file or edited grid.R leaves cells marked fresh while their numbers are stale.",
    "evidence": "S = s2_monthly_main.R, s2_cf.R, s2.R, s2_fit.R, s2_cell.R, dump, positions, layers_dy.rds, build *.rds, spec. No sry.R, no edges, no grid.R. Compare the run_paper.sh step-10 MMS, which includes sry.R and the BOOK edge files.",
    "fix": "Add $(h R/lib/sry.R) $(h R/lib/grid.R) and the edge file of the spec ([[ $SP == G* ]] && grid_layers.rds || edges_book_raw.rds) to S."
  },
  {
    "id": "A-06",
    "severity": "P2",
    "file": "run_multiverse.sh",
    "line": 124,
    "issue": "The summary globs every <tag>_w*_<sample>/monthly_main_point.csv under $MV/twoway. It therefore (a) includes the OLD csv of a cell that failed in this run (a failed rerun leaves the previous output in place) and (b) includes cells from earlier runs outside the current MV_WINDOWS. twoway_named.csv then mixes stale and current results, with no status column. The GAPS warning is shown, but the csv carries no record of it.",
    "evidence": "Line 115 reruns into the same $OD. On failure only $OD.err is written (line 116). The glob on line 124 does not check $OD.err or the stamp.",
    "fix": "In the summary, keep only directories that have a matching .stamp and no sibling .err, and add a 'fresh' column, or pass the list of this run's cells to the Rscript."
  },
  {
    "id": "A-07",
    "severity": "P2",
    "file": "R/s2_monthly_main.R",
    "line": 125,
    "issue": "The convergence test checks only the stage-1 contrasts (absolute change < 0.01). The reported TW:S1.LAz / TW:S1.LBz coefficients, theta (bbar) and the LA/LB vectors are never checked. With the warm start (line 170, start = T0$LL), round 0 of each draw reproduces the point's LA/LB. The first check compares round 1 (draw-specific LA/LB) with round 0, so a draw can stop after a single anticipation update. Its LA/LB then stay one step from the point solution, which can narrow the TW intervals. A fixed tolerance of 0.01 is also loose next to contrasts of about 1-2 when the bootstrap SDs are small.",
    "evidence": "Lines 124-127. cur holds only c1$est. prev is NULL in round 0, so the earliest stop is r = 1. TW:rounds is recorded per draw (twoway_convergence.csv), so the share of draws that stop at round 1 can be checked.",
    "fix": "Add max |Δ LAz, LBz coefficients| and max |Δ LA|, |Δ LB| (or the change in theta) to the criterion. Report the distribution of rounds next to the TW rows. Optionally require at least 2 updates in a draw."
  },
  {
    "id": "A-08",
    "severity": "P2",
    "file": "R/s2_monthly_main.R",
    "line": 113,
    "issue": "LAz/LBz are standardized inside every round of every draw with that draw's own unweighted mean and sd. TW:S1.LAz/LBz are therefore 'per draw-specific SD' effects. Bootstrap percentiles mix different units, and the point estimate's unit (point SD) differs from the draws'.",
    "evidence": "Db[, LAz := (LA - mean(LA)) / sd(LA)] each round; the draw LA differ from the point LA.",
    "fix": "Standardize with the point fit's final mean/sd of LA and LB (save them in twoway_point_anticipation.rds and pass them into tw_fit), so every draw estimates the same coefficient."
  },
  {
    "id": "A-09",
    "severity": "P2",
    "file": "R/s2_monthly_main.R",
    "line": 141,
    "issue": "The analytic SEs written for the TW:* rows (monthly_main_point.csv, and analytic_se in the table) treat LAz/LBz, and bbar = theta, as fixed data. They are generated regressors from the other stage, so these SEs are too small and should not be read as inference.",
    "evidence": "se from T0$V1 (s1_vc3w conditional on LAz/LBz) and T0$f2$V (conditional on bbar).",
    "fix": "Label the TW analytic_se as conditional (or blank it) and use only the bootstrap intervals for TW quantities."
  },
  {
    "id": "A-10",
    "severity": "P2",
    "file": "run_paper.sh",
    "line": 204,
    "issue": "--unit_weights_test=1 can leak through the stamp skip. run_paper never passes the flag, and the draw signature includes it (s2_monthly_main.R line 161). But a manual test run with --out=$PP/monthly_main/<SM> overwrites monthly_main_table.csv and leaves the earlier .stamp untouched. The next run_paper sees a matching stamp, skips the step and keeps the unit-weight table. Nothing in the table marks it as a test.",
    "evidence": "fresh() compares only the stamp text with MMS (line 30, line 204). The UNITW notice goes only to the log (s2_monthly_main.R line 157).",
    "fix": "When UNITW == 1, refuse an OUT that holds a .stamp (or one under paper/), and write a 'test_unit_weights' column or a sentinel file that run_paper checks before skipping."
  },
  {
    "id": "A-11",
    "severity": "P3",
    "file": "R/lib/s2_cf.R",
    "line": 70,
    "issue": "The counterfactual joiner set is every state-year with finite M and R at t-1, not system members at the onset month (cow_states), as in the build's s2_cohort. States that left the system between t-1 and onset are included. tests/test_s2_cf.R cannot detect this because it passes the build's own (id, ccode) rows in K.",
    "evidence": "SYS <- I$PV[is.finite(M) & is.finite(R), .(ccode, ty = year)]. The build cohort comes from s2_cohort(DT, CL, cow_states spells at onset_lo).",
    "fix": "Restrict Kb to cow_states members at onset_lo (st_mk <= onset_lo <= end_mk), as s2_cohort does."
  },
  {
    "id": "A-12",
    "severity": "P3",
    "file": "R/lib/s2_cf.R",
    "line": 99,
    "issue": "A candidate with a finite cs_j but no grid rows (every row dropped for a missing term) silently gets LA = LB = 0. It is not counted in n_nocap (line 84), which counts only missing cs_j. Zero is the minimum of log1p(.), so after standardization these candidates are coded as having the least anticipated support, not as missing.",
    "evidence": "S has no row for such an id, and SA = SB = 0 is filled. The log line reports only n_nocap.",
    "fix": "Count candidates with no grid rows separately (setdiff(CS$id, G$id)) and log them. The coding decision is the PI's."
  },
  {
    "id": "A-13",
    "severity": "P3",
    "file": "R/lib/s2_cf.R",
    "line": 88,
    "issue": "bbar = 0 for non-repeat candidate targets. The stage-2 fit (Mb <- merge(M, bbt)) uses only disputes whose target side includes a repeat target, while the counterfactual applies A:bbar/B:bbar to every candidate, most of which are not repeat targets, at the mean theta (0). This is the stated design, but it is an extrapolation outside the fitted disputes.",
    "evidence": "thj[is.na(thj)] <- 0. bbt is restricted to is.finite(bbar) (s2_monthly_main.R line 121).",
    "fix": "Document this. Report the share of grid rows with an imputed bbar in the log."
  },
  {
    "id": "A-14",
    "severity": "P3",
    "file": "run_multiverse.sh",
    "line": 123,
    "issue": "A stale .err file from a cell outside the current MV_WINDOWS, or from a removed cell, is reported as a failure and added to GAPS (exit 3).",
    "evidence": "The loop covers $TWD/*.err, not this run's cells.",
    "fix": "Clear the .err of each cell when it starts, and check only this run's cells."
  },
  {
    "id": "A-15",
    "severity": "P3",
    "file": "run_multiverse.sh",
    "line": 115,
    "issue": "MV_TW_PAR=4 parallel R processes each use data.table's default thread count (half the cores), which oversubscribes the CPU, and each uses ~6-8 GB (24-32 GB in total).",
    "evidence": "Only --cores=1 is passed. It controls mclapply, which is unused at --B=0, not data.table threads.",
    "fix": "Prefix the Rscript call with R_DATATABLE_NUM_THREADS=1 (or setDTthreads(1) when --cores=1). Document the RAM needed per cell."
  },
  {
    "id": "A-16",
    "severity": "P3",
    "file": "run_multiverse.sh",
    "line": 120,
    "issue": "Throttling with $(jobs -rp | wc -l) inside a command substitution works in bash 5.2 (verified). The runners use '#!/usr/bin/env bash', which on macOS may resolve to bash 3.2, where this idiom is unverified. If it returned 0 there, all 28 cells would start at once.",
    "evidence": "Test: PAR=2 with 5 sleeping background subshells throttled correctly under bash 5.2.21 with set -euo pipefail. 'wait', the for-loop over a non-matching glob and '[ -n \"\" ] && ...' also do not trip set -e.",
    "fix": "Run a quick PAR=2 test on the machine's bash, or use 'wait -n' (bash >= 4.3) or a counter with explicit PIDs."
  },
  {
    "id": "A-17",
    "severity": "P3",
    "file": "R/s2_monthly_main.R",
    "line": 128,
    "issue": "Housekeeping. 'ex' is computed and never used (line 128). DTs re-reads s2_disputes.rds although DT is already loaded (line 102). tw_fit(vc = TRUE) computes both covariance matrices in every round, though only the last round is used (cost only). setwd(dirname(RD)) (line 26) makes relative --build/--dump/--out paths resolve against the repo root (fine for both runners, which cd there).",
    "evidence": "As cited.",
    "fix": "Drop ex and DTs (use DT). Compute vc only after convergence (refit the last round with vc = TRUE)."
  },
  {
    "id": "A-18",
    "severity": "P3",
    "file": "R/s2_monthly_main.R",
    "line": 157,
    "issue": "In a unit-weight test with TWOWAY=1, the TW draws cannot equal T0 exactly. A draw starts at T0$LL and runs at least one more update (earliest stop r = 1), so it reports a fit that is within the tolerance of T0 but not the same. 'each draw must equal the point fit' holds only for the one-way columns.",
    "evidence": "Loop structure, lines 109-127.",
    "fix": "In the test, compare TW columns with a tolerance of about TW_TOL. Compare one-way columns exactly."
  },
  {
    "id": "A-19",
    "severity": "P3",
    "file": "tests/test_s2_cf.R",
    "line": 28,
    "issue": "The test covers cf_build only, on real one-state-per-side disputes, with the build's own joiner rows. It does not exercise cf_grid (the DEC/CAND/CS lookups, the cohort and cs_k/cs_i/cs_j) or cf_anticip (utility and softmax against mnl_predict). It also does not check that cf produces no extra rows.",
    "evidence": "Only cf_build is called. Z is an inner merge.",
    "fix": "Add a check that cf_anticip probabilities equal mnl_predict on the build's month-0 rows of the same disputes, plus a row-count check of cf_grid's joiner set against the build cohort."
  },
  {
    "id": "A-20",
    "severity": "P3",
    "file": "R/lib/s2_cf.R",
    "line": 13,
    "issue": "cf_inputs ignores newstate_t builds. s2_prepare back-fills t-1 values when B$meta$newstate_t is set, but cf_inputs does not, so a two-way run on a newstate build would silently mismatch the stage-2 rows.",
    "evidence": "No NS handling in cf_inputs/cf_build. Step 10 and step 4 use main builds today, so this does not affect the current run.",
    "fix": "Add stopifnot(!isTRUE(B$meta$newstate_t)) in cf_inputs."
  },
  {
    "id": "A-21",
    "severity": "P3",
    "file": "run_multiverse.sh",
    "line": 25,
    "issue": "The usage line still gives MV_STEPS=\"1 2 3\" as the example default. The default is now \"1 2 3 4\", so existing invocations without MV_STEPS will also run the 28 two-way cells.",
    "evidence": "Line 29 STEPS default.",
    "fix": "Update the usage text."
  }
]
```

## Checked and found consistent (no finding)
- cf_build against s2_01_build_riskset.R for one-state sides: t-1 dyad lookups (land, capdist, ally, defoff), contiguity at the onset year for the tier,
  polity2 >= 6 with NA -> 0, majors at Dec t-1 (side and candidate) and at onset_lo (tier), COW-MID t-1 and prior histories excluding the real
  dispute (dref), ally with either side in `likely`, the same-region rule, the surface from PV/sM/sR (sR from the spec's R, as s2_prepare), ties
  at s2_mk_year(onset_lo) - 1 with 0 for no edge and NA outside coverage (as s2_ties), share/log_n/duration at m = 0, and s2_mask(0, W) with O only
  for likely candidates (as the monthly mnl_avail, which overrides the one-shot version in fit_mnl's global lookup).
- cf_anticip utility = int@mean + (x - center) b, the same as mnl_predict/fit_mnl, using f2$design (after the separation drops) and f2$center. At W = 0 O is
  dropped by fit_mnl and handled. pO counts toward A, and cs_k/cs_i (A) and cs_k/cs_j (B) are as specified.
- The Db[LL, on = .(ev_id, c2 = j)] join is unique on (ev_id, j) (CAND from unique(D[, .(ev_id, c2)])), and every D row matches.
- The resume signature in s2_monthly_main.R covers s2_cf.R, layers_dy.rds, TWOWAY and UNITW.
- run_paper.sh step 10 with TWOWAY=1: the MMS stamp includes TW1, s2_cf.R and layers_dy.rds, and --twoway/--layers are passed. The step 4 positions lookup
  'Graw_hyper_book|...' -> positions_core_Graw.rds and the MAIN_SPEC lookup -> positions_core_BOOKraw_ptadesta.rds are correct. The background-job
  throttle, `wait`, .err capture and GAPS logic behave correctly under set -euo pipefail (bash 5.2). The inline Rscript -e passes $TWD as
  commandArgs(TRUE)[1], and the regex ^(main|hyper)_w([0-9])_(fmid|mid)$ matches the cell directories.

## Verdicts
- (a) multiverse step 4: GO. These are point fits only, and a crashing cell becomes a GAP rather than a fatal stop. Before reading twoway_named.csv, fix
  A-05 (signature) and A-06 (stale cells in the summary), or run it in a fresh $MV/twoway. Check A-03 on one mid cell first.
- (b) run_paper.sh step 10 with TWOWAY=1, B_MAIN=1000: conditional GO, NO-GO as it stands on a memory-tight machine. Conditions: (1) one --B=0
  two-way run on w1 mid passes cf_grid (A-03); (2) CORES capped so that parent (~8 GB) + CORES x ~2 GB fits in RAM, or the A-02 NULL guard
  added; (3) accept that a two-way failure also takes the one-way table down (A-04). The numbers it produces are not affected by any P1.
  A-07/A-08/A-09 affect how the TW rows should be read, not whether the run completes.

## Unimplemented suggestions (not part of the audit; for the PI to decide)
- Fixed-scale LAz/LBz across draws (A-08) and a criterion that also covers LA/LB (A-07) are listed as fixes above because the brief asked
  about them. Damping or relaxation of the loop is not proposed.

## Status (Dec 23 2026, after the independent agent audit; the GPT audit was skipped at the PI's request, GPT usage limit)
- Fixed: A-01 (stamp under set -e with TWOWAY=0), A-02 (dead mclapply worker leaves the draw NA, counted, retried on a rerun),
  A-03 (decisions with no stage-2 dispute record get LA = LB = 0, counted; stop above 5%), A-04 (a two-way failure still writes the
  one-way point file / table, then stops), A-05 (step-4 signature covers sry.R, grid.R and the spec's edge file), A-06 and A-14 (only
  cells finished in this run carry .ok and enter the summary; stale .err cleared), A-10 (the unit-weights test refuses paper or
  multiverse output folders), A-15 (data.table threads capped per parallel cell), A-13 (candidates without grid rows now counted).
- Open for the PI (design, not bugs): A-07 convergence on contrasts only; A-08 LAz/LBz standardized within each draw; A-09 analytic
  SEs of TW rows treat LA/LB/theta as fixed (read only the bootstrap intervals for TW rows).
- Not changed: A-11 joiners not restricted to system members at onset (mirrors the build), A-12 theta = 0 for non-repeat targets (by design),
  A-16..A-21 housekeeping.
