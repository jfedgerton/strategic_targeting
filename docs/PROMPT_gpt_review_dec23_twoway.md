# GPT code audit, Dec 23 2026: two-way anticipation loop in the main two-stage model

You are auditing one change to an R pipeline for a political-science paper. The paper studies how war initiators choose targets. Stage 1 is a
conditional logit over all candidate target states. Stage 2 is a monthly multinomial logit for third parties: stay out, join attacker A, join
target B, or co-originate O. The branch is `targeting-multiverse-wip` of jfedgerton/strategic_targeting. Audit code only. For each finding give
the file, the line, what breaks and a minimal fix.

## The model change
Until now the main model was one-way. Stage 1 gave each repeat target a fixed effect θ, and stage 2 used the mean θ of a side (bbar).
The new two-way loop also feeds stage 2 back into stage 1.
- For every stage-1 decision (initiator i, candidate target j), the stage-2 fit predicts onset-month joining by every system member k. It uses a
  counterfactual design with A = {i} and B = {j}.
- Stage 1 gets LA = log1p(Σ_k (pA + pO) cs_k / cs_i) and LB = log1p(Σ_k pB cs_k / cs_j), with cs = exp(M) at t − 1. Both are standardized (LAz, LBz).
- Stage 2 gets bbar = θ_j (0 when j is not a repeat target).
- The loop runs stage 1 → θ → stage 2 → LA/LB → stage 1, repeated until the coalition-minus-bilateral contrasts move less than 0.01, at most 10 rounds.
- Each bootstrap draw (Exp(1) dispute weights, seed 123) runs the same loop, warm-started from the point solution. A draw that does not
  converge is set to NA and counted, and the run stops if more than 10% fail.

## What changed (read these files in full)
1. `R/lib/s2_cf.R` (new) builds the counterfactual onset design. It should mirror `R/s2_01_build_riskset.R` exactly: t − 1 lookups, the strict
   aggregation, COW MID histories, polity2 ≥ 6, majors, the s2_tiers likely rule, the surface from PV / sM / sR, ties at year
   s2_mk_year(onset_lo) − 1, and s2_mask(0, W). It holds `cf_inputs`, `cf_build`, `cf_grid` (returns G, CS, n_na, n_nocap) and `cf_anticip`.
   `tests/test_s2_cf.R` checks it against the build's month-0 rows for disputes with one state on each side (earlier result: 525 disputes,
   59,770 rows, 38 terms, max |diff| 1.8e-15).
2. `R/s2_monthly_main.R`:
   - adds `--twoway`, `--layers` and the test-only `--unit_weights_test`;
   - recomputes the monthly ties from the spec's own edges, and asserts that they equal the build's when the build used the same measure;
   - adds `tw_fit()`, the point loop, the bootstrap loop, `twoway_convergence.csv` and `twoway_point_anticipation.rds`, plus TW:* rows in the tables.
3. `run_paper.sh` step 10: `TWOWAY` (default 1), the layers input, and stamp and log lines.
4. `run_multiverse.sh` step 4 (A_lead1_2way): two-way point fits (`--B=0`) for the two named measures × windows 0–6 × {fmid, mid},
   `MV_TW_PAR` cells at a time, then a summary in `summary/twoway_named.csv`.

## Results so far (test inputs, window 1, fatal MIDs)
- The point fit reproduces a standalone prototype exactly. It converged in 3 rounds: M 1.08, R −0.25, diagonal 1.77, LAz −0.58 (0.16),
  LBz −1.02 (0.43). The one-way values beside it are 1.12, −0.24 and 1.91.
- 8 of 59,851 candidates have no t − 1 capability share and get LA = LB = 0. 1,048 grid rows were dropped for a missing term.

## Check specifically
- **Fidelity of `s2_cf.R` to the build.** Look for anything that holds only for one-state sides: the tier rule, availability (is O allowed at
  onset?), ally-with-either-side, ties when j has no edges. Should candidates with no stage-2 rows get LA = LB = 0, or be dropped from stage 1?
- **LA/LB definitions.** Is the share weighting right (cs_k / cs_i versus cs_k / cs_j)? Should pO count toward A? Is standardizing within each
  draw (weighted rows only, unweighted mean/sd) right, or should it be weighted, or fixed at the point values?
- **The fixed point.** Is the convergence criterion (contrasts only) enough, or should LA/LB/bbar be checked too? Does the warm start bias
  draws toward the point solution? Can the loop cycle rather than converge? Is excluding non-converged draws a selection bias, and how should it
  be reported?
- **Inference.** Does the bootstrap carry the loop's uncertainty correctly? The counterfactual grid is fixed across draws and only the fits are
  reweighted. Are the analytic SEs of the TW rows meaningful, given that LA/LB are generated regressors?
- **Mechanics.** Memory (an 8.6M-row grid shared across mclapply forks), the resume signature (does it cover s2_cf.R and layers_dy.rds?),
  parallel cells in `run_multiverse.sh` step 4 (background jobs, `wait`, error capture into .err files, the GAPS reporting), `positions_core_`
  file lookup for the hyperedge spec (`Graw_hyper_book` → `positions_core_Graw.rds`?), and the summary regex.
- **Test switch.** Can `--unit_weights_test` leak into a real run? Is it in the signature?

## Output
A JSON list of findings: `{id: "G-04x", severity: "P1|P2|P3", file, line, issue, evidence, fix}`, starting at G-040. Then a GO / NO-GO for
(a) multiverse step 4 and (b) `run_paper.sh` step 10 with TWOWAY=1, B_MAIN=1000.
