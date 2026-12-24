# GPT code review — lead1n frame, tie rules, staying-out cells (Dec 23, 2026)

Repo `jfedgerton/strategic_targeting`, branch `targeting-multiverse-wip`, commits `49ff187`, `270da7d`, `b5e09a5`, `3ac23a2` and the staying-out bootstrap commit (diff against `c0de711`).
Review the code only. Do not open or describe raw data files.

## What changed
1. `R/06_make_variants.R --variant=lead1n`. The stage-1 frame is the earliest-year COW originators of each dispute. Co-starters are each a decision with weight w/n_start.
2. `R/lib/s2_cell.R`:
   - `s1_tie_rule()` covers the rules each, avg, rand, lowest, strongest, weakest, central and isolated.
   - `s1_f45()` gives the surface tests.
   - `s2_surface_tests()` gives the stage-2 Wald blocks per option and the B − A tests.
   - `joint_fe_cell()` records the S1NF `int` rows, the S1NFW Wald rows (est = chi², se = df) and the S2W rows.
3. `R/s2_05_sweep.R` accepts lead1n dumps and takes `--tie` and `--tie_seed`. The rule is applied right after `s1_prepare`.
4. `R/s2_monthly_main.R` takes `--tie` and skips the F-02 side columns under `--tie=avg`.
5. `R/s1_stayout.R` (new) fits stage 1 with "no attack" as the reference:
   - state-years with no war are sampled at `--none_rate`, with WESML weights;
   - SEs are three-way clustered.
6. `R/s1_dyads.R` (new) builds the directed dyad-years, with controls at t−1 from peacesciencer 1.2.0.
7. `run_multiverse.sh`:
   - models A_lead1n, A_lead1n_avg and A_lead1n_rand (seeds 123–132);
   - step 4 on `MV_TW_FRAME` (default A_lead1n);
   - new step 5 (staying-out cells);
   - step 3 moved to the end.
8. `R/consistency.R` adds a surface block (`consistency_surface.csv`).

## Please check, in this order
1. **Weights.** Under every tie rule, each dispute's chosen weights sum to the same total as under `each`. One-per-dispute rules restore w·n_start. Under avg, no co-starter is counted twice in stage 1.
2. **avg gaps.** dM and dR come from the mean of exp(M) and exp(R) over the co-starters. Check that the role columns are rebuilt after this, and that no stale column survives.
3. **Wald rows.** No downstream code computes est/se on the S1NFW or S2W rows as if they were z statistics (`consistency.R`, `11_summarize.R`, `table_summary.R`). The B − A Wald uses the full stage-2 V, including the A–B covariance.
4. **Staying-out likelihood.** Check:
   - "none" strata hold all of a state-year's dyads in both types plus the reference;
   - WESML weights touch only the none strata;
   - sampling uses seed 123 and runs before any filter that depends on positions.
5. **Dyad builder.** Every control is at ty = yr − 1. `n10` counts distinct disputes with the pair's first year in [yr − 10, yr − 1]. Look for any leakage from year t.
6. **Step 5 in `run_multiverse.sh`.** Check:
   - the freshness stamp covers every input;
   - a failed cell leaves `.err` and no `.ok`;
   - the parallel loop cannot oversubscribe;
   - spec ids with `|` and `+` survive the `for` loop and the `;$NAMED;` match.
7. **Staying-out bootstrap** (`R/s1_stayout.R --B`, run in `run_paper.sh` step 10). It resamples initiator states, and a state drawn k times has its strata weighted k. Check:
   - that is equivalent to duplicating the strata under the Breslow likelihood, given that the weights are constant within each stratum;
   - draw 0 equals the point fit;
   - count vectors are drawn before `mclapply`, so results do not depend on cores;
   - each draw's Wald rows use that draw's own clustered V.
8. Anything that would make a multi-day run fail late (missing dump, mid/fmid mismatch, disk).

Return findings as JSON, `[{id, file, line, severity: blocker|major|minor, claim, evidence, fix}]`. Label anything you could not verify as a hypothesis.
