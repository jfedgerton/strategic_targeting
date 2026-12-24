# GPT code review — lead1n frame, tie rules, staying-out cells, decision grid (Dec 23–24, 2026)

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

## Dec 24 additions (after an independent Fable audit)
These follow the Fable audit findings F02–F16.
1. `R/lib/s2_cell.R`:
   - `s1_vc1w` gives dispute-clustered SEs.
   - `s1_options` applies the co-starter weight (1n, or unit = every decision weight 1) and dropped disputes.
   - `joint_fe_cell` adds S1NFD / S1NFDW rows (dispute SEs) and S1NFB / S1NFDB rows (every surface coefficient).
2. `R/s2_05_sweep.R` takes `--costart_weight`, `--drop_disp` (dropped from both stages) and `--controls=full|none`, and records the options in each cell.
3. `R/s1_stayout.R`, rewritten:
   - war strata use the main frame's own choice sets;
   - the no-war pool is fixed before any option, excludes onset-dump state-years, and requires system membership at t and no continuing MID;
   - the fit is refused on convergence warnings;
   - both SE types are reported;
   - the bootstrap resamples disputes for war strata and states for no-war strata.
4. `R/s1_dyads.R`: prior MIDs now use the main model's window, [t−14, t−5], which matches the dump exactly. It also adds eligibility columns.
5. `run_multiverse.sh`:
   - three tiers (main, decision, one-at-a-time) for both model sets;
   - stamps hash every build file;
   - the summary reads only the cells visited this run;
   - no bash-4 features (macOS bash 3.2).
6. `R/consistency.R`: the surface block is rebuilt by model set × tier × option × SE type, the whole-surface test is added, and the family labels are fixed.

Check especially:
- (a) That no option changes the no-war sample.
- (b) That `--drop_disp` reaches stage 2 through `DROPD`.
- (c) The bash quoting of `tie|weight|drop|controls` configurations and spec ids.
- (d) That consistency.R scores Wald rows on p and contrasts on z under each SE type.

## Dec 24, later (after your G-040 to G-045 review)
Fixes: `9682d28` (G-040 to G-045) and `68b5a6c` (it repairs a regression in `9682d28` where a comment swallowed two sprintf arguments in `s2_05_sweep.R`). New since then:
1. Dispute + target two-way SEs (`s1_vc_dt`): sweep stages S1NFC and S1NFCW, and the staying-out columns `se_dt` and `p_dt`. Three-way SEs stay the main inference.
2. Stage-2-only model set: S2ALONE in the lead1n main tier and the drop-31 cells, with S2ALONEW surface tests.
3. `leadseq` frame (`R/06_make_variants.R`):
   - every COW originator is a stage-1 decision, weighted 1/(E + m);
   - E = initiating-side states already on the side, m = states entering the same month, from the stage-2 classification;
   - `A_leadseq` runs in both model sets.
4. The staying-out bootstrap is off by default (`B_SO=0`). The staying-out model shares stage 2 with the between-target model.

Check especially:
- (a) That `leadseq`'s E and m count the same initiating-side states as `leadentry`.
- (b) That the S2ALONEW rows cannot be confused with S2W downstream.
- (c) The `A_leadseq` build condition in step 1 and its dump check in step 5.
