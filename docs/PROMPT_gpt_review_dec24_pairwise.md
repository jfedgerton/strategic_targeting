# GPT code review: monthly stage 2 in the multiverse, extreme-gap option, pairwise surface tests (Dec 24, 2026)

Repo: jfedgerton/strategic_targeting, branch `targeting-multiverse-wip`, the latest commit (the one that adds item 15's questions). Review only the files below. Report findings as JSON (id, file, line, severity, problem, failure scenario, fix). Do not propose new analyses.

## What changed
1. `R/lib/s2_cell.R`: `s2_monthly_design()` / `s2_monthly_fit()` / `mnl_avail_monthly()` hold the main model's monthly stage 2, moved unchanged from `R/s2_monthly_main.R` sections 2-3. `joint_fe_cell(..., MD=)` fits the joint and stage-2-alone models on it; `MD = NULL` keeps the old one-shot path for `R/main_table.R` and `R/s2_07_boot_cells.R`. `tie_terms()` now matches `mean_tie_*`.
2. `R/lib/s2_fit.R`: `fit_mnl(avail=)` (default the one-shot `mnl_avail`); the fit keeps dispute-summed scores, the inverse Hessian and the parameter scale.
3. `R/s2_monthly_main.R`: calls the library. Check: the point fit was reproduced exactly (172 quantities, max |diff| 0). A sweep cell on the main measure reproduces its stage 2 exactly.
4. `--gaps=raw|capped` in `R/s2_05_sweep.R`, `R/s1_stayout.R`, `R/s2_monthly_main.R` (`s1_cap_gaps`, `s2_cap_gaps`): caps at the 1st / 99th percentiles before squares and products. Stage 1: after the tie rule and options. Stage 2: after dispute drops. The main script refuses `--twoway=1` with capped gaps.
5. `R/lib/s2_pairwise.R` (new): within-model pair tests (coal-bil; B-A, O-A, O-B) and difference maps; cross-stage shape tests via minimum distance over c > 0 (4 df) with a stacked dispute-level covariance (coxph dfbeta + MNL score x Hinv). `pair_map` restores the caller's RNG state.
6. `run_multiverse.sh`: five-field lead1n configs (gaps), `A_lead1n_o-gapscapped`, staying-out capped config, hash of `s2_pairwise.R`. `R/consistency.R` option labels. `run_paper.sh` step 10 runs `R/fig_pairwise.R`.
7. `tests/test_pairwise.R` (new, passes).

## Added later on Dec 24 (same review; review the commit that adds this section)
8. `R/06_make_variants.R --variant=lead1n --targets=all|lowest`: an initiator with first-year events against several targets gets one decision per target, weight w / (n x k); its other first-year targets are removed from each decision's choice set. `lowest` reproduces the earlier dump exactly (checked). `R/lib/s2_cell.R s1_tie_rule` now picks a co-starter and keeps all its target decisions, splitting the dispute weight by k.
9. Strategic rivalry control (`add_rival_tm1`, peacesciencer `td_rivalries`, t - 1, rivalries still running in 2010 carried through 2014) in the stage-1 controls of the sweep, the main script and the staying-out model (`--rivalry=1` default; `0` is a one-at-a-time cell). It enters `dump$Z_cols`, so the target-FE fit behind theta includes it.
10. `mv_lib.sh`: the grid (dumps, lead1n and staying-out configurations, now seven and nine fields) shared by `run_multiverse.sh` and the coming Roar scripts. New one-at-a-time cells: no rivalry (`A_lead1n_o-norivalry`), lowest target (`A_lead1n_o-tgtlowest`, the `lead1ntl` dump). `R/consistency.R` option labels updated.
11. Labels: "bilateral" reads "single initiator" in figures and consistency labels; the code name `bil` is unchanged.

12. Main stage 1 is now the staying-out model (PI 2026-12-24). `R/s1_stayout.R`: strategic rivalry with the target (rival_tm1) as one shared control, as in the between-target model (an earlier version split it by mode and type; the PI reverted to a single control); dropped with --controls=none or --rivalry=0; iteration limit 60 -> 300 (the validity rule is otherwise unchanged).

Extra questions: does the 1/(n x k) weighting keep each dispute's total weight at most 1 under every tie rule? Is any choice set left with the initiator's other onset target? Does `controls=none` still drop the rivalry term? Do the seven-field configurations parse everywhere they are read?

## Added at the end of Dec 24 (paper results; opt-in, no sweep cell changes)
13. `R/s1_stayout.R --infl=1` writes `s1_stayout_influence.rds` (dfbeta summed by `clus`: dispute for war strata, `n<ccode>_<year>` for sampled no-war strata). `R/s2_monthly_main.R` writes `s2_influence.rds` (always) and, with `--save_design=1`, `s2_design_gaps.rds` (gaps to each side; `sA_` = gaps to side B, `sB_` = gaps to side A). `--goal_shift=terr` (point fit only) adds `sA_*_terr` / `sB_*_terr` to the A, O and B designs; terr_war = any stage-1 originator of the dispute with a GML territorial revisionist claim.
14. `R/paper_roles.R` (new): five role surfaces; within-stage pairs (staying-out coal-bil with its three-way V; B-A, O-A, O-B with the MNL V) and six cross-stage shape tests on the STAYING-OUT stage 1, joint covariance `stack_cov(I1, I2)`. Checks: coefficients equal `s1_stayout_coef.csv`; the stacked V11 block equals `s1_stayout_vcov_disp.csv`.
15. `R/paper_positions.R` (new): each role's chosen target or side ranked within its own choice set (share of the other options weaker / less central) and in absolute terms (capability ratio, share more central), territorial vs not; joiner options = every open (dispute, side) option of the same role for that state in the same calendar month (GML onset month, COW where GML lacks the dispute); 95% bootstrap over choices, seed 123.

Extra questions for 13-15: Is mixing the three-way V (within stage 1) with dispute-clustered influence (cross-stage) consistent, and does treating each no-war state-year as its own unit understate V11? Does `--goal_shift=terr` touch any non-opt-in path? Is the joiner option set (same calendar month) built correctly, and can the onset-month fallback misplace a dispute? Is the stage-1 rank computed against the right choice set after the 1/k change?

## Questions
- Is the minimum-distance shape test correct, including its boundary case (c_hat at the upper search limit, where T -> b2' V22^-1 b2)?
- Is the stacked covariance right: signs, scaling by `pscale`, disputes present in one fit only?
- Can `s2_cap_gaps` or `s1_cap_gaps` leave a stale derived column (role columns, sA_/sB_ terms, cO_ squares)?
- Does `joint_fe_cell` with `MD` still label tie terms, theta and counts correctly? Is any one-shot quantity still read in the monthly path?
- run_multiverse.sh: every `read -r` of a config has the right field count; folder names stay unique.

Known, not to report: `tests/test_s2_fit.R` check 5 fails at HEAD before these changes; `tests/test_s2_cell.R` needs a build folder argument.
