# GPT code review: monthly stage 2 in the multiverse, extreme-gap option, pairwise surface tests (Dec 24, 2026)

Repo: jfedgerton/strategic_targeting, branch `targeting-multiverse-wip`, the commit that adds this file. Review only the files below. Report findings as JSON (id, file, line, severity, problem, failure scenario, fix). Do not propose new analyses.

## What changed
1. `R/lib/s2_cell.R`: `s2_monthly_design()` / `s2_monthly_fit()` / `mnl_avail_monthly()` hold the main model's monthly stage 2, moved unchanged from `R/s2_monthly_main.R` sections 2-3. `joint_fe_cell(..., MD=)` fits the joint and stage-2-alone models on it; `MD = NULL` keeps the old one-shot path for `R/main_table.R` and `R/s2_07_boot_cells.R`. `tie_terms()` now matches `mean_tie_*`.
2. `R/lib/s2_fit.R`: `fit_mnl(avail=)` (default the one-shot `mnl_avail`); the fit keeps dispute-summed scores, the inverse Hessian and the parameter scale.
3. `R/s2_monthly_main.R`: calls the library. Check: the point fit was reproduced exactly (172 quantities, max |diff| 0). A sweep cell on the main measure reproduces its stage 2 exactly.
4. `--gaps=raw|capped` in `R/s2_05_sweep.R`, `R/s1_stayout.R`, `R/s2_monthly_main.R` (`s1_cap_gaps`, `s2_cap_gaps`): caps at the 1st / 99th percentiles before squares and products. Stage 1: after the tie rule and options. Stage 2: after dispute drops. The main script refuses `--twoway=1` with capped gaps.
5. `R/lib/s2_pairwise.R` (new): within-model pair tests (coal-bil; B-A, O-A, O-B) and difference maps; cross-stage shape tests via minimum distance over c > 0 (4 df) with a stacked dispute-level covariance (coxph dfbeta + MNL score x Hinv). `pair_map` restores the caller's RNG state.
6. `run_multiverse.sh`: five-field lead1n configs (gaps), `A_lead1n_o-gapscapped`, staying-out capped config, hash of `s2_pairwise.R`. `R/consistency.R` option labels. `run_paper.sh` step 10 runs `R/fig_pairwise.R`.
7. `tests/test_pairwise.R` (new, passes).

## Questions
- Is the minimum-distance shape test correct, including its boundary case (c_hat at the upper search limit, where T -> b2' V22^-1 b2)?
- Is the stacked covariance right: signs, scaling by `pscale`, disputes present in one fit only?
- Can `s2_cap_gaps` or `s1_cap_gaps` leave a stale derived column (role columns, sA_/sB_ terms, cO_ squares)?
- Does `joint_fe_cell` with `MD` still label tie terms, theta and counts correctly? Is any one-shot quantity still read in the monthly path?
- run_multiverse.sh: every `read -r` of a config has the right field count; folder names stay unique.

Known, not to report: `tests/test_s2_fit.R` check 5 fails at HEAD before these changes; `tests/test_s2_cell.R` needs a build folder argument.
