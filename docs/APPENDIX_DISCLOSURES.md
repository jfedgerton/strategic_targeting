# Appendix disclosures (collected 2026-11-24 from the code audits)

Items the appendix should state. Numbers are from the sandbox build on the main measure (fatal MIDs, window 1) and will be refreshed by the full run.

## Network measures
- Main measure: unweighted book measure (BOOKraw_ptadesta), 5 layers (IGO, ATOP defense, ATOP offense, DCA v2, DESTA PTA), mean / yearly max, log PageRank.
- PTA: DESTA treaty membership with actual withdrawers only; treaties entering force after 2014 excluded (196,196 linked dyad-years). This departs from the book build in 2014 until the book applies the same fix.
- IGO count comes from the dyadic COW layer; IGO cosine and hyperedge from the COW state-year file. The two sources differ in 3.8% of dyad-years (max 3 shared IGOs).
- PTA depth layer is built but not swept (PI decision 2026-11-24).
- Grid: 236 measures (raw 56, DCA v1 28, other alliances 56, four weighting schemes x 24). The 16 sy-scheme measures without IGO have constant positions in some stage-1 years and are skipped, so 220 measures per sample are fitted (440 cells).
- Weighted schemes: observed minus expected tie per layer (logit / PPML), positive part over the yearly max; sry = sender + receiver + year FE, sy = sender x year + receiver x year FE; geography = contiguity (1-2) or log capital distance.

## Timing and missing data
- All covariates and positions are measured at onset year - 1.
- Stage 2 build: 560 disputes -> 544 in the reference cohort. Rows removed: 1,262 (target not a state at t-1; 12 disputes), 455 (initiating side without CINC at t-1; 3 disputes), 414 (candidate not in the system at t-1), 142 (dispute window past 2014). Table: main_table_missingness.csv.
- Originator entry is available only to likely-tier candidates. A dispute whose observed originator is outside the likely tier is dropped and counted (PI 2026-11-25): none in fatal MIDs; one in all MIDs at window 1 (dispute 220, 1870, the US).
- Joint model: 33 disputes have no repeat target (every onset target chosen fewer than 2 times in stage 1), so no target trait; main-table columns (2) and (3) both use the remaining 511 disputes.
- Robustness: (2b) stage 2 alone on all 544 disputes; (3b) joint model with b = 0 for one-time targets; new-state cell using year t where t - 1 does not exist (stage 2 only; 560 disputes, 65,274 rows).

## Stage-2 ties
- Main design: ties to both sides per option (own side joined, opposing side fought); own-side-only ties reported as (3c). Net ties dropped (collinear with both ties).

## Permutation tests (run_paper step 8)
- 1,000 permutations per test, seed 123 + i, two-sided p against the permutation distribution: (1) relational gaps shuffled within stage-1 events; (2) ties to the attacker shuffled within disputes; (3) bbar shuffled across disputes; (4) target FE shuffled across repeat targets. Fatal MIDs all four; all MIDs tests 2-4.

## Inference
- Two-stage dispute-level Bayesian bootstrap (Exp(1) dispute weights scaled to mean 1; Rubin 1981), common draws across stage 1, stage 2 and the joint model; 95% percentile intervals; a quantity is reported only with >= 80% finite draws.
- Significance stars (PI 2026-12-11): two-sided percentile-bootstrap p = 2 x the smaller share of draws on either side of 0; * p < .10, ** p < .05, *** p < .01 (the same as the 90 / 95 / 99% percentile interval excluding 0). Tables show the 95% interval. The 1% level rests on few draws beyond 0 (about 20 at 1,939 draws, about 5 at 500), so it is approximate, especially in the 500-draw robustness columns. Before 2026-12-11 a single * meant p < .05.
- Error propagation through the joint model (PI 2026-11-27): each draw applies the same dispute weights to stage 1 and stage 2, refits the stage-1 target FE, re-centres and re-clips them (+-5) and rebuilds bbar before refitting stage 2, so theta's interval includes estimation error in the stage-1 target effects (generated regressor). Weights are strictly positive, so no repeat target drops out of a draw. Held fixed across draws (not propagated): the repeat-target set (targets chosen >= 2 times in the full sample; `REP` in `joint_fe_draw()`), the network positions and ties (measurement choice is covered by the grid), and the originator window. Suggested text: "The two-stage Bayesian bootstrap reweights disputes jointly across both stages, so the reported intervals for theta account for estimation error in the stage-1 target effects."
- Window 0 has no originator alternative; its O quantities are not estimated.
- theta reporting (PI 2026-11-24): main text = point estimate, 95% percentile interval and bootstrap median; appendix = bias-corrected (BC) percentile interval. theta's draws are attenuated toward 0 relative to the point estimate (bbar re-estimated in every draw), so BC shifts the interval away from 0; at 500 draws its outer bound can sit at the most extreme draw. BCa (acceleration) not computed. Output: main_table_theta.csv.
- Grid decision regressions: OLS of estimates / p-values on measurement choices, SEs clustered by measure; layer effects pool weighted and unweighted blocks.

## Leave-own-dispute-out check on bbar (R-003, R-006; run 2026-12-11, R/loo_theta.R, output_init/paper/loo_theta_v2 and loo_theta_v2b)
- Why: bbar for dispute d averages stage-1 target FE that are estimated partly from d's own target choices, so theta could pick up a mechanical link. The check rebuilds bbar for each dispute from a stage-1 fit that excludes d.
- Definition: d's events are all stage-1 events that list d among their source disputes (`dispnums`). 6 chosen events are linked to 6 disputes only through escalation rows; none of those 6 disputes is in the joint sample.
- Construction (FIX-ANCH, primary): one leave-out stage-1 fit per dispute (484 fits). The repeat-target set stays fixed at the full sample, as in the bootstrap. Leave-out FE are aligned to the full fit on the targets d does not touch, then centred and clipped to +-5 (the clip never binds). b = 0 only for a target with no remaining choices (1 target, in dispute 3058; see below). Alternative rule (REB-3B): rebuild the repeat set without d, and b = 0 for targets that lose repeat status, as in column (3b). Point estimates only.
- Groups among the 511: 457 informative, 27 lost_repeat (one of d's targets is a repeat target only through d's own choices), 27 with no stage-1 events (nothing to leave out). The lost_repeat disputes are kept on purpose: dropping them would select on the mechanism under test. Results are shown on all 511 and on the 457 informative disputes.
- Direction of the shift: leaving d out lowers bbar for 98.9% of informative disputes (mean -0.18; sd of bbar 0.96). This is expected, because removing a target's choices lowers its FE. Placebos test whether the shift matters for theta.
- Results (theta, 95% percentile interval, 488 of 500 draws; stars from the two-sided percentile-bootstrap p: * p < .10, ** p < .05, *** p < .01). With 488 draws a *** rests on at most 2 draws beyond 0, so read the 1% level as approximate:

  | | Full bbar, 511 | Leave-out, 511 | Full bbar, 457 | Leave-out, 457 | Paired change, 511 / 457 |
  |---|---|---|---|---|---|
  | A | -0.89 [-1.02, -0.22]*** | -0.82 [-0.89, -0.10]** | -0.94 [-1.11, -0.21]*** | -0.89 [-1.05, -0.11]*** | [-0.08, 0.38] / [-0.15, 0.33] |
  | B | -0.44 [-0.56, -0.06]** | -0.41 [-0.56, -0.01]** | -0.35 [-0.52, -0.01]** | -0.31 [-0.49, 0.03]* | [-0.25, 0.25] / [-0.11, 0.22] |
  | O | 0.46 [-0.16, 1.08] | -0.16 [-0.40, 0.26] | 0.05 [-0.33, 0.74] | -0.17 [-0.51, 0.32] | [-1.01, -0.05] / [-0.67, 0.10] |

  Bootstrap p: full 511 A .004, B .020, O .234; leave-out 511 A .025, B .041, O .611; full 457 A .004, B .037, O .775; leave-out 457 A .008, B .098, O .611.

  Alternative rule (REB-3B), point estimates on 511: A -0.85, B -0.34, O -0.08 (same signs as FIX-ANCH).
- Why O moves (red-team review 2026-12-11, review/redteam_O_theta.md; verified): the full-bbar O estimate rests on one dispute. Dispute 3058 has 6 originator outcomes and one target, and all 11 stage-1 choices of that target are 3058's own (own share 1). Its full bbar, 3.96, is the largest of the 511. Dropping 3058 from stage 2 with full bbar moves O from 0.46 to 0.001 (A -0.90, B -0.46: unchanged). The mechanical channel is specific to O: events dropped per dispute rise with the number of originator outcomes (about 1.1 per outcome) and not with A or B joins.
- Which comparison is clean: on the 511, both columns are distorted, the full column upward by 3058 and the leave-out column downward by the 27 lost_repeat disputes (all with own share >= 0.5; mean bbar -0.19 full vs -1.08 leave-out). The 457 informative disputes are the clean comparison. There the O change is not significant ([-0.67, 0.10]).
- Placebo (L4: 40 replications, each removing a matched non-own dispute's choices, seed 123 + rep; own change = leave-out 457 - full 457). A: own change 0.044, inside the band [0.031, 0.093]. B: 0.032, just below [0.035, 0.064] (less shift than the placebos). O: -0.211, outside [-0.045, -0.012]. The placebo is not used to attribute the O shift. It matches the count of removed choices exactly for only 45% of O disputes (97% of the others), and removes 1.7 choices on average against 2.8 own, which narrows the O band. A count-matched placebo also copies the count that carries the mechanical link. The unrelated-dispute placebo (L7) removes nothing from d's targets and is uninformative about this question.
- Reading: A and B theta stay negative and significant on 511 and are reported as robust (PI 2026-12-11). On the 457 informative disputes B is significant only at the 10% level (interval upper bound +0.03). O theta is not robust. Text: "O:theta is positive with the full-sample bbar only because of one dispute whose target-trait score is built entirely from its own originators' choices; without that dispute, or excluding the dispute's own choices, O:theta is near zero (F457 0.05; L457 -0.17; intervals include 0). We draw no inference about the target trait for originators." O has 70 outcomes in 32 disputes; 3 disputes (4283, 3058, 2208) hold 23 of them.
- Main construction (PI 2026-12-11): full bbar stays the main column, to keep the main table simple. Justification: own events do not rise with A or B joins, and dropping dispute 3058 leaves A and B unchanged, so the mechanical link does not reach the joining estimates. The leave-out column is added to the robustness table.
- Decision rules: the rules applied here (robustness plan, section 4) were written before the results but were labelled provisional and settled after them (PI 2026-12-11).
- Bootstrap centring (pre-existing, as in the main table): the draws sit 30-40% closer to 0 than the point estimates for A and B, so percentile and bias-corrected intervals differ.
- Inference: two-stage Bayesian bootstrap with the leave-out refits inside every draw, using the same 500 weight draws as the main table (seed 123). 12 draws fail at the full-sample stage-1 fit, the same 12 that fail for theta in the main table. The main table also loses draw 92, because its fit without target FE (not used for theta) fails there. A leave-out refit that fails is retried once (iteration limit 100, warm start). If it still fails, the dispute is dropped from both the full and leave-out columns of that draw: 7 disputes over 6 draws, at most 2 per draw (730 first-attempt failures, 723 rescued). The full-bbar column reproduces the main-table draws to 4e-15.
- Limits:
  - Disputes from related MIDs (narrow definition: same initiator-target pair within +-1 year): removing them too moves every theta by less than half a bootstrap SE (O on 511: -0.05 against a half-SE of 0.09), so they are not removed in the main check.
  - The repeat-target set is defined with d's own choices. This affects which targets count as repeat targets, not the value of b.
  - Network positions and ties are held fixed.

## Figures
- Gap units: material gap = log CINC share over its pooled scale; relational gap = log PageRank over the year's typical pairwise gap.
- Attack-plane axes are cut at the 1st / 99th percentile of each gap; captions report the share of points outside.
- F3 rates use only candidates for whom the option is available.

## AME
- Dropped (PI 2026-11-24). The paper uses the FE models with the two-stage dispute bootstrap; AME code stays in the repo but is not run.
