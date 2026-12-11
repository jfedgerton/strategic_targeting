# Red team: leave-own-dispute-out result for O:theta (R-003)

- Branch `fix/2026-12-09-b`, 2026-12-11. Read-only review. Scratch check: `review/redteam_O_checks.R` (it rebuilds the boot weights with `boot_weights`, seed 123).
- Inputs: `output_init/paper/loo_theta_v2/{loo_theta.csv, loo_bbar.csv, loo_O_influence.csv, loo_placebo*.csv, loo_guard.txt}` and `output_init/paper/loo_theta_v2b/{loo_theta_boot.csv, loo_boot_draws.rds}`.

## Executive summary

- The most damaging problem: **the full-bbar O estimate of 0.46 comes from a single dispute, 3058.** If 3058 is dropped from stage 2 and the full bbar is kept, O:theta is 0.001 (`loo_O_influence.csv`). 3058 has 6 originator outcomes and one target, and all 11 stage-1 choices of that target are its own (own_share = 1). Its full bbar of 3.96 is the largest in the 511, and that value is built entirely from its own choices. In the leave-out fit, its bbar is the b = 0 fallback.
- So the paired difference on the 511 (CI [−1.01, −0.05]) mostly measures 3058. Across the boot draws, 3058's bootstrap weight correlates −0.64 with the difference and +0.63 with full511 O.
- The 511 leave-out column is also biased downward. REP is fixed on the full sample, so the 27 lost_repeat disputes keep targets that are "repeat" only because of their own choices. Their leave-out b averages −1.08, against −0.19 under the full bbar.
- The clean comparison is the 457 informative disputes. There, F457 O = 0.05 and L457 = −0.17. The paired difference is [−0.67, 0.10], and 89% of draws are negative.
- "Partly mechanical" is defensible only as a description of the 3058 artifact. The 457 evidence fits a small mechanical component but cannot separate it from zero. "Positive but imprecise with full bbar" overstates a number that rests on one dispute.

## Findings

| # | Severity | Category | Issue | Evidence | Verified or Hypothesis | Would it change conclusions? |
|---|----------|----------|-------|----------|------------------------|------------------------------|
| 1 | Fatal (for the O wording) | Influence / construction | Full-bbar O = 0.46 rests entirely on dispute 3058, whose bbar comes only from its own originators' choices. | `loo_O_influence.csv`: 3058 infl_O = 0.457 (O without 3058 = 0.0014). The next largest influence is 0.10. `loo_bbar.csv`: 3058 has n_O = 6, n_ev_dropped = 11, own_share = 1.0, bbar_full = 3.96, bbar_loo = 0 (unidentified). Boot: cor(w3058, full511 O) = 0.63; regressing full511 O on w3058 gives a slope of 0.21 (t = 17.8). | Verified | Yes. "Positive but imprecise" should become "near zero except for one self-defined dispute". |
| 2 | Major | Identification of the mechanism | Own stage-1 events are originator choices, so the count dropped is almost exactly 1 + n_O. Full bbar therefore contains the outcome count by construction. The channel is specific to O. | Regression on the 511: n_ev_dropped = 1.00 + 1.13·n_O (t = 30). The n_A (−0.0006) and n_B (0.025) coefficients are both null. cor(n_ev_dropped, n_O) = 0.81; cor(Δbbar, n_O) = −0.42. | Verified (that "orig" means co-originators beyond the primary initiator is a Hypothesis) | It supports the mechanical reading for O and the structural case for keeping full bbar for A and B (#7). |
| 3 | Major | Asymmetric artifact in L511 | FIX-ANCH keeps REP fixed on the full sample. Targets in REP only because of d's own choices (lost_repeat) are therefore selected to have few other choices, which biases their leave-out b down. Disputes with more co-originators are more likely to be in this group, giving a reverse mechanical link in the leave-out column. | All 27 lost_repeat disputes have own_share ≥ 0.5. Their mean bbar is −0.19 full and −1.08 leave-out. lost_repeat disputes with O: 1265 (−0.15 to −2.17), 3826 (−1.77 to −2.49), and 3058 (fallback 0). | Verified (the data pattern). That this is selection rather than true low attractiveness is a Hypothesis. | Yes. L511 is biased in both columns (full up via 3058, leave-out down via lost_repeat). Only the 457 contrast is clean. |
| 4 | Major | Inference | On the clean sample the shift is not distinguishable from zero. The 511 significance comes from composition. | `loo_theta_boot.csv`: paired diff 457 = [−0.674, 0.095]. Boot: 89% of draws below 0 on 457 and 99% on 511. The weight of 4339 (n_O = 4, own_share 0.5) correlates −0.39 with dO457. | Verified | "Partly mechanical" is direction-consistent on 457 but not established. |
| 5 | Major | Placebo validity | The L4 count match fails for the disputes that drive O. The placebo removes fewer choices from O disputes, which mechanically shrinks its O band. | `loo_placebo.csv` + `loo_bbar.csv`: exact match rate is 97% for non-O disputes and 45% for O disputes. Mean choices removed on Td for O disputes: own 2.76, placebo 1.69. 4283: own 14, placebo 1. 4339: own 5, placebo 1. Where matching works (non-O disputes), the mean bbar shift is −0.167 own vs −0.164 placebo, which is the same. | Verified | Yes. The "O outside band" result is confounded by the failed match. |
| 6 | Major | Placebo logic | Even with a perfect match, a count-matched placebo cannot separate "mechanical" from "information loss" for O. The mechanical channel is the count of own choices (≈ n_O), and the placebo copies that count. The band also reflects only the randomness of the matches, not sampling variation (band width about 0.03, against a paired boot CI width of about 0.77). L7 drops nothing on Td (mean Δbbar ≈ 0), so it is a no-change benchmark that flags any nonzero shift. | Placebo summary: L4 O band [−0.045, −0.012]. L7 mean Δbbar: 0.0002 (non-O disputes), 0.009 (O disputes). | Verified (numbers). The logic argument is reasoning. | Yes. Do not cite the placebo as attribution evidence for O. |
| 7 | Minor | A/B decision | Keeping full bbar for A and B is supported, but for a different reason than "A/B show no shift". Own events do not scale with n_A or n_B (#2), and 3058 barely moves A or B (L8: A −0.898 vs −0.893, B −0.460 vs −0.435). The A shift (+0.07 toward 0) is consistent with attenuation. | `loo_theta.csv`, `loo_O_influence.csv`, regression in #2 | Verified (attenuation as the cause is a Hypothesis) | No for the decision. The wording of the justification should change. |
| 8 | Major | Bootstrap validity (affects A/B claims) | Boot medians for A and B sit 30–40% closer to zero than the point estimates. Percentile and BC intervals disagree sharply. For B loo511, the BC interval [−0.84, −0.27] excludes the boot median (−0.25). B loo457 percentile [−0.49, 0.02] includes 0, and full457 B is [−0.51, −0.01]. | `loo_theta_boot.csv` | Verified (numbers). Hypothesis on cause: stage-1 re-estimation adds generated-regressor noise each draw, so the draws are attenuated relative to the point estimate. | Possibly. "A and B keep significance" holds under percentile on 511 only. B is borderline. |
| 9 | Minor | Rule application | Under §4, B's own Δ on 457 (+0.0324) lies just **below** the L4 band [0.0348, 0.0642]: outside, but on the side opposite a mechanical component. A literal reading of §4 leaves B unclassified. | Computed from `loo_theta.csv` and `loo_placebo_theta.csv` | Verified | No, but it should be disclosed so the "A and B inside their bands" statement is not wrong. |
| 10 | Minor | Alternative explanations ruled out | Anchoring: the L3 level shift on O is 0.002. Clipping: 0 binding clips in the leave-out column, and the largest full |bbar| is 3.96 < 5. The b = 0 fallback touches only 3058, and it acts through the full column (#1), not through the leave-out. | `loo_guard.txt`. `loo_bbar.csv`: 499 of 511 disputes have one repeat target, so bbar = b. | Verified, except target-level clipping in the 12 two-target disputes, which was not checked | No |
| 11 | Major | Effective sample | O is identified from 70 outcomes in 32 disputes. Three disputes hold 23 of them (4283: 11, 3058: 6, 2208: 6). Co-originators in a dispute are not independent draws. | `loo_bbar.csv` table of n_O | Verified | Supports "no inference for originators". A referee will ask why O is in the table at all. |
| 12 | Minor | Forking paths | The §4 rules say "provisional ... to be revised after results". The chosen wording equals the expected-case text, but the attribution relies on the placebo flagged in #5–6. | `review/robustness_plan_loo.md` §4 header | Verified | Disclose. |

## Answers to the five questions

1. **Is "partly mechanical" the right interpretation?** Only in a narrow sense. The 511 shift is mostly dispute 3058: its bbar is self-generated, and its leave-out value is the fallback. The rest comes from lost_repeat disputes, whose leave-out b are biased down by fixing REP on the full sample. On the 457, the shift (−0.21) has the mechanical sign and the mechanism is structural (#2), but it is not significant. Anchoring and clipping are ruled out (#10).
2. **Is the placebo band a fair comparison for O?** No. The match fails on O disputes (#5). By design it copies the count that carries the mechanical link (#6), and its band ignores sampling variation.
3. **Does the reversal undermine keeping full bbar for A and B?** No. Own events do not scale with n_A or n_B, and 3058 is not influential for A or B. Base the justification on that, not on the placebo. The separate bootstrap-centring issue (#8) does weaken the A and B significance claims, especially B on the 457.
4. **Is the wording overclaiming or underclaiming?** "Positive but imprecise with full bbar" overclaims, because it is one dispute. "Partly mechanical" overclaims as a general statement and is accurate only for 3058. "No inference for originators" is right.
   Suggested wording (for the user to edit): "O:theta is positive with the full-sample bbar only because of one dispute whose target-trait score is built entirely from its own originators' choices. Without that dispute, or when the dispute's own choices are excluded, O:theta is near zero (F457 0.05; L457 −0.17; intervals include 0). We draw no inference about originators."
5. **What else would a referee ask?** (a) Why REP counts several originators of the same dispute as "repeat" (#13 below). (b) Bootstrap centring and the percentile vs BC choice (#8). (c) Why O is estimated at all with 32 informative disputes (#11). (d) A 457-only robustness column. (e) Stage-1 convergence fragility: 730 first-attempt failures over 488 draws, all but 7 rescued by warm-start retries (`loo_guard_boot.txt`).

## Arbitrary decisions inventory

| Decision | Location | Value | Justified? | Sensitivity range |
|----------|----------|-------|------------|-------------------|
| REP threshold counts choices, not distinct disputes | `R/loo_theta.R` setup (REP from `table(CH$c2) >= 2`); `R/lib/s2_cell.R:192` | ≥ 2 choices | No (multiple originators of one dispute count separately) | ≥ 2 distinct disputes |
| b fallback for a target with 0 remaining choices | `fixanch_b`, `R/loo_theta.R` | 0 | Plan §2.1, yes, but arbitrary | Drop the dispute |
| REP fixed at the full sample in the leave-out | Plan §2.1, decision 1 | Fixed | Yes (it mirrors the bootstrap) | REB-3B (already L511a) |
| Clip | `clip5` | ±5 | Not binding here | n/a |
| L4 match criterion | `l4_candidates` / `placebo_matches` | Nearest count of Td choices, ties random | Partly. It fails for large counts | Exact match only, or ratio |
| Placebo band | Plan §4 | 5th–95th of 40 reps | No sampling uncertainty | Use the boot paired diff |
| Interval type | Plan §4 | Percentile | No discussion vs BC | Report both |

## Questions for the author

- Is "orig" the co-originator outcome (beyond the primary initiator)? The intercept of 1 event at n_O = 0 suggests so.
- Which interval (percentile or BC) does the main table report? Why do boot medians shrink 30–40% toward 0 for A and B?
- Is 3058 a known coding case (a multilateral MID with 6 co-originators against one target never chosen elsewhere)? Is its event coding correct?
- Should co-originators of the same dispute count toward REP in the main construction?

## Unimplemented suggestions (user decides)

1. (#13) Main-spec sensitivity: define REP as chosen in ≥ 2 distinct disputes. This removes 3058 (own_share = 1) and possibly other lost_repeat disputes.
2. Report F457 and L457 alongside F511 and L511, and treat 457 as the clean leave-out contrast.
3. Report the main O with and without 3058 (L8 already has the value).
4. If the placebo is kept: an exact-count L4 restricted to O disputes, or drop the placebo from the O attribution.
5. Investigate the bootstrap centring for A and B before relying on the percentile intervals.
