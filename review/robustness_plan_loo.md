# Robustness plan: revised leave-own-dispute-out (loo) check for theta

- Drafted 2026-12-09 by the `robustness-planner` agent (read-only; no code changed, nothing run). Saved here by the orchestrating session.
- Inputs: `review/findings.md` (R-001 to R-006, C-002), `review/fix_impact.md`, `R/loo_theta.R`, `R/lib/s2_cell.R`, `R/main_table.R`, `R/05_dump_events.R`, `R/09_influence.R`, `docs/APPENDIX_DISCLOSURES.md`, and the scratch checks `check_R001_R003.R` and `redteam/chk3.R`.
- Status: **all six decisions taken by the user on 2026-12-09 (§7).** Nothing in here has been run.

## 0. Facts this plan rests on (verified 2026-12-09, w1 fatal-MID sample)
- **Main pipeline b rule:** a target chosen fewer than 2 times in stage 1 (a non-repeat target) has b **missing**. bbar is the mean of b over the dispute's repeat targets (`na.rm`). The 33 disputes with no repeat target are dropped, leaving 511 of 544. Robustness column 3b instead sets b = 0 (the centred mean) for one-time or unchosen targets, keeping all 544. b is centred on the repeat-target mean and clipped to ±5.
- **The multiverse confirms theta is robust for joining but not for initiation.** This is in the main sample only, uses naive cell SEs, and every spec uses the full bbar:

| Sample (measures) | A:theta (join attacker) | B:theta (join target) | O:theta (initiation) |
|---|---|---|---|
| Fatal MIDs, main (219) | median −0.88; negative and significant in 100% | median −0.41; negative and significant in 100% | median +0.38; positive in 100%, significant in 0% |
| All MIDs (220) | median −0.07; significant in 0% | median −0.04; significant in 0% | median +0.45; significant in 0% |

- **The multiverse never varies how bbar is built**, so it cannot address R-003.
- Main-table bootstrap (2000 draws): A −0.89 [−1.02, −0.17]\*, B −0.44 [−0.61, −0.05]\*, O 0.46 [−0.14, 1.11] (not significant).
- **Paper priorities (user, 2026-12-09):** the claims centre on bilateral vs coalition conflict and on who joins, by states' material and relational positions. Theta is secondary. O:theta should be reported honestly, not rescued.

## 1. Summary
1. **The downward shift in bbar is expected and does not by itself show bias.** In a target-FE logit fit on chosen rows, removing any event where target t was chosen lowers t's FE. So the 98.9% downward shift (R-003) would also appear if we removed another dispute's choices of the same target. Whether the shift contaminates theta depends on whether d's own choices track d's stage-2 outcomes. The matched placebo leave-out (L4) separates the two. It is the check most likely to change the wording on O, and possibly on A and B.
2. **Two other checks decide the reporting.**
   - L5 (two-stage bootstrap of the loo column) decides whether A and B stay significant under loo bbar.
   - L2 run on the 457 informative disputes shows whether the O collapse survives without any fallback rule.
3. **Primary rule:** keep the full-sample repeat set REP fixed, as the bootstrap already does. Estimate d's targets' b from the leave-out fit only, anchored to the full fit on targets d does not touch. Use b = 0 only when a target has no remaining choices. **Alternative:** the existing 3b rule (rebuild REP, lost targets get 0, per-refit centring), which is the scratch prototype.
4. **Bootstrap:** B = 500, reusing the first 500 main-table weights (prefix-stable, so the same draws as columns 3b and 3c). About 31 h on 16 local cores, with an interim read at B = 200 (about 12 h). Seed 123 throughout.
5. **R-005** starts with a counting check. **R-004** gets a conflict-cluster leave-out at point-estimate level, bootstrapped only if it moves a conclusion. **C-002** becomes three assertions that can actually fail.

## 2. Design

### 2.1 The b rule for dispute d (primary: "FIX-ANCH")
**Notation**
- T_d: d's onset targets (`B$TS[dispnum == d]`).
- REP: targets chosen at least twice in the full stage-1 data. This is the main pipeline's set, held fixed as in `joint_fe_draw()`.
- D_-d: D minus every event whose `dispnums` contains d. After L0, also drop events tied to d only through escalation rows, if L0 finds any.

**Steps**
1. Refit `s1_fit_fe(D_-d)` to get the raw target FE e_t. Their level depends on the reference target.
2. **Anchor set:** A_d = REP minus T_d, minus any target that had a chosen event dropped from D_-d. Keep only targets with finite e_t.
3. **Anchor alignment:** b_loo,t = e_t − mean_{A_d}(e) + mean_{A_d}(b\*_full), then clip to ±5. Here b\*_full is the full-fit FE, centred on the REP mean but not yet clipped. This puts the loo FE on the main b scale. Removing d then moves only the targets d touches, with no d-specific level shift from re-centring.
4. **Targets in T_d ∩ REP:**
   - If the target still has at least 1 chosen event in D_-d, b_t = b_loo,t. This is identified, because the target stays in `tgb` and appears unchosen in other events' rows.
   - If it has 0 remaining choices, its FE is unidentified (the exact limit is −Inf). Set b_t = 0 and flag it as `unidentified`.
   - Targets not in REP stay missing, as in the main rule. In the 544 version they get 0, as in 3b.
5. bbar_loo(d) = mean of b_t over T_d ∩ REP (`na.rm`).

**Why this is primary**
- It matches the bootstrap convention (REP held fixed; APPENDIX_DISCLOSURES l.28), so the loo bootstrap is internally consistent.
- It uses other disputes' information instead of discarding it.
- The fallback depends on d's own share only in the zero-remaining case, and that case is counted.

**Cost:** for the 25 targets chosen exactly twice, b comes from a single remaining choice. That is noisy (attenuation), and the ±5 clip will bind more often. Count the clips that bind.

**Rejected: shrinking the full-sample b toward 0.** b_full contains d's own choices, so this reintroduces the link under test whatever the shrinkage weight.

### 2.2 Alternative rule ("REB-3B", the prototype)
- Rebuild the repeat set on D_-d.
- A target that loses repeat status gets b = 0.
- Centre per refit on the leave-out repeat-target mean, as in `check_R001_R003.R`.

This is consistent with main-table column 3b. **Weakness:** b = 0 is assigned exactly where d supplied at least half of the target's choices, so the fallback value is tied to own share. In the 27 lost-repeat disputes this turns the selection into a value.

**Centring diagnostic:** also compute REB-3B with anchor alignment (`bbar_loo_reb3b_anch`). On the 457, per-refit minus anchored REB-3B is the level-shift component the red team flagged. FIX-ANCH and anchored REB-3B are identical on the 457, apart from disputes with a second lost target, which are counted.

### 2.3 Groups (reported diagnostics, defined from the full fit and REP before results)

| Group | Definition | Expected n (w1 fmid) |
|---|---|---|
| `no_s1_events` | d is in no event's `dispnums`, and has no escalation-only events (L0) | 27 |
| `lost_repeat` | at least one t in T_d ∩ REP has fewer than 2 chosen events in D_-d | 27, plus any informative dispute that loses a second target (report) |
| `informative` | at least 1 event dropped, and no target in T_d ∩ REP loses repeat status | 457 |
| `unidentified` (subflag of `lost_repeat`) | at least one t in T_d ∩ REP has 0 chosen events in D_-d, so FIX-ANCH falls back to 0 | report (likely ≤ 2 targets) |

### 2.4 Comparisons
All joint stage-2 fits use `S2_REF_DESIGN` + bbar, exactly as in `joint_fe_cell`.

| Row | Sample | bbar | Purpose |
|---|---|---|---|
| F511 | 511 | full | Main estimate. Sanity check: must reproduce A −0.893, B −0.435, O 0.459. |
| L511 | 511 | FIX-ANCH loo | Primary check, no exclusions. |
| L511a | 511 | REB-3B loo | Alternative rule (prototype: A −0.846, B −0.344, O −0.078). |
| F457 | 457 informative | full | Clean comparison, where the fallback plays no role. |
| L457 | 457 informative | loo (FIX-ANCH = anchored REB-3B) | Clean comparison. |
| L457pc | 457 | REB-3B, per-refit centring | Level-shift diagnostic. |
| F544 / L544 | 544 | 3b full / FIX-ANCH loo with 3b fill | Consistency with column 3b (point estimates only, unless bootstrapped). |
| F27 / L27 | lost_repeat only | — | Descriptives only (n_O = 10); no model fit. |

### 2.5 Outputs
Proposed folder: `output_init/paper/loo_theta/` (review copy in `review/post_fix_outputs/loo_theta_v2/`).

- **`loo_bbar.csv`**, one row per dispute: `dispnum, group, n_ev_dropped, n_ev_expected_src, n_ev_escal_only, n_targets, n_targets_rep, n_targets_lost, n_targets_unident, n_clipped, own_share, n_O, n_A, n_B, bbar_full, bbar_loo_fixanch, bbar_loo_reb3b, bbar_loo_reb3b_anch, bbar_loo_reb3b_pc, bbar_loo_cluster, err`
- **`loo_theta.csv`**: `row, sample, bbar_rule, quantity (A/B/O:theta, B/O:ties_to_attacker), est, se_naive, n_disputes, n_rows, n_O`
- **`loo_placebo.csv`**: `rep, dispnum, placebo_disp, n_ev_dropped, n_choices_on_Td_dropped, bbar_placebo`
- **`loo_placebo_theta.csv`**: `rep, quantity, est`
- **`loo_boot_draws.rds`**, one row per draw: `draw, quantity × {full511, loo511, full457, loo457}, n_refit_fail`. Checkpointed every 10 draws.
- **`loo_theta_boot.csv`**: `column, sample, quantity, est, boot_median, pct_lo, pct_hi, bc_lo, bc_hi, diff_lo, diff_hi (paired loo − full), n_draws, n_fail`
- **`loo_guard.txt`**: results of the C-002 assertions.

## 3. Checks

| ID | What | Addresses | Spec (details in the Appendix) | Cost (local, 16 cores) | Decision needed? |
|---|---|---|---|---|---|
| **L0** (Must) | Escalation-row count | R-005 | Count chosen stage-1 events where some joint-sample dispute appears only in escalation rows of events.rds, not in `dispnums`. Failure: any such event affects any of the 511, so add those links to d's drop set. | <5 min | N |
| **L1** (Must) | Rewrite the guard | C-002 | Three assertions that can fail (A1). | trivial | Y: stop or warn when the zero-drop share exceeds 10% (recommend stop) |
| **L2** (Must) | Primary loo, point estimates on 511, 457 and 544 | R-001, R-002, R-003 | FIX-ANCH, one refit per dispute that drops events, naive SEs, the rows in §2.4. Failure: F511 does not reproduce the main fit (stop), or more than 5% of refits error. | ~5 min | Y: confirm FIX-ANCH as primary (vs REB-3B) |
| **L3** (Must) | Alternative rule plus centring diagnostic | R-001; red-team centring point | REB-3B per-refit and anchored; compare L457pc with L457. Failure (anchoring is not harmless): the level-shift component moves any theta by more than 0.25 × its full-bbar bootstrap SE. | ~5 min (same pass as L2) | N |
| **L4** (Must) | Matched placebo leave-out | R-003 (attenuation vs mechanical link) | 40 reps, seed 123. For each informative d, drop another dispute d' that chose d's targets, matched on the number of choices removed (A2). Compare the own-loo Δθ with the placebo Δθ distribution on the 457. | ~2.5 h | N |
| **L5** (Must) | Two-stage bootstrap of the loo column | R-003; inference for (c) | `joint_fe_draw` logic with loo bbar inside each draw (A3). First 500 `boot_weights` draws; paired loo − full differences; on 511 and 457. | ~31 h for B = 500 (12 h for B = 200) | Y: B = 500 (recommended) or 200 |
| **L6** (Should) | Conflict-cluster leave-out | R-004 | Also drop sibling-MID events (A4). Point estimates for FIX-ANCH on 511 and 457. Failure: any theta moves by more than 0.5 × its L5 bootstrap SE versus L511, or O changes sign versus L511; then bootstrap L6 too. | ~5 min | Y: narrow (same initiator-target pair ±1 yr, recommended) or broad (any dispute sharing a target ±1 yr) |
| **L7** (Should) | Unrelated placebo | level artifact | 20 reps. Drop a random dispute matched on n_ev_dropped that has no choices on T_d. Failure: the mean bbar shift on the 457 falls outside ±0.02, or theta moves by more than 0.1 SE. | ~1 h | N |
| **L8** (Should) | Which disputes drive O:theta | R-002 | Stage-2-only leave-one-dispute-out of O:theta, with full bbar fixed (511 refits). Report the share of the full-minus-loo O gap carried by the 27 lost_repeat disputes and the 6 sibling-MID originator rows. | ~10 min | N |
| **L9** (Must) | Disclosures | R-006 | Text from §5, filled in from the L0–L5 results. | docs | Y: approve the wording after results |
| Opt-1 | Cross-fitting | cheap 2000-draw alternative; R-004 | K = 10 folds of conflict clusters (seed 123, 5 fold splits); bbar from fits that exclude the fold. More attenuation than loo. | ~3 h including 2000 draws | Y, if L5 is too slow |
| Opt-2 | Multiverse subset with loo bbar | the multiverse cannot address R-003 | 20 measures drawn with seed 123; L2 point estimates per measure; share where A and B are negative and significant (naive SE). | ~2 h | N |
| Opt-3 | Rerun permutation test 3 on loo bbar | a null that respects disputes | bbar shuffled across disputes, 1000 permutations, seed 123 + i. Statistic θ_A, θ_B, θ_O; two-sided p. Failure: p > 0.05 for A or B. | ~1 h (stage 2 only) | N |
| Opt-4 | Information-loss curve | attenuation benchmark | Randomly delete a share q ∈ {0, .1, …, .5} of other disputes' choices on T_d (seed 123, 10 reps each) and trace θ(q). | ~4 h | N |
| Opt-5 | All-MID sample loo | completeness | L2 on the all-MID build. Low value, since nothing is significant in that sample. | ~10 min | N |

That makes 7 Must checks: L0, L1, L2, L3, L4, L5 and L9.

### Appendix: detailed procedures
**A1. Guards (resolves C-002).** Replace `nrow(Dd) < nrow(D) || !any(h)` with three assertions:
- **(i) Cross-source count.** For every d, `n_ev_dropped` must equal the count from `events.rds`: non-escalation rows whose `dispnums` contain d, plus escalation-only links if L0 adopts them, matched on (initiator, target, year). Stop on any mismatch. This is the guard that can actually fail, because it catches key mismatches.
- **(ii) Zero-drop implies no originator outcome.** Every dispute with n_O > 0 (y == "orig" in X) must have n_ev_dropped > 0, because a promoted originator is a stage-1 choice. Stop otherwise.
  - Separately, stop if the zero-drop share exceeds 10% of the joint sample (it is 27/511 = 5.3% now).
  - For zero-drop disputes, skip the refit and set bbar_loo = bbar_full by definition.
- **(iii) Informative disputes must move.** For every informative d whose dropped events include a choice of some t in T_d ∩ REP, require |bbar_loo − bbar_full| > 1e-8. List any exceptions, and stop if there are more than 2. An exception means the drop never reached the fit.

**A2. Matched placebo (L4).**
- Restrict to the 457 informative disputes.
- For each d, the candidate placebos are every d' ≠ d such that:
  - d' has at least 1 chosen event on a target in T_d;
  - d' is not in d's conflict cluster (the narrow definition in A4);
  - d' never appears in an event's `dispnums` together with d.
- Pick the d' whose number of chosen events on T_d is closest to d's own count. Break ties at random with `set.seed(123 + rep)`.
- Put d's own events back, drop d''s events, refit, apply FIX-ANCH alignment, and compute bbar_placebo(d).
- Fit stage 2 on the 457 and record Δθ_placebo = θ_placebo − θ_F457. Repeat for 40 reps.
- Report the matching quality: the share of d with an exact match on choices removed, and the mean absolute difference.
- If no d' exists for some d, report it and keep d at full bbar in that rep. Few cases are expected, because "informative" implies at least 2 other choices.

**A3. Bootstrap (L5).** For each draw m (the first 500 of `boot_weights(disp_all, NB)`):
1. Reweight D with w × m. Do the full weighted stage-1 fit once per draw, as in `joint_fe_draw`, to get the draw's b\*_full.
2. For each dispute that drops events, refit on D_-d with weights w × m. Apply FIX-ANCH alignment to that draw's b\*_full and the fixed REP.
3. Assemble bbar_loo.
4. Fit stage 2 with row weights m, on 511 and on 457.
5. In the same draw, also fit full-bbar stage 2 on the 457. The full-511 quantities can come from the matching main-table draws or be recomputed.

Then:
- **Paired differences:** loo − full per draw gives an interval for the shift that accounts for sampling noise.
- **Failures:** if any refit in a draw fails, the whole draw counts as a numerical failure. Report the failure rate. The existing rule of at least 80% finite draws applies.
- **Parallelism:** parallelise over disputes within a draw (the existing mclapply pattern) on 16 cores, leaving 2 free. Checkpoint every 10 draws and allow resume. The weights are prefix-stable, so B = 200 can later be extended to 500.
- **Cost:** 4.7 min × 14 cores / 544 refits ≈ 7.3 core-seconds per refit. About 485 refits per draw is about 59 core-minutes, or about 3.7 min on 16 cores. So B = 200 takes about 12 h and B = 500 about 31 h.
- **Pilot:** run 16 draws first (about 1 h) to confirm the per-draw time, worker memory and failure rate.
- **Optional speed-up:** warm-start each refit from the draw's full-fit coefficients. First verify on 5 disputes that warm and cold starts agree to 1e-6.

**A4. Conflict cluster (L6).**
- **Narrow (recommended):** add to d's drop set every chosen event (c1, c2, yr) for which some stage-2 participant of d (A, B or orig) has c1 = participant, c2 ∈ T_d and |yr − onset_year_d| ≤ 1. This matches the red-team definition in chk3.R (210 events, 147 disputes).
- **Broad:** drop all events of any dispute e that shares a target with d and has its onset within ±1 year.
- Recompute the groups either way, since more targets will lose repeat status.

**Standing-practice items**
- **Permutation:** covered by Opt-3, which treats disputes as the exchangeable unit.
- **Measurement-error injection:** L4 and Opt-4 are the relevant versions. The plausible "error" here is own-choice contamination of bbar, which the placebo targets directly. Opt-4 gives a tipping curve for information loss.
- **stressTestR:** not a good primary tool here. The lever is a discrete construction choice (fallback rule, centring, cluster definition), not a continuous parameter. The one continuous lever is a mixing weight λ between b_loo,single and 0 for lost targets. It can be swept over [0, 1] in steps of 0.1 as an optional point-estimate exercise (deterministic, so no seed is needed).

## 4. Pre-stated decision rules (PROVISIONAL: documented before results, not a pre-commitment; to be revised by the user after results, see §7)
**Notation**
- Δθ_own = θ_L457 − θ_F457.
- Placebo band: the central 90% (5th–95th percentile) of the 40 Δθ_placebo values.
- Interval: the 95% percentile interval from L5.

**A and B (joining; the current text says theta is negative and robust)**
- **Keep "robust"** if L511 has the same sign and an interval that excludes 0, and L457 has the same sign with |θ_L457| ≥ 0.5 |θ_F457|.
- **Soften** to "negative; significance depends on whether bbar includes the dispute's own choices" if L511 keeps the sign but its interval includes 0.
- **Remove the robustness claim** and report the sensitivity if the sign flips in L511 or L457.

**O (initiation)**
- **Expected case:** the L511 interval includes 0. Text: "O:theta is positive but imprecise with the full-sample bbar and near zero or negative when the dispute's own choices are excluded; we draw no inference about the target trait for originators."
- **If the L511 interval excludes 0 with a negative sign:** report a sign reversal that depends on construction, in the appendix only, with no substantive claim.

**Attribution (applies to A, B and O)**
- If Δθ_own falls outside the placebo band, in the direction of removing an upward own-choice component: "the full-bbar estimate is partly mechanical (the dispute's own choices)".
- If it falls inside the band: "the change reflects information loss in bbar (attenuation), not a mechanical link".

**Main construction (R-003)**
- **Mechanical link found for A or B:** switch the main bbar to loo (FIX-ANCH), report full bbar as the robustness column, and redo the A/B theta text under the rules above. Flag this to the user before editing the paper.
- **Mechanical link found for O only:** keep full bbar as main, since A and B are unaffected. Add the loo column to the robustness table and use the O text above with the "partly mechanical" wording.
- **No link found for any option:** keep full bbar as main, report the loo column as robustness, and state that the bbar shift is the expected effect of removing information.

**Primary vs alternative rule**
- If L511 and L511a disagree in sign for A or B, or one has an interval excluding 0 and the other does not (this needs L5 run for the alternative too), report both and describe the result as dependent on the fallback rule.
- A disagreement on O alone needs only a disclosure sentence.

**Sibling MIDs (L6):** if L6 moves any theta by more than 0.5 × its L5 bootstrap SE versus L511, or changes the sign of O, bootstrap L6 as well (another 31 h) and apply the A/B and O rules to it.

## 5. Disclosure text outline
This addresses R-006. Add it to `docs/APPENDIX_DISCLOSURES.md`, in the Inference or Joint model section.

1. **Definition.** Dispute d's events are all stage-1 events that list d among their source disputes (`dispnums`), plus escalation-only links if L0 finds any (give the count).
2. **Construction.** One leave-out stage-1 fit per dispute. The repeat set is fixed at the full sample, as in the bootstrap. FE are aligned to the full fit on targets d does not touch, then clipped to ±5. b = 0 when a target has no remaining choices (give the count). Mention the alternative rule.
3. **Groups.** Counts of no_s1_events, lost_repeat and informative. Explain why the lost_repeat disputes are kept (excluding them selects on the mechanism under test). The no-stage-1-event disputes test nothing.
4. **Direction of the shift.** Leaving d out lowers bbar for 98.9% of informative disputes (mean −0.18, against an sd of 0.96). This is expected, because removing a target's choices lowers its FE. The placebo result says whether it matters for theta.
5. **Results.** A, B and O theta under full vs loo bbar, on 511 and on 457, with bootstrap intervals and paired-difference intervals. Say plainly that O:theta is not robust.
6. **Inference.** Two-stage Bayesian bootstrap with the leave-out refit inside every draw: 500 draws (the same weights as columns 3b and 3c), with the failure rate. Naive SEs appear only in the diagnostic file.
7. **Limits.**
   - Sibling MIDs: give the definition used (narrow or broad) and its effect (L6), or state that they are not removed.
   - The repeat set is defined using d's own choices. This affects only which targets are repeat targets, not the value of b.
   - Positions and ties are held fixed.
8. **Main-construction decision**, and the §4 rule that produced it.

## 6. Open questions for the user
1. **Primary fallback rule:** FIX-ANCH (fixed REP, anchored; recommended) or REB-3B (rebuild REP, b = 0; consistent with column 3b)?
2. **Bootstrap size:** B = 500 (about 31 h locally, the same draws as the other robustness columns; recommended) or B = 200 (about 12 h)? Should the 544 / 3b version also be bootstrapped (another 31 h)?
3. **Pre-commitment on construction:** do you accept the §4 rule that the main bbar switches to loo if the placebo shows a mechanical link for A or B? Or should full bbar stay main regardless, with loo always reported as a robustness column?
4. **R-004 definition:** narrow (same initiator-target pair within ±1 year; recommended) or broad (any dispute sharing a target within ±1 year)?
5. **C-002:** should the 10% zero-drop threshold stop the run (recommended) or only warn?
6. **Output location:** `output_init/paper/loo_theta/` wired into run_paper.sh, or a review-only folder for now?

**Novel, needs approval:** none. Anchor alignment is a normalisation choice for FE levels, and the matched placebo, cluster leave-out and cross-fitting are standard tools.

**Compute:** everything runs locally (`.claude/compute` = local; 18 cores, 128 GB). No Roar job is needed.

## 7. Decisions (user, 2026-12-09)
| # | Question | Decision |
|---|---|---|
| 1 | Primary fallback rule | **FIX-ANCH** is primary (fixed REP, anchored, b = 0 only with no remaining choices). REB-3B is the alternative (L3). |
| 2 | Bootstrap size | **B = 500** (first 500 main-table weights, seed 123). The 544 / 3b version gets point estimates only; revisit if L2 shows it differs from 511. |
| 3 | Pre-commitment on the main construction | **None for now.** The §4 rules are documented as provisional and will be revised by the user after L2–L5 results. No switch of the main bbar happens without a new user decision. |
| 4 | R-004 sibling-MID definition | **Narrow:** same participant–target pair within ±1 year of onset (A4). |
| 5 | C-002 zero-drop threshold | **Warn, do not stop.** A1(ii) logs a warning when the zero-drop share exceeds 10%. The other guards (A1 i, A1 ii's originator check, A1 iii) are unchanged as written. |
| 6 | Output location | **Middle path:** revised `R/loo_theta.R` committed with tests; outputs to `output_init/paper/loo_theta_v2/` with an input-hash stamp file; NOT wired into run_paper.sh until the design is settled after results (then step 9, before submission). |

Run order (recommended, accepted): L0, L1, L2/L3, L4 first (about 3 h), then the L5 bootstrap (about 31 h), with a pilot of 16 draws first. L6–L8 follow L2.
