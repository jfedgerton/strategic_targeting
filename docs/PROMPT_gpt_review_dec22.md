# GPT code audit, Dec 22 2026: main stage-1 frame, monthly main model, coalition-label permutation, joint model

You are auditing changes to an R pipeline for a political-science paper on how war initiators choose targets (stage 1, conditional logit over
all candidate states) and how third parties join (stage 2, multinomial logit: stay out / join attacker A / join target B / co-originate O).
Branch `targeting-multiverse-wip` of jfedgerton/strategic_targeting. Audit code only. Be concrete: file, line, what breaks, a minimal fix.

## What changed (read these files in full)
1. `R/06_make_variants.R`: three new stage-1 frames (search "PI 2026-12-21").
   - `lead1` (MAIN): one decision per dispute, the dispute's earliest COW originator event (smallest ev_id with orig_joiner == FALSE).
   - `leadonly`: every COW originator event, window-promoted co-originators (orig_joiner == TRUE) dropped.
   - `leadentry`: leadonly with weight w / n_seq, n_seq = distinct initiating-side states entered by the lead's entry month (stage-2 classification at the dump's window).
2. `run_multiverse.sh`: models A_lead1 (full measure sweep, the main stage 1), A_leadonly and A_leadentry (named measures only).
3. `R/consistency.R`: frame labels for the new models in the specification-curve figure.
4. `run_paper.sh`: `MAIN_FRAME` (default lead1) builds `$O/dumps_lead1` with the same file names, and every paper step except the stage-2 builds (step 2) reads `$DUMPS`. Test 5 is requested in step 8. New step 10 runs `R/s2_monthly_main.R`.
5. `R/permutation.R`: test 5 shuffles coalition / bilateral labels across stage-1 decisions (count kept), refits the between-target model, and reports the coalition-minus-bilateral contrasts (material dM = -1, relational dR = -1, diagonal S1_DIAG).
6. `R/s2_monthly_main.R` (new) is the paper's MAIN two-stage model.
   - Stage 1 is the between-target fit on lead1.
   - theta comes from the stage-1 target FE, as in `joint_fe_cell`.
   - Stage 2 is MONTHLY, with sides updated from the carried rosters: mean ties, log side sizes, combined capability share, duration pieces, onset dyadic design and bbar.
   - Availability uses the build's monthly masks, with O restricted to likely-tier candidates.
   - Inference: a dispute Bayesian bootstrap refits both stages in each draw.
7. `joint/` (separate appendix model, Stan) holds `joint_model.stan`, `joint_build.R`, `joint_prep.R`, `joint_check.R`, `joint_recovery.R`, `joint_fit.R`, the sbatch files and the CmdStan setup job.
   - Shared target random effect u: stage-1 utility + u_target; stage-2 join utility + lambda_k × mean u over the target side; stage-2 dispute random intercept v.
   - The 5% stay-out subsample uses a log(1/0.05) offset.
   - An earlier independent audit and its status log are in `review/AUDIT_joint_model.md`, if present (else ask). J-06, J-07, J-11 and J-12 are resolved.
   - Recovery simulation finding: only lambda_B - lambda_A is robust to a dispute factor correlated with u.

## Check specifically
- **lead1 selection.** Is the "earliest COW originator" rule (min ev_id) a stable, documented choice? Does ev_id order follow COW listing order, or can it depend on build order? Do disputes whose only stage-1 events are promoted co-originators drop out silently? On the test inputs: 508 decisions out of 544 stage-2 disputes.
- **leadentry weights.** Does m_entry / side_rel == "A" match the lead correctly (disp, c1)? Are the classification window and the dump window the same? Is any weight 0 or NA?
- **run_paper.sh.** Does any step still read `$O/dumps` where it should read `$DUMPS`, or the reverse? Is step 2 (builds) correctly left on the per-event dumps? Does `s2_07_boot_cells.R`'s fingerprint/dump lookup work with `--dumps_dir=$DUMPS`? Is the stamp logic for the lead1 dumps correct?
- **Permutation test 5.** Are the role-specific terms rebuilt for all five surface variables after relabelling? Is the label shuffle one label per decision? Is the observed statistic computed the same way as in the permutation draws? Is the p-value valid when the permutation distribution is not centred at 0 (here it centres near -0.3 to -0.6)?
- **s2_monthly_main.R.**
  - Data: is the monthly design built correctly (live sides from the carried rosters)? Its point fit reproduces the stage-1 contrasts of an earlier standalone rebuild (coalition minus bilateral: material 1.12, relational -0.24, diagonal 1.91). Is the risk set correct (participants excluded; rows with an empty side capability dropped and counted)? Does the meta check really guarantee that the monthly ties belong to `--spec`?
  - Bootstrap: are the bootstrap weights applied consistently to both stages and to theta, and is `start_b` safe? Do failed draws bias the summary? Are the significance marks the right two-sided bootstrap p? Should the script refuse to print marks when B is small (a B = 4 smoke test printed *** on intervals that did not contain the point estimate)?
  - Masks: should the A/B/O availability masks interact with `W_REF == 0` (no O at window 0), as in `fit_mnl`?
- **The joint model** (appendix). Check the Stan likelihood and masks, the offset under subsampling with random effects, the recovery script (simulate on full rows, then subsample; intercept calibration), and the λ = 0 fidelity check. Is reporting only λ_B − λ_A defensible?

## Output
A JSON list of findings: `{id: "G-0xx", severity: "P1|P2|P3", file, line, issue, evidence, fix}`. Then a GO / NO-GO for (a) launching the full multiverse sweep with the new models, and (b) running `run_paper.sh` with MAIN_FRAME=lead1, P_STEPS including 8 and 10.
