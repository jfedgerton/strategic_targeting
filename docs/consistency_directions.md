# Directional consistency: each hypothesis, the statistic it is scored on, and the predicted sign

Status: DRAFT for PI approval (2026-12-19). Once approved it is frozen before the multiverse run, and every later change gets a dated line in the change log.

## The diagonal contrast (H3d, H3e)
The axis contrasts move one gap and hold the other at 0, so they include each axis's curvature but not the dM×dR interaction. The diagonal contrast is the utility of a target that is one SD stronger (dM = −1) and one SD less central (dR = +1) at the same time, against a peer target: −b_dM + b_dM2 + b_dR + b_dR2 − b_dMR. It is the only scored statistic that carries the interaction. Rows use axis `MR`, gap 1.

## Gap convention
This is the convention of `R/07_fit_sweep.R` and `R/main_table.R`.
- **Stage 1.** dM and dR are the initiator minus the target. +1 SD = the target is weaker or less central; −1 SD = the target is stronger or more central. Each contrast is the utility relative to a peer target (gap 0).
- **Stage 2.** The gap is the candidate minus the side it would fight. A and O fight the target side; B fights the attacking side.

## Hypotheses

| ID | Hypothesis | Stage-1 sweep quantity (`07`) | Main/ladder cell (`stage.alt.axis.gap`) | Predicted sign | Current estimate (fatal MIDs, L5) |
|---|---|---|---|---|---|
| H1 | Bilateral initiators avoid weaker targets | `bil:u_M_weaker` | `S1NF.bil.M.1` | < 0 | −0.97 (between −1.06) |
| H2a | Coalitions favour stronger targets | `coal:u_M_stronger` | `S1NF.coal.M.-1` | > 0 | +1.19 |
| H2b | Coalitions avoid weaker targets | `coal:u_M_weaker` | `S1NF.coal.M.1` | < 0 | −1.46 |
| H3a | Coalitions avoid more central targets | `coal:u_R_more` | `S1NF.coal.R.-1` | < 0 | −0.95 |
| H3b | Coalitions favour less central targets | `coal:u_R_less` | `S1NF.coal.R.1` | > 0 | +0.84 |
| H3c | Centrality penalises coalitions more than bilateral initiators | `coal-bil:u_R_more` | (difference of the two above) | < 0 | — |
| H3d | Coalitions favour targets that are stronger and less central at once (the diagonal) | `coal:u_diag_stronger_less` | `S1NF.coal.MR.1` | > 0 | — |
| H3e | The diagonal is more attractive to coalitions than to bilateral initiators | (difference) | `S1NF.coal-bil.MR.1` | > 0 | — |
| H4 | Ties to the attacker deter defence | — | `S2.B.tie_opp` | < 0 | −3.14 |
| H5 | Ties to the attacker recruit originators | — | `S2.O.tie_sum` | > 0 | +2.53 |
| H6a | Attacker-side joiners avoid the side facing a stronger target | — | `S2.A.M.-1` | < 0 | −0.64 |
| H6b | Target-side joiners avoid the side facing a stronger attacker | — | `S2.B.M.-1` | < 0 | −1.42 |
| H7a | Target trait lowers attacker-side joining | — | `S2.A.theta` | < 0 | −0.89 |
| H7b | Target trait lowers target-side joining | — | `S2.B.theta` | < 0 | −0.44 |

## How each model maps onto the hypotheses
- **Model A** (bilateral vs coalition split): as in the table, using the `coal` and `bil` roles.
- **Model B** (co-originator count). `coal` is replaced by `coal1` and `coal2p`.
  - H2 and H3 are scored separately for each of the two, and reported as two specifications.
  - H3c uses `coal1-bil` and `coal2p-bil`.
- **Model C** (pooled stage 1). H1 has no bilateral-specific statistic, so it is *not scored* under C. H2 and H3 are scored on the O equation's initiator–target gap terms (`S2C.O.M.±1`, `S2C.O.R.±1`). The claim there is that partners are recruited more against strong and less central targets.
  - H2 (recruitment against a stronger target): `S2C.O.M.-1` > 0.
  - H3 (recruitment against a more central target): `S2C.O.R.-1` < 0.
  - H3d (recruitment against a stronger and less central target): `S2C.O.MR.1` > 0.
  - The C-mapped statistics are reported in their own column and are never pooled with the A and B counts.
- **Stage-2 hypotheses (H4–H7)** come from the joint model of each cell (stage-2 grid and ladder). They do not vary with A, B or C, except through C's stage-2 design.

## Consistency rule
- A hypothesis is **directionally consistent** if at least 80% of the specifications that score it have the predicted sign on the point estimate.
- The share significant (|z| > 1.96, clustered SEs in the sweep; bootstrap p < .05 for the named cells) is reported alongside, but is not part of the rule.
- For each hypothesis, specifications with the opposite sign are listed, named by the dimension that drives the flip.

## Change log
- 2026-12-19: drafted.
- 2026-12-19 (GPT review G-027): in the full sweep, "significant" means |z| > 1.96 on the cells' two-way clustered SEs (the sweep is point fits). Bootstrap p-values are reported for the named cells (main book measure and its IGO-hyperedge counterpart). H3c is scored on the role-difference contrasts that joint_fe_cell now writes (alt `coal-bil`, `coal1-bil`, `coal2p-bil`).
- 2026-12-19: H3d and H3e (diagonal contrast, stronger and less central at once) added at the PI's request before the freeze; model C scores H3d on `S2C.O.MR.1`. Also fixed: model C recruitment rows were never scored (a line swallowed by a comment in R/consistency.R).
