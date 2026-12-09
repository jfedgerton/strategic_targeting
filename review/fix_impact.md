# Fix impact, fix/2026-12-09

## C-001: leave-own-dispute-out drops events by `dispnums` (R/loo_theta.R)

**Arguments** (rebuilt from run_paper.sh and config.sh: WINDOW_MAIN=1, so wtag 1 = `_w1d`, sample fmid):
```
Rscript R/loo_theta.R --build=output_init/paper/builds/w1_fmid \
  --dump=output_init/dumps/long_init_bon_w1d_relyear_fmid.rds \
  --positions=output_init/positions/positions_core_BOOKraw_ptadesta.rds \
  --spec='BOOKraw_ptadesta|igo+def+off+pta+dca|pr' --edges_dir=output_init/stage2/edges \
  --out=<dir> --cores=8
```
- **Pre-fix code rerun** to scratch with these arguments took 5.7 min. Both `loo_theta.csv` and `loo_bbar.csv` match `review/pre_fix_outputs/loo_theta/` exactly (all.equal, tolerance 1e-10).
- **Post-fix run** wrote to `review/post_fix_outputs/loo_theta/` and took 5.5 min (log in `run.log`). There were 0 refit errors and 27 disputes without a leave-out bbar, the same as before.

### loo_theta.csv, before → after (est; naive SE)
| fit | quantity | est before | est after | Δ | se before | se after | N disputes / rows / n_O |
|---|---|---|---|---|---|---|---|
| full | A:theta | -0.8926 | -0.8926 | 0 | 0.2318 | 0.2318 | 511 / 58950 / 70 (unchanged) |
| full | B:theta | -0.4350 | -0.4350 | 0 | 0.1463 | 0.1463 | same |
| full | O:theta | 0.4588 | 0.4588 | 0 | 0.3829 | 0.3829 | same |
| full | B:ties_to_attacker | -3.1449 | -3.1449 | 0 | 0.9529 | 0.9529 | same |
| full | O:ties_to_attacker | 2.5305 | 2.5305 | 0 | 0.3775 | 0.3775 | same |
| full_same | A:theta | -0.9044 | -0.9044 | 0 | 0.2363 | 0.2363 | 484 / 55880 / 60 (unchanged) |
| full_same | B:theta | -0.4017 | -0.4017 | 0 | 0.1704 | 0.1704 | same |
| full_same | O:theta | 0.0572 | 0.0572 | 0 | 0.2041 | 0.2041 | same |
| full_same | B:ties_to_attacker | -3.6035 | -3.6035 | 0 | 0.9746 | 0.9746 | same |
| full_same | O:ties_to_attacker | 2.8234 | 2.8234 | 0 | 0.3857 | 0.3857 | same |
| loo | A:theta | -0.8593 | -0.8647 | -0.0054 | 0.2337 | 0.2362 | 484 / 55880 / 60 (unchanged) |
| loo | B:theta | -0.3501 | -0.3529 | -0.0028 | 0.1545 | 0.1554 | same |
| loo | O:theta | -0.1578 | -0.1578 | -0.0001 | 0.1623 | 0.1623 | same |
| loo | B:ties_to_attacker | -3.6388 | -3.6403 | -0.0015 | 0.9671 | 0.9674 | same |
| loo | O:ties_to_attacker | 2.7526 | 2.7526 | -0.0000 | 0.3939 | 0.3939 | same |

No sign or significance changes, and N is unchanged.

### loo_bbar.csv
- **Disputes with `n_ev_dropped == 0`:** 27 of 511 before, 27 of 511 after. These disputes have no stage-1 event at all, primary or secondary (see C-002).
- **Disputes whose `n_ev_dropped` changed:** 4 (258: 1→3; 2713, 3007, 4022: 1→2). `bbar_full` is identical for all disputes. `bbar_loo` changed for exactly these 4 disputes, and no dispute switched between NA and non-NA.
- **Largest |bbar_loo change|:**

| dispnum | n_ev_dropped before→after | bbar_full | bbar_loo before | bbar_loo after | change |
|---|---|---|---|---|---|
| 258 | 1→3 | -1.2439 | -1.6218 | -1.6732 | -0.0514 |
| 4022 | 1→2 | 0.1434 | 0.1259 | 0.1347 | +0.0088 |
| 3007 | 1→2 | 0.8927 | 0.6442 | 0.6401 | -0.0041 |
| 2713 | 1→2 | -0.0706 | -0.1587 | -0.1605 | -0.0018 |

All other disputes have a change of 0.

## C-003: permutation cache signature (R/permutation.R)
- The statistics were not rerun, because only the cache key changed.
- `review/tests/check_C003_caches.R` checked all 7 existing caches: `output_init/paper/permutation/fmid/perm_draws_{1,2,3,4}.rds` and `mid/perm_draws_{2,3,4}.rds`, each with n = 1000.
  - All 7 match the old (HEAD) SIG.
  - All 7 are **rejected** under the new SIG.
- The next `run_paper.sh` step 8 will recompute all draws, which takes over an hour. The PST stamp also changes because it hashes `R/permutation.R`. The cache files themselves were not modified.

## P-001: revised leave-own-dispute-out check (R/loo_theta.R rewritten; fix/2026-12-09-b)
Arguments as for C-001 above, plus `--cell_dir=output_init/paper/main_table/boot/m_fmid` (F511 and draw checks). All runs below went to scratch only (`/private/tmp/claude-501/s/136337448265/scratchpad/loo_v2_smoke/`), with nothing written to output_init/. Point mode took 5.6 min on 16 cores (493 refits, 0 errors).

**Before → after.** Before is the old design, `review/post_fix_outputs/loo_theta/`: the REP rebuilt per refit, the 27 lost-repeat disputes dropped (484 disputes), no guards. After is the new design: the main pipeline is unchanged and only the robustness check changes.

| quantity | full (511), old | loo (484), old | F511 | L511 FIX-ANCH | L511a REB-3B | F457 | L457 | L457pc | F544 | L544 | L6_511 | L6_457 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A:theta | -0.8926 | -0.8647 | -0.8926 | -0.8231 | -0.8464 | -0.9359 | -0.8918 | -0.8914 | -0.9216 | -0.8677 | -0.8197 | -0.8877 |
| B:theta | -0.4350 | -0.3529 | -0.4350 | -0.4071 | -0.3444 | -0.3468 | -0.3143 | -0.3144 | -0.4279 | -0.4192 | -0.4240 | -0.3454 |
| O:theta | 0.4588 | -0.1578 | 0.4588 | -0.1556 | -0.0781 | 0.0459 | -0.1652 | -0.1630 | 0.5024 | -0.1803 | -0.2046 | -0.2299 |

- **F511** reproduces the main point fit (`point.csv`) to 6e-16. **L511a** reproduces the scratch prototype (A −0.846, B −0.344, O −0.078).
- **Groups:** no_s1_events 27, lost_repeat 27 (1 unidentified target in 1 dispute), informative 457. The 33 not_joint disputes enter only the 544 rows.
- **L0:** 6 chosen events are linked to 6 disputes only through escalation rows. None of them is in the 511, so the drop sets are unchanged.
- **Guards:** A1(i) 0 mismatches of 511; A1(ii) 0 originator zero-drop disputes, zero-drop share 5.3%; A1(iii) 0 of 457 non-moving disputes.
- **Informative disputes:** mean loo − full bbar −0.178, 98.9% lowered. FIX-ANCH = anchored REB-3B on all 457. 0 clips bind.
- **L3:** the level-shift component L457pc − L457 is A 0.0004, B −0.0001, O 0.0022. Each is below 0.25 × the main-table bootstrap SE (0.054 / 0.036 / 0.081), so the check passes.
- **L6 narrow:** 14 extra events in 9 disputes. Recomputed groups: 456 informative, 28 lost_repeat.
- **L8:** the O:theta gap F511 − L511 is 0.614. The summed single-dispute stage-2 influence is 0.368 (share 0.60) for the 27 lost_repeat disputes and 0.116 (0.19) for the 3 disputes with sibling-MID originators.
- **Placebo smoke test (2 + 2 reps only, not for inference):** 509 distinct placebo refits in 3.7 min, 0 errors. L4 exact match on choices removed 93.9%. L7 exact match 98.9%, mean bbar shift ≤ 0.0011.
- **Boot, 1 draw:** full-511 theta equals main-table draw 1 (`output_init/paper/main_table/boot/m_fmid/draws_001.rds`, element 1) to 1.1e-15. The draw took 371 s on 16 cores, with 0 refit failures.
- **N:** the main sample and estimates are unchanged. The loo comparison now keeps all 511 disputes instead of 484.
- Boot pilot (1 draw, --pilot=1): 312 s, 0 refit failures, per-worker RSS 1208 MB, projected 43 h for B = 500 on 16 cores.

## N-007 (+ N-005): boot-mode leave-out refit retry / paired drop (R/loo_theta.R; fix/2026-12-09-b)
Reproduction run on draws 1, 3, 4, 7, 8 (`--pilot=8 --draws=1,3,4,7,8`, 16 cores) into scratch `/private/tmp/claude-501/s/136337448265/scratchpad/n007_check/`. Before = pilot `output_init/paper/loo_theta_v2/loo_boot_draws.rds`: in that run draws 3, 4, 7 and 8 each had one invalid refit, so their loo columns were NA.

| draw | dispute (first error) | after | n full/loo 511 | full511 A / B / O before | full511 A / B / O after | loo511 A / B / O after (before: NA) |
|---|---|---|---|---|---|---|
| 1 | none | — | 511 / 511 | -0.5880 / -0.3221 / 0.5640 | identical (main-table draw 1, diff 1.1e-15) | -0.4707 / -0.2608 / -0.1784 |
| 3 | 1269 (Loglik converged before) | retried_ok | 511 / 511 | -0.8980 / -0.5330 / 0.0600 | unchanged | -0.6072 / -0.3251 / -0.2187 |
| 4 | 1074 (Loglik converged before) | retried_ok | 511 / 511 | -0.6455 / -0.5418 / 0.2309 | unchanged | -0.6387 / -0.5900 / -0.0704 |
| 7 | 3093 (Loglik converged before, again on retry) | dropped | 510 / 510 (457 / 457) | -0.6470 / -0.0693 / 1.2005 | -0.6471 / -0.0717 / 1.2004 (paired, without 3093) | -0.3984 / 0.0172 / 0.2417 |
| 8 | 4054 (iteration limit) | retried_ok | 511 / 511 | -0.5913 / -0.4229 / 0.5968 | unchanged | -0.4461 / -0.4031 / -0.2730 |

- Totals: 4 first-attempt failures, 3 rescued, 1 dropped (3093, not in the 457), 0 full-fit failures, 0 unpaired. Draws with finite loo columns went from 1 of 5 to 5 of 5.
- The main-table check passed on the 4 comparable draws (max |diff| 1.1e-15); draw 7 was left out (it has a dropped dispute).
- The code changed, so the stamp changed: the next real runs need a new --out.
