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
