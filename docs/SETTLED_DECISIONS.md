# Settled main-specification decisions

Machine-readable copy: `config/settled.R`. Scripts that build or label a **main** result read it and stop on any mismatch.
Change a line only with the PI's explicit written approval, and log the change here with the date.

| Decision | Main value | Settled | Notes |
|---|---|---|---|
| Co-starter weighting (stage 1) | each onset co-starter its own decision, weight **1/n** (every coalition counts as one unit) | Dec 23 2026; restated Dec 28 | Unit weights (every co-starter weight 1) and the sequential 1/(E+m) rule are robustness only. |
| Non-participants (stay-out state-years) | **full weight**: sampled at 25%, each sampled state-year weighted 1/0.25 = 4, so the pool counts in full | Dec 23 2026; clarified Dec 28 | Not affected by the co-starter rule. |
| Multiple first-year targets | k decisions, weight **1/k** each | Dec 24 2026 | Lowest-code target is a robustness cell. |
| Main frame | lead1n, tie rule each | Dec 23 2026 | |
| Window / sample / measure | window 1, fatal MIDs, BOOKraw_ptadesta\|igo+def+off+pta+dca\|pr | Dec 23–24 2026 | |
| Strategic rivalry | on (t-1, one shared control) | Dec 24 2026 | No-rivalry is a one-at-a-time cell. |

## Change log
- Dec 28 2026: the Dec 24 multiverse main staying-out configuration and the Dec 25 Bayes export used unit co-starter weights and were labelled
  "main" without approval. Corrected to 1/n (mv_lib.sh SO_MAIN, bayes/export_rung0.R, freeze_fingerprints.R) and guarded by config/settled.R.
- Dec 28 2026: rebuild of everything built on the unit-weight main frame -- bayes/run_main_1n_export.sbatch (main staying-out export and fit,
  fingerprints), bayes/run_main_1n_fit.sbatch (rung 2c), bayes/run_main_1n_post.sbatch (surfaces, realized tests and gaps). The unit-weight
  outputs are kept as bayes/out_fp_fmid_unit, bayes/out_rung2b_fmid_unit and sim/bargain_tournament/fingerprints_unit.json.
- Open: the multiverse's one-at-a-time staying-out cells in the Dec 24 run use unit weights; rerun them at 1n after the current multiverse.
- Dec 28 2026 (PI clarification): the Dec 23 "staying-out should be unweighted" meant non-participants at full weight, NOT unit co-starter
  weights. The unit co-starter setting came from misreading that note.
