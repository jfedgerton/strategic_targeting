# GPT code review: realized positions in the multiverse cells and the Roar runner (Dec 24, 2026)

Repo: jfedgerton/strategic_targeting, branch `targeting-multiverse-wip`, the commit that adds this file. Review only the changes in `c131add..HEAD` and the files below. Report findings as JSON (id, file, line, severity, problem, failure scenario, fix). Verify what you can by reading or running the code; label anything unverified as a hypothesis. Do not propose new analyses.

## What changed

1. **`R/lib/s2_positions.R` (new).** Realized positions shared by the main-model script and every multiverse cell.
   - `pos_onset_dates()` gives MID onset year and month: GML first, COW where GML's year or month is missing or out of range. Unresolved dates stop the run.
   - `pos_stage1(D, S_M, roles)`: one row per war decision. The chosen target's gaps; its strength and centrality rank among the decision's other options (share of options weaker / less central); its capability ratio exp(dM × S_M).
   - `pos_stage2(M, sM, OD)`: one row per joiner choice (y = A, B or orig). The side fought is side B for A and O joiners (`sA_*` gaps) and side A for B joiners (`sB_*` gaps). Options are every open (dispute, side) option of the same role for that state in the same calendar month AND the same onset year. Gaps are onset-specific, so only same-onset-year options are comparable (GPT G-056).
   - `pos_summary(ALL)`: long rows. Stage POS per role: n, n_ranked, rank_strength, rank_central, log_ratio (median log ratio), share_stronger, share_more_central. Stage POSP per pair, first minus second: absolute quantities for 10 pairs; ranks for coal-bil only, because joiner menus are small.
2. **`R/s2_05_sweep.R`.** Each cell appends POS/POSP rows after `joint_fe_cell`, using the cell's own D (after tie rule, options, rivalry and caps) and its monthly design `MD$M`. The onset dates are read once before forking (`OD_POS`).
   - Check done: on the main measure the cell's 67 POS/POSP rows equal `R/paper_positions.R`'s output (max |diff| 0).
   - Its other 261 rows equal the earlier run, except the shape-test optimizer rows changed by the G-052 fix.
3. **`R/paper_positions.R`** now uses the library. Its per-choice output is identical to before (checked).
4. **`R/lib/s2_cell.R`.** `s2_code_files` includes `s2_positions.R`, so it enters the sweep fingerprint.
5. **`roar/` (new):**
   - `mv_tasks.sh`: builds task lists from `mv_lib.sh` (the same grid as `run_multiverse.sh`). Sweep tasks are chunks of 8 measures with `--specs`, one output folder per task. Staying-out tasks are chunks of 8 measures through `mv_so_cells.sh`. Two-way tasks run per named measure. It also writes the lead1n manifest and commit.txt. `MV_CHECK=1` gives the mechanics-check subset; `MV_SKIP_TW=1` is for local dry runs only.
   - `mv_run.sh`: runs line N of a list. It skips a task that is OK at the current commit, refuses if HEAD differs from the list's commit, and writes status `.ok` / `.gaps` / `.fail` (commit, exit, seconds, MaxRSS) and a log.
   - `mv_so_cells.sh`: one `R/s1_stayout.R` call per measure, each with `.ok` / `.err`.
   - `mv_setup.sbatch`: environment record, then `run_multiverse.sh` step 1 (variant dumps), then the dyad-year file.
   - `mv_array.sbatch`: `--account=open --partition=open --requeue`, 1 core, 8 GB, 8 h; two-way submitted with 16 GB and 24 h.
   - `mv_gather.R` / `.sbatch`: task census against the lists; staying-out and two-way summaries; `R/consistency.R`, with status incomplete unless every task is ok.
   - `env.sh`: R module hook.
6. **`docs/LAUNCH_roar.md`:** the commands.

A cloud dry run (5 check tasks and the gather job, mock output folder) passed. The main cell reproduced the reference numbers.

## Questions

1. **Stage-2 ranks.** Is the side mapping right (A and O fight side B via `sA_*`, B fights side A via `sB_*`)? Can an option set include the chosen dispute twice, or miss it? Is `pM = mean(gM[other] > dM_chosen)` the stated "share of other options weaker" given the gap sign convention (joiner minus side)?
2. **Stage-1 ranks under each tie rule and option.** `pos_stage1` assumes exactly one chosen row per `ev_id`. Does any tie rule (`avg`, `rand`, `lowest`, ...), `drop_disp` or capped gaps break that, or change what the rank means? Under capped gaps, the ratio uses capped dM: is that acceptable or should it use raw gaps?
3. **Sweep integration.**
   - Can a positions failure (for example an unresolved onset date in a mid build) turn a valid model cell into ERROR?
   - Does `rbind(..., fill = TRUE)` keep the cell's status columns intact for the new rows?
   - Does `R/consistency.R` ignore the new stages without error?
4. **Roar runner.**
   - **Quoting.** Measures contain `|` and `+`. Are `--specs` and `--spec` quoted correctly through `printf %q` → tsv → `bash -c`? Does `so_args` survive as one argument in `mv_so_cells.sh` and split correctly there?
   - **Requeue.** Can a preempted task leave a half-written sweep chunk or staying-out cell that a rerun treats as finished?
   - **Gaps.** Sweep exit 3 now writes `.gaps` without `.ok`. Does the gather mark the run incomplete, and does a rerun retry correctly without looping on FAILED cells?
   - **Commit check.** Is the guard in `mv_run.sh` (HEAD must equal the list's commit) sufficient? Is it too strict for a code-only doc change?
   - **Census.** Does `mv_gather.R`'s census match status files to task keys correctly (`/` replaced by `__`)? Can two tasks map to one key?
   - **Coverage.** Do the task lists reproduce `run_multiverse.sh` steps 2, 4 and 5 exactly (the same model set, `--s2alone`, `--specs` for named-only models, staying-out tiers and configs, two-way frame)? Are any cells missed or duplicated?
   - **Slurm settings.** `--account=open`, the memory and time, `roar_logs/` existing before submit, `SLURM_SUBMIT_DIR`.
5. **Setup job.** It runs `run_multiverse.sh` step 1 with `MV_MODELS` and `MV_WINDOWS` from the environment. For the full run, does step 1 build every dump the task lists need (including `A_lead1n_tl` and `A_leadseq` for the staying-out decision tier)?

Known, not to report: `tests/test_s2_fit.R` check 5 fails at HEAD before these changes; `tests/test_s2_cell.R` needs a build folder argument; the two-way task was not dry-run in the cloud (no `layers_dy.rds` there).
