# Launch note: lead1n add-on steps (Dec 23, 2026)

Run these only after the current `run_multiverse.sh` has exited. Bash reads scripts lazily, so pulling mid-run can corrupt the run.

## 0. Check that the current run has finished
```
pgrep -fl run_multiverse.sh || echo "not running"
tail -3 output_v5/multiverse/logs/run_*.log     # expect MULTIVERSE_DONE (or _WITH_GAPS)
```

## 1. Pull
```
cd ~/path/to/strategic_targeting
git fetch origin && git checkout targeting-multiverse-wip && git pull --ff-only
git log --oneline -1          # expect b5e09a5 or later
```

## 2. Mechanics check (two cells, about 15 min)
```
OUT=output_v5 MV_STEPS="1 2 5" MV_MODELS="A_lead1n A_lead1n_avg" MV_WINDOWS="1" MV_MAX_CELLS=2 \
  MV_POS="positions_core_BOOKraw_ptadesta.rds" MV_SO_PAR=2 bash run_multiverse.sh
```
Expect `S2_SWEEP_DONE` for both models and `STAYOUT_SUMMARY`. In `output_v5/multiverse/summary/stayout_all.csv`, the main measure at w1, fmid and r0.25 should give coal−bil M ≈ 0.98, MR ≈ 1.85 and int ≈ −0.49. Then delete the check's folders, so the full run starts clean:
```
rm -rf output_v5/multiverse/sweep/A_lead1n output_v5/multiverse/sweep/A_lead1n_avg output_v5/multiverse/stayout
```

## 3. Full add-on run (about 1.5–2 days; resumable, so rerun the same command after a stop)
```
OUT=output_v5 MV_STEPS="1 2 4 5 3" MV_MODELS="A_lead1n A_lead1n_avg A_lead1n_rand" MV_SO_PAR=12 bash run_multiverse.sh
```
- **Step 1** builds the lead1n dumps.
- **Step 2** sweeps:
  - A_lead1n on all measures;
  - avg and rand on the named measures, with one folder per seed (`A_lead1n_rand_s123` … `_s132`).
- **Step 4** runs the two-way loop on lead1n (`twoway_lead1n/`).
- **Step 5** runs the staying-out cells.
- **Step 3**, the consistency summary, runs last and writes `consistency_surface.csv`.

Note: step 3 rereads every model's cells, including the finished ones.

## 4. Main-model paper run
```
OUT=output_v5 MAIN_FRAME=lead1n P_STEPS="10" bash run_paper.sh
```
Step 10 now ends with the staying-out model on the main measure (fmid and mid). It uses the initiator-state bootstrap, `B_SO` draws (default 1,000, seed 123), on `CORES_MAIN` cores, at about 25 s per draw per core (my estimate from a 4-draw test). Output goes to `output_v5/paper/stayout/<sample>/s1_stayout_boot.csv`, with every draw in `s1_stayout_boot_draws.csv`.
