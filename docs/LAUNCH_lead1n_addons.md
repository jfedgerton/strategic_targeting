# Launch note: the multiverse (Dec 24, 2026)

The production folder is `output_full`. Its stage 1 finished on Dec 23 at 20:12 (commit 3c0cb77), but stage 2 never started: the run_all guard in `run_stage2.sh` matched the chaining shell (fixed in e08e8da). So no multiverse has run yet. These steps build stage 2 and then run the whole multiverse: the earlier models and the lead1n decision grid.

Run these only after the current `run_multiverse.sh` has exited. Bash reads scripts lazily, so pulling mid-run can corrupt the run.

## 0. Check that nothing is running
```
pgrep -fl "run_all.sh|run_stage2.sh|run_multiverse.sh|R/07_fit_sweep.R" || echo "not running"
tail -2 full_run.log      # expect LOOP_DONE and the old STOP line
```

## 1. Pull
```
cd ~/path/to/strategic_targeting
git fetch origin && git checkout targeting-multiverse-wip && git pull --ff-only
git log --oneline -1          # expect the Dec 24 decision-grid commit or later
```

## 2. Stage-2 builds (edges and builds for every window x sample; about 1-2 h, my estimate)
```
OUT=output_full S2_STEPS="1 2" bash run_stage2.sh
```
Steps 3-6 of `run_stage2.sh` are the older layered runs and the bootstrap; the multiverse below replaces them.

## 2b. Preflight: archive lead1n folders from older code (nothing is deleted)
Sweep and staying-out folders are fingerprinted against the code that made them, so folders left by older code stop the run. List them, then move any that exist into a dated archive:
```
MV=output_full/multiverse; ls -d $MV/sweep/A_lead1n* $MV/sweep/A_leadseq $MV/stayout $MV/twoway_lead1n $MV/dumps/lead1n* $MV/dumps/leadseq* 2>/dev/null
AR=$MV/archive_$(date +%Y%m%d_%H%M); mkdir -p $AR/sweep $AR/dumps
for d in $MV/sweep/A_lead1n* $MV/sweep/A_leadseq; do [ -e "$d" ] && mv "$d" $AR/sweep/; done
for d in $MV/stayout $MV/twoway_lead1n; do [ -e "$d" ] && mv "$d" $AR/; done
for f in $MV/dumps/lead1n* $MV/dumps/leadseq*; do [ -e "$f" ] && mv "$f" $AR/dumps/; done
ls $AR
```
The earlier models (A, B, C and their frames) are left in place.

## 3. Mechanics check in its own folder (one window, the six book measures; about 15–20 min)
`MV_DIR` keeps the check out of the production folder, so it neither reads nor deletes production results. `CORES` caps the sweep's workers; `MV_SO_PAR` caps the staying-out processes.
```
OUT=output_full MV_DIR=output_full/multiverse_check CORES=8 MV_SO_PAR=8 MV_STEPS="1 2 5 3" MV_MODELS="A_lead1n A_lead1n_one A_leadseq" \
  MV_WINDOWS="1" MV_MAX_CELLS=2 MV_POS="positions_core_BOOKraw_ptadesta.rds" bash run_multiverse.sh
```
Expect `S2_SWEEP_DONE`, `STAYOUT_SUMMARY` and `CONSISTENCY_DONE`. Check these cells:
- **Between targets, main measure, w1, fmid** (`multiverse_check/sweep/A_lead1n/w1_fmid/cells_*.csv`, coal−bil): S1NF material 1.10, diagonal 2.19, interaction −0.69. S1NFD (dispute SE) material SE 0.46.
- **Between targets, drop dispute 31** (`A_lead1n_o-drop31`): material 0.99, diagonal 1.94, interaction −0.63.
- **Stage 2 of the same cell** (PI 2026-12-24: now the main model's monthly MNL): tie to own side A 2.76, B 2.05; B tie to attacker −2.82; theta A −0.59, B −0.41. `s2_design` = `monthly`.
- **Pairwise rows of the same cell**: `S1PW` coal-bil whole 32.2; `S2PW` B-A whole 8.1; `XSPW` shape tests bil-B 28.9, coal-B 13.8.
- **Capped gaps** (`A_lead1n_o-gapscapped`): interaction −0.72 (z −2.65), material 1.33, diagonal 2.53.
- **Staying out, main tier** (`multiverse_check/summary/stayout_all.csv`, `config` = `t-each_w-unit_d-none_c-full_r0.25`): material 1.19, diagonal 2.40, interaction −0.56.

The check folder is separate, so delete only it afterwards: `rm -rf output_full/multiverse_check`.

## 4. Full multiverse (resumable, so rerun the same command after a stop; several days)
Cost changed on Dec 24: every sweep cell now fits the monthly stage 2 (about 4 min a cell on one core in the cloud test, against under a minute before). Porting to Roar job arrays is the next plan.
```
OUT=output_full CORES=16 MV_SO_PAR=12 MV_STEPS="1 2 4 5 3" bash run_multiverse.sh
```
With no `MV_MODELS`, every model runs: the earlier models (A, A_lead1, B, C and their dispwt / dropcoal / leadonly / leadentry frames) and the lead1n decision grid (A_lead1n, A_lead1n_dec, A_lead1n_one, A_leadseq). To run only the lead1n grid, add `MV_MODELS="A_lead1n A_lead1n_dec A_lead1n_one A_leadseq"`.
- **Step 1** builds the lead1n dumps and the `leadseq` dumps. In `leadseq`, every COW originator is a decision, weighted 1/(states already on the side + states entering that month).
- **Step 2** runs the between-target model:
  - main tier `A_lead1n` on all measures;
  - decision tier `A_lead1n_t-<tie>_w-<weight>` on the named measures (13 configurations);
  - one-at-a-time `A_lead1n_o-drop31`, `A_lead1n_o-ctrlnone` and `A_lead1n_o-gapscapped` (gaps capped at the 1st / 99th percentiles);
  - the sequential entry frame `A_leadseq` (named measures).

  The main tier and the drop-31 cells also fit stage 2 alone (stages `S2ALONE` and `S2ALONEW`).
- **Step 4** runs the two-way loop on lead1n (`twoway_lead1n/`).
- **Step 5** runs the staying-out model: the main tier on all measures, 12 decision configurations (including `leadseq`) and 4 one-at-a-time changes on the named measures. The staying-out model shares stage 2 with the between-target cells.
- **Step 3**, the consistency summary, runs last and writes `consistency_surface.csv` and `.tex`, under both SE types.

Random co-starter draws are off by default. To add them, set `MV_TIE_SEEDS="123 124 125 126 127 128 129 130 131 132"`.

## 5. Main-model paper run
```
OUT=output_full MAIN_FRAME=lead1n P_STEPS="10" bash run_paper.sh
```
Step 10 ends with the staying-out model on the main measure (fmid and mid): the unit-weight fit and the 1/n fit, with three-way SEs as the main inference. The bootstrap is off by default; `B_SO=1000` turns it on.

Output goes to `output_full/paper/stayout/<sample>_unit/` and `<sample>_1n/`.
