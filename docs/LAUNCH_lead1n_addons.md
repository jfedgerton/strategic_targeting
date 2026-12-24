# Launch note: lead1n decision grid (Dec 24, 2026)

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
git log --oneline -1          # expect the Dec 24 decision-grid commit or later
```

## 2. Mechanics check (one window, the six book measures; about 15–20 min on 8 cores)
```
OUT=output_v5 MV_STEPS="1 2 5 3" MV_MODELS="A_lead1n A_lead1n_one" MV_WINDOWS="1" MV_MAX_CELLS=2 \
  MV_POS="positions_core_BOOKraw_ptadesta.rds" MV_SO_PAR=8 bash run_multiverse.sh
```
Expect `S2_SWEEP_DONE`, `STAYOUT_SUMMARY` and `CONSISTENCY_DONE`. Check these cells:
- **Between targets, main measure, w1, fmid** (`sweep/A_lead1n/w1_fmid/cells_*.csv`, coal−bil): S1NF material 1.10, diagonal 2.19, interaction −0.69. S1NFD (dispute SE) material SE 0.46.
- **Between targets, drop dispute 31** (`A_lead1n_o-drop31`): material 0.99, diagonal 1.94, interaction −0.63.
- **Staying out, main tier** (`summary/stayout_all.csv`, `config` = `t-each_w-unit_d-none_c-full_r0.25`): material 1.12, diagonal 2.31, interaction −0.58.

Then delete the check's folders, so the full run starts clean:
```
rm -rf output_v5/multiverse/sweep/A_lead1n output_v5/multiverse/sweep/A_lead1n_o-* output_v5/multiverse/stayout
```

## 3. Full run of the decision grid (resumable, so rerun the same command after a stop)
```
OUT=output_v5 MV_STEPS="1 2 4 5 3" MV_MODELS="A_lead1n A_lead1n_dec A_lead1n_one A_leadseq" MV_SO_PAR=12 bash run_multiverse.sh
```
- **Step 1** builds the lead1n dumps and the `leadseq` dumps. In `leadseq`, every COW originator is a decision, weighted 1/(states already on the side + states entering that month).
- **Step 2** runs the between-target model:
  - main tier `A_lead1n` on all measures;
  - decision tier `A_lead1n_t-<tie>_w-<weight>` on the named measures (13 configurations);
  - one-at-a-time `A_lead1n_o-drop31` and `A_lead1n_o-ctrlnone`;
  - the sequential entry frame `A_leadseq` (named measures).

  The main tier and the drop-31 cells also fit stage 2 alone (stages `S2ALONE` and `S2ALONEW`).
- **Step 4** runs the two-way loop on lead1n (`twoway_lead1n/`).
- **Step 5** runs the staying-out model: the main tier on all measures, 12 decision configurations (including `leadseq`) and 4 one-at-a-time changes on the named measures. The staying-out model shares stage 2 with the between-target cells.
- **Step 3**, the consistency summary, runs last and writes `consistency_surface.csv` and `.tex`, under both SE types.

Random co-starter draws are off by default. To add them, set `MV_TIE_SEEDS="123 124 125 126 127 128 129 130 131 132"`.

## 4. Main-model paper run
```
OUT=output_v5 MAIN_FRAME=lead1n P_STEPS="10" bash run_paper.sh
```
Step 10 ends with the staying-out model on the main measure (fmid and mid): the unit-weight fit and the 1/n fit, with three-way SEs as the main inference. The bootstrap is off by default; `B_SO=1000` turns it on.

Output goes to `output_v5/paper/stayout/<sample>_unit/` and `<sample>_1n/`.
