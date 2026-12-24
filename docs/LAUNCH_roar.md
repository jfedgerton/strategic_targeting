# Running the multiverse on Roar (Dec 24, 2026)

Plan: Claude Doc "Run the multiverse on Roar as Slurm job arrays". Branch `targeting-multiverse-wip`. Jobs run on the free `open` partition (preemptible, requeued) and never on an allocation without a go-ahead. **Never cancel jobs unless Jared says so.**

The scripts are in `roar/`:
- `mv_setup.sbatch` builds the variant dumps (run_multiverse.sh step 1) and the dyad-year file, and records the R environment.
- `mv_tasks.sh` writes the task lists `tasks_sweep.tsv`, `tasks_so.tsv` and `tasks_tw.tsv` in `$MV/roar/`, with the task counts and a cost estimate.
- `mv_array.sbatch` runs one array element per task line through `mv_run.sh`. Tasks already OK at this commit are skipped. Status files go to `$MV/roar/status/` and logs to `$MV/roar/logs/`.
- `mv_gather.sbatch` writes the task census, the staying-out and two-way summaries and the consistency summary (`roar/mv_gather.R`).
- `env.sh` sets the R module (`R_MODULE`).

## 1. On the Mac: build the stage-2 inputs

```bash
cd ~/strategic_targeting_multiverse   # the repo; output_full is the finished run_all.sh folder
OUT=output_full S2_STEPS="1 2" bash run_stage2.sh
```

Step 1 writes the edge files and step 2 writes the stage-2 builds for every window × {fmid, mid}. Do not run steps 3 onwards, which the Roar arrays replace.

## 2. Copy the inputs to Roar

Set `ROAR_REPO` to the repo's path in `jfe4_collab` on Roar.

```bash
rsync -avP --exclude 'multiverse*' output_full/ jfe4@submit.hpc.psu.edu:$ROAR_REPO/output_full/
```

This copies positions, dumps, `stage2/{edges,builds}`, `layers_dy.rds` and `.created_by_run_all`.

## 3. On Roar: code and environment

```bash
cd $ROAR_REPO && git fetch && git checkout targeting-multiverse-wip && git pull
module avail r                        # pick the R 4.x module; put it in roar/env.sh as R_MODULE="..." (or export R_MODULE)
mkdir -p roar_logs
```

## 4. Mechanics check (about 6 tasks, main measure, window 1, fatal MIDs)

```bash
MVC=output_full/multiverse_roarcheck
OUT=output_full MV_DIR=$MVC MV_MODELS="A_lead1n A_lead1n_one" MV_WINDOWS=1 sbatch --export=ALL roar/mv_setup.sbatch
# after it finishes (MV_SETUP_DONE in roar_logs/mv_setup_<id>.out):
OUT=output_full MV_DIR=$MVC MV_CHECK=1 bash roar/mv_tasks.sh
sbatch --export=ALL,TASKS=$MVC/roar/tasks_sweep.tsv --array=1-3 roar/mv_array.sbatch
sbatch --export=ALL,TASKS=$MVC/roar/tasks_so.tsv --array=1-2 roar/mv_array.sbatch
sbatch --export=ALL,TASKS=$MVC/roar/tasks_tw.tsv --array=1-1 --mem=16G --time=24:00:00 roar/mv_array.sbatch
sbatch --export=ALL,MV=$MVC --dependency=afterany:<id1>:<id2>:<id3> roar/mv_gather.sbatch
```

The check passes if three things hold.
1. Every task has an `.ok` status (the census in `$MVC/summary/roar_census.csv`).
2. The main sweep cell reproduces the cloud run at commit c131add. The stage-1 coalition minus single-initiator contrasts (S1NF) are M at −1 0.76, diagonal 1.91 and interaction −0.68. The stage-2 ties are A 2.73 and B 2.11 / −2.84.
3. The consistency summary runs (`MV_GATHER_DONE`).

The gather job also reports task times and memory, which size the full run.

## 5. Full run (after Jared's go-ahead, with the task counts and `get_balance` shown first)

```bash
MV=output_full/multiverse_roar
OUT=output_full MV_DIR=$MV MV_MODELS="A A_lead1 B C A_dispwt B_dispwt C_dispwt A_dropcoal B_dropcoal C_dropcoal A_leadonly A_leadentry A_leadseq A_lead1n A_lead1n_dec A_lead1n_one" sbatch --export=ALL roar/mv_setup.sbatch
# WAIT until the setup job has finished with MV_SETUP_DONE in roar_logs/mv_setup_<id>.out (GPT G-063): the task builder needs its dumps and dyad file
OUT=output_full MV_DIR=$MV bash roar/mv_tasks.sh      # prints the counts and the estimate
sbatch --export=ALL,TASKS=$MV/roar/tasks_sweep.tsv --array=1-<N_sweep>%100 roar/mv_array.sbatch
sbatch --export=ALL,TASKS=$MV/roar/tasks_so.tsv --array=1-<N_so>%100 roar/mv_array.sbatch
sbatch --export=ALL,TASKS=$MV/roar/tasks_tw.tsv --array=1-<N_tw>%20 --mem=16G --time=24:00:00 roar/mv_array.sbatch
sbatch --export=ALL,MV=$MV --dependency=afterany:<ids> roar/mv_gather.sbatch
```

Reruns are safe. Resubmit only the failed array indices (from the census), with `--array=<i>,<j>,...`. A task is skipped only when its status records the same fingerprint (command, code and inputs). After any code change, rebuild the lists with `roar/mv_tasks.sh`; `mv_run.sh` refuses to run a list built from other code. The gather job summarizes only this run's listed, successful tasks. Pull new code only when no job of this run is running, because bash and Rscript read their scripts as they go.
