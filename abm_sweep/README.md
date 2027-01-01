# ABM global sensitivity sweep (strategic targeting, v3c empirically matched)

What this is: the abstract targeting ABM (v3b plus three simplifications kept in the Dec 31 ladder: no major-power discount, 10 candidate
targets, coalition anticipation KAP = 1), with stage-1 co-originator rows weighted 1/n. Embeddedness is log PageRank on the raw tie network, following the book measure
(raw ties, no expected-tie adjustment). Every model constant is a parameter; `sweep_runner.RANGES` gives
its range (50-150% of the v3c value; correlations 0-0.6; late share 0.25-0.75; PageRank damping 0.6-0.95).

Seeds: designs use 123; every design point runs model seeds 123-127. A hypothesis "holds" in a point if its pooled effect has the
hypothesized sign over those 5 seeds. Failed points count as not holding and are listed in the failures files.

## Setup (once)

    cd ~/github/strategic_targeting/abm_sweep
    python3 --version                      # 3.10 to 3.13 (the pins have wheels for these)
    python3 -m venv ~/.venvs/abm_sweep
    source ~/.venvs/abm_sweep/bin/activate
    pip install -r requirements.txt

## Run (about 15 minutes in all on 16 cores)

    source ~/.venvs/abm_sweep/bin/activate
    cd ~/github/strategic_targeting/abm_sweep
    python run_sweep.py --stage check                                  # must pass: reproduces the reference run, writes out/versions.json
    python run_sweep.py --stage morris --trajectories 50 --workers 16  # 1,200 points x 5 seeds, about 6 min
    python run_sweep.py --stage select                                 # writes out/selected_params.txt; review it before the next step
    python run_sweep.py --stage lhs --params-file out/selected_params.txt --draws 1000 --workers 16   # about 6 min
    python run_sweep.py --stage plots

Every stage resumes after an interruption (rerun the same command). Rerunning a stage with a different design in the same `--out`
folder is refused; use a new `--out` folder instead.

## Outputs (in out/)

- `versions.json`: Python, platform and package versions of the run.
- `morris/results.jsonl`, `lhs/results.jsonl`: one line per design point (parameters, pooled and per-seed scores, errors).
- `morris_results.csv`: mu, mu*, sigma and a bootstrap 95% interval for mu* per parameter x hypothesis, with the number of
  elementary effects used (a step is dropped only if one of its two points has a missing outcome, such as no coalition wars).
- `selected_params.txt`, `selected_params_table.csv`: parameters in the top 8 by mu* for any hypothesis.
- `lhs_pooled.csv` (one row per draw), `lhs_draws.csv` (one row per draw and seed; failures included),
  `lhs_pass_rates.csv`, `lhs_prcc.csv` (partial rank correlations), `lhs_logit.csv` (logit of "holds" on standardised parameters).
- Figures: `morris_mu_star.png`, `lhs_pass_rates.png`, `lhs_prcc_heatmap.png`, `lhs_boundaries.png`.

## Notes

- Forward computational sensitivity analysis of a simulation, not causal identification; stability across parameters is not evidence
  that the mechanism operates in the observed data.
- H2c holds by construction (D8 siding rule) and is reported for completeness.
- Exact numbers need the pinned numpy; `--stage check` stops if the reference run differs.
