# Surface significance maps (Dec 28 2026)

Within-stage targeting surfaces and where roles differ significantly, from Bayes rung 2c (AME).

1. On Roar (repo root): `source roar/env.sh; module load gcc/13.4.0; Rscript bayes/surface_maps/export_surfaces.R`
   writes `surfaces_{MAIN,RUNG2C}_{b,V}.csv` (5 roles x 5 surface terms and the joint covariance).
2. Anywhere: `python bayes/surface_maps/plot_surfaces.py` (default `--model RUNG2C`) writes
   `fig_stage1_surfaces.png` (coalition - no attack, coalition - solo, solo - no attack) and
   `fig_stage2_surfaces.png` (each joiner role - no join; the three joiner pairs).

The committed CSVs are the Dec 28 export; the plot script reproduces the committed PNGs from them (coalition - solo diagonal 1.697).
Comparisons are within a stage only. Significance is one-sided at 0.95 / 0.05; Bayes panels use a normal approximation to the posterior.

## One figure per hypothesis (`plot_hypotheses.py`)

`python bayes/surface_maps/plot_hypotheses.py` writes `fig_H1ab_lines.png`, `fig_H2ab_lines.png` (AME surfaces along the strength gap,
the embeddedness gap and the diagonal, 90% bands), `fig_H2c_ties.png` (rung-2c tie coefficients, 95% intervals) and
`fig_H1c_realized.png`, `fig_H2d_realized.png` (realized shares with 95% bootstrap intervals, seed 123).
Extra inputs: `ties_RUNG2C.csv` (from `bayes/out_rung2b_fmid/rung2c_compare.csv`) and the realized tests
(see `bayes/realized/realized_tests.csv`, written by `realized_tests.R`). The script asserts the coalition - solo diagonal (1.697) before drawing.
