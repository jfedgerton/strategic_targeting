"""sim/abstract/make_world.py -- a simple abstract state system for the theory ABM (PI Dec 28 2026: "test the main spec with an abstract
simple world", 30 states).

Writes state_years.csv, ties.csv and dyads.csv in the format of sim/threshold_tournament/world_gz (read by tt.load_world), so
sim/bargain_tournament/bt.py runs on it unchanged with --world sim/abstract/world.

World (all settings fixed here, before any run; seed 123):
  30 states, 200 periods. Each state has a fixed position in the unit square and a fixed latent sociability z.
  Capability (log scale) M_it = mu_i + AR(1) noise (rho 0.9, innovation SD 0.2); mu_i ~ N(0, 1.5^2).
  Sociability z_i = RHO_MZ * std(mu_i) + sqrt(1 - RHO_MZ^2) e_i, RHO_MZ = 0.6 (the real system's capability-centrality correlation is 0.61).
  Tie strength w_ijt = logistic(-1.5 + z_i + z_j - 4 dist_ij + u_ijt), u ~ N(0, 0.5^2); kept as weights in (0, 1).
  Embeddedness R_it = log(mean tie strength of i); distance in km-like units (1000 x unit-square distance); contiguity = dist < 0.15.
"""
import argparse
import os

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "world"))
ap.add_argument("--n", type=int, default=30); ap.add_argument("--periods", type=int, default=200)
ap.add_argument("--rho_mz", type=float, default=0.6); ap.add_argument("--seed", type=int, default=123)
a = ap.parse_args()
rng = np.random.default_rng(a.seed); n, P = a.n, a.periods
os.makedirs(a.out, exist_ok=True)

pos = rng.uniform(size=(n, 2)); D = np.sqrt(((pos[:, None, :] - pos[None, :, :]) ** 2).sum(-1))
mu = rng.normal(0, 1.5, n); zs = (mu - mu.mean()) / mu.std()
z = a.rho_mz * zs + np.sqrt(1 - a.rho_mz ** 2) * rng.standard_normal(n)
M = mu.copy(); iu = np.triu_indices(n, 1)
SY, TI, DY = [], [], []
for t in range(P):
    year = 1800 + t
    M = mu + 0.9 * (M - mu) + rng.normal(0, 0.2, n)
    eta = -1.5 + z[:, None] + z[None, :] - 4 * D + rng.normal(0, 0.5, (n, n)); eta = (eta + eta.T) / 2
    W = 1 / (1 + np.exp(-eta)); np.fill_diagonal(W, 0.0)
    R = np.log(W.sum(1) / (n - 1))
    for i in range(n):
        SY.append((i + 1, year, M[i], R[i]))
    for i, j in zip(*iu):
        TI.append((i + 1, j + 1, year, W[i, j])); DY.append((i + 1, j + 1, year, 1000 * D[i, j], int(D[i, j] < 0.15)))
sy = pd.DataFrame(SY, columns=["ccode", "year", "M", "R"]); ti = pd.DataFrame(TI, columns=["a", "b", "year", "w"])
dy = pd.DataFrame(DY, columns=["c1", "c2", "year", "capdist", "contig"])
assert (ti.w > 0).all() and not sy.duplicated(["ccode", "year"]).any() and sy.notna().all().all()
sy.to_csv(f"{a.out}/state_years.csv", index=False); ti.to_csv(f"{a.out}/ties.csv", index=False); dy.to_csv(f"{a.out}/dyads.csv", index=False)
g = sy[sy.year == 1900]
print(f"world: {n} states x {P} periods -> {a.out}; corr(M, R) at 1900 = {np.corrcoef(g.M, g.R)[0, 1]:.2f}; "
      f"mean tie {ti.w.mean():.3f}; contiguous share {dy.contig.mean():.3f}")
