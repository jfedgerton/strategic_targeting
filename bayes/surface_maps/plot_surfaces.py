"""bayes/surface_maps/plot_surfaces.py -- within-stage targeting-surface significance maps (Dec 28 2026).

Reads surfaces_<MODEL>_b.csv / surfaces_<MODEL>_V.csv (written by export_surfaces.R) and draws
  fig_stage1_surfaces.png  1 x 3: coalition - no attack, coalition - solo, solo - no attack
  fig_stage2_surfaces.png  2 x 3: attacker-side / defender-side / co-originator - no join; defender - attacker-side,
                                  co-originator - attacker-side, co-originator - defender
Comparisons are within a stage only (stage-1 and stage-2 logit scales are not comparable).
For each panel: difference in utility at every (strength gap, embeddedness gap) on a grid, relative to a peer opponent
(gap 0, 0); SE from the joint covariance (Bayes: normal approximation to the posterior); one-sided P(difference > 0).
Unhatched = P > 0.95 (blue, first role higher) or P < 0.05 (orange, lower); hatched and faded = neither.
Default model: RUNG2C (Bayes rung 2c, AME), the richest specification with validated recovery.

Usage (repo root): python bayes/surface_maps/plot_surfaces.py [--model RUNG2C] [--out bayes/surface_maps]
Needs numpy, scipy, matplotlib, pandas.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("--model", default="RUNG2C", choices=["RUNG2C", "MAIN"])
ap.add_argument("--in_dir", default=HERE)
ap.add_argument("--out", default=HERE)
a = ap.parse_args()

# ---- coefficients and covariance ------------------------------------------------------------------------------------------------
ROLES = ["solo", "coal", "A", "B", "O"]; T5 = ["dM", "dM2", "dR", "dR2", "dMR"]
TERMS = [f"{r}:{t}" for r in ROLES for t in T5]
b = pd.read_csv(os.path.join(a.in_dir, f"surfaces_{a.model}_b.csv"))
V = pd.read_csv(os.path.join(a.in_dir, f"surfaces_{a.model}_V.csv")).set_index("term")
assert list(b["term"]) == TERMS, "coefficient order"
assert list(V.index) == TERMS and list(V.columns) == TERMS, "covariance order"
B = b["est"].to_numpy(float); V = V.to_numpy(float)
assert np.all(np.isfinite(B)) and np.all(np.isfinite(V))
assert np.allclose(V, V.T, atol=1e-8) and np.linalg.eigvalsh(V).min() > -1e-10, "covariance not symmetric PSD"
diag = np.array([-1, 1, 1, 1, -1]) @ (B[5:10] - B[0:5])
print(f"[{a.model}] coalition - solo at the diagonal (M -1, R +1): {diag:.3f}")

# ---- grid and differences ---------------------------------------------------------------------------------------------------------
g = np.linspace(-2.2, 2.2, 221); GM, GR = np.meshgrid(g, g)
Xf = np.stack([GM, GM ** 2, GR, GR ** 2, GM * GR], -1)
IDX = {r: i for i, r in enumerate(ROLES)}


def surfdiff(first, second):
    """first role minus second (None = staying out, i.e. the role's own surface): mean and one-sided P(> 0) on the grid."""
    D = np.zeros((5, 25)); i = IDX[first]; D[:, 5 * i:5 * i + 5] = np.eye(5)
    if second is not None:
        j = IDX[second]; D[:, 5 * j:5 * j + 5] -= np.eye(5)
    d = D @ B; Vd = D @ V @ D.T
    mu = Xf @ d
    se = np.sqrt(np.einsum("...i,ij,...j->...", Xf, Vd, Xf)); se[se == 0] = np.nan   # se = 0 only at the peer point (0, 0)
    return mu, norm.cdf(mu / se)


# ---- drawing ------------------------------------------------------------------------------------------------------------------------
BLUE, ORANGE = "#1F78B4", "#D95F02"
CMAP = LinearSegmentedColormap.from_list("ob", [ORANGE, "#FBE3CF", "#FFFFFF", "#D4E6F4", BLUE, "#08306B"], N=256)
VMAX = 4.0
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "hatch.color": "#A0A0A0", "hatch.linewidth": 0.35,
                     "savefig.bbox": "tight", "pdf.fonttype": 42})
LABEL = {"RUNG2C": "Bayes 2c (AME)", "MAIN": "Main model"}[a.model]
NOTE = f"{LABEL}. Unhatched = significant (blue higher, orange lower); hatched = no difference"


def draw(grid, fname, title, ylab):
    fig, axes = plt.subplots(len(grid), 3, figsize=(7.2, 2.6 * len(grid) + 0.3), sharex=True, sharey=True,
                             layout="constrained", squeeze=False)
    letters = iter("abcdefghi")
    for r, row in enumerate(grid):
        for c, (t, first, second) in enumerate(row):
            ax = axes[r, c]; mu, p = surfdiff(first, second)
            im = ax.pcolormesh(GM, GR, np.clip(mu, -VMAX, VMAX), cmap=CMAP, norm=TwoSlopeNorm(0, -VMAX, VMAX), shading="auto",
                               rasterized=True)
            ns = np.where((p > .05) & (p < .95), 1.0, np.nan)
            ax.contourf(GM, GR, ns, levels=[0.5, 1.5], colors="white", alpha=0.6)
            ax.contourf(GM, GR, ns, levels=[0.5, 1.5], colors="none", hatches=["///"])
            ax.contour(GM, GR, p, levels=[0.05, 0.95], colors="black", linewidths=0.8)
            ax.plot([-1.5, 1.5, 1.5, -1.5, -1.5], [-1.67, -1.67, 1.67, 1.67, -1.67], ls=":", lw=0.7, color="#444444")  # 5-95% of offered gaps
            ax.axhline(0, color="#999999", lw=0.4, zorder=0); ax.axvline(0, color="#999999", lw=0.4, zorder=0)
            ax.plot(-1, 1, "o", ms=4, mfc="black", mec="black")   # the diagonal point
            ax.set_title(f"({next(letters)}) {t}", pad=3, loc="left"); ax.set_aspect("equal")
            ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2); ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_yticks([-2, -1, 0, 1, 2])
        axes[r, 0].set_ylabel(ylab)
    axes[-1, 1].set_xlabel("Strength gap (negative = opponent stronger)")
    cb = fig.colorbar(im, ax=axes, shrink=0.7 if len(grid) > 1 else 0.8, pad=0.01)
    cb.set_label("Difference in utility\n(log-odds)"); cb.set_ticks([-4, -2, 0, 2, 4])
    fig.suptitle(title, fontsize=8, x=0.02, ha="left")
    path = os.path.join(a.out, fname); fig.savefig(path, dpi=300); plt.close(fig)
    print("wrote", path)


draw([[("Coalition − no attack", "coal", None), ("Coalition − solo", "coal", "solo"), ("Solo − no attack", "solo", None)]],
     "fig_stage1_surfaces.png", "Stage 1: initiators. " + NOTE, "Embeddedness gap, attacker − target\n(+ = target less embedded)")
draw([[("Attacker-side − no join", "A", None), ("Defender-side − no join", "B", None), ("Co-originator − no join", "O", None)],
      [("Defender − attacker-side", "B", "A"), ("Co-orig. − attacker-side", "O", "A"), ("Co-orig. − defender", "O", "B")]],
     "fig_stage2_surfaces.png", "Stage 2: joiners. " + NOTE, "Embeddedness gap, joiner − opponent\n(+ = opponent less embedded)")
print("PLOT_SURFACES_DONE")
