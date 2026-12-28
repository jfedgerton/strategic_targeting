"""bayes/surface_maps/plot_hypotheses.py -- one figure per hypothesis (Dec 28 2026).

  fig_H1ab_lines.png    H1a-b  coalition - solo utility along the strength gap, the embeddedness gap and the diagonal
  fig_H2ab_lines.png    H2a-b  each joiner role vs not joining, same three slices (facet grid: roles x slices)
  fig_H2c_ties.png      H2c    ties to the side joined and to the opposing side, by joiner role
  fig_H1c_realized.png  H1c    wars actually fought: share against a weaker / less embedded target, and the mean gaps, solo vs coalition
  fig_H2d_realized.png  H2d    joins actually made: share against a weaker / less embedded opponent, and the mean gaps, by joiner role
The surface maps (H1b, H2b as maps) are drawn by plot_surfaces.py.

Inputs (this folder): surfaces_RUNG2C_{b,V}.csv (export_surfaces.R), ties_RUNG2C.csv (rung-2c posterior summaries of the stage-2
tie coefficients, from bayes/out_rung2b_fmid/rung2c_compare.csv), realized_shares.csv (realized-position shares with 95% bootstrap
intervals of choices within role, seed 123; results/positions_role_goal.csv, goal == "All").
Model lines use the rung-2c (AME) posterior, normal approximation, 90% bands = the one-sided 5% test.

Usage (repo root): python bayes/surface_maps/plot_hypotheses.py [--out bayes/surface_maps]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(); ap.add_argument("--in_dir", default=HERE); ap.add_argument("--out", default=HERE); a = ap.parse_args()
plt.rcParams.update({"font.size": 9, "axes.titlesize": 8, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight", "pdf.fonttype": 42})
D2 = ["#1B9E77", "#D95F02", "#7570B3"]; LS = ["-", "--", ":"]; MK = ["o", "s", "^"]   # Dark2 + line types + shapes

# ---- surfaces ------------------------------------------------------------------------------------------------------------------------
ROLES = ["solo", "coal", "A", "B", "O"]; T5 = ["dM", "dM2", "dR", "dR2", "dMR"]; TERMS = [f"{r}:{t}" for r in ROLES for t in T5]
b = pd.read_csv(os.path.join(a.in_dir, "surfaces_RUNG2C_b.csv")); V = pd.read_csv(os.path.join(a.in_dir, "surfaces_RUNG2C_V.csv")).set_index("term")
assert list(b.term) == TERMS and list(V.index) == TERMS and list(V.columns) == TERMS
B = b.est.to_numpy(float); V = V.to_numpy(float)
assert np.allclose(V, V.T, atol=1e-8) and np.linalg.eigvalsh(V).min() > -1e-10
IDX = {r: i for i, r in enumerate(ROLES)}


def line(first, second, path):
    """first role minus second (None = not attacking / not joining) along a path of (dM, dR) points: mean and SE."""
    D = np.zeros((5, 25)); i = IDX[first]; D[:, 5 * i:5 * i + 5] = np.eye(5)
    if second is not None:
        j = IDX[second]; D[:, 5 * j:5 * j + 5] -= np.eye(5)
    d = D @ B; Vd = D @ V @ D.T
    X = np.column_stack([path[:, 0], path[:, 0] ** 2, path[:, 1], path[:, 1] ** 2, path[:, 0] * path[:, 1]])
    return X @ d, np.sqrt(np.einsum("ij,jk,ik->i", X, Vd, X))


t = np.linspace(-2, 2, 161); td = np.linspace(0, 2, 81)
SL = {"strength": np.column_stack([t, 0 * t]), "embed": np.column_stack([0 * t, t]), "diag": np.column_stack([-td, td])}
SLAB = {"strength": ("Strength gap\n(− = opponent stronger)", "Strength (embeddedness at parity)"),
        "embed": ("Embeddedness gap\n(+ = opponent less embedded)", "Embeddedness (strength at parity)"),
        "diag": ("Steps along diagonal\n(stronger, less embedded)", "Both together")}
mu, se = line("coal", "solo", SL["diag"][[40]]); print(f"coalition - solo at the diagonal point: {mu[0]:.3f}")
assert abs(mu[0] - 1.697) < 0.01, "diagonal check against the reported value"


def slicegrid(series, fname):
    nr = len(series)
    fig, axes = plt.subplots(nr, 3, figsize=(7.2, 1.9 * nr + 0.6), sharey=True, sharex="col", layout="constrained", squeeze=False)
    for r, (name, first, second) in enumerate(series):
        for c, s in enumerate(["strength", "embed", "diag"]):
            ax = axes[r, c]; pth = SL[s]; x = pth[:, 0] if s == "strength" else pth[:, 1]
            m, e = line(first, second, pth)
            ax.fill_between(x, m - 1.645 * e, m + 1.645 * e, color=D2[r], alpha=0.2, lw=0)
            ax.plot(x, m, color=D2[r], ls=LS[r], lw=1.6, marker=MK[r], markevery=20, ms=3.5)
            ax.axhline(0, color="#6B6B6B", lw=0.7)
            if r == 0: ax.set_title(SLAB[s][1])
            if r == nr - 1: ax.set_xlabel(SLAB[s][0])
            if c == 2: ax.yaxis.set_label_position("right"); ax.set_ylabel(name, rotation=270, labelpad=12, fontsize=8)
        axes[r, 0].set_ylabel("Utility (log-odds)")
    p = os.path.join(a.out, fname); fig.savefig(p, dpi=300); plt.close(fig); print("wrote", p)


slicegrid([("Coalition − solo", "coal", "solo")], "fig_H1ab_lines.png")


def slicerow(series, fname):
    """all roles overlaid in one row of three slices (Dark2 colour + line type + marker per role), legend below."""
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True, layout="constrained")
    for c, s in enumerate(["strength", "embed", "diag"]):
        ax = axes[c]; pth = SL[s]; x = pth[:, 0] if s == "strength" else pth[:, 1]
        for r, (name, first, second) in enumerate(series):
            m, e = line(first, second, pth)
            ax.fill_between(x, m - 1.645 * e, m + 1.645 * e, color=D2[r], alpha=0.15, lw=0)
            ax.plot(x, m, color=D2[r], ls=LS[r], lw=1.6, marker=MK[r], markevery=20, ms=3.5, label=name)
        ax.axhline(0, color="#6B6B6B", lw=0.7); ax.set_title(SLAB[s][1]); ax.set_xlabel(SLAB[s][0])
    axes[0].set_ylabel("Utility of joining vs not\n(log-odds)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=len(series), frameon=False)
    p = os.path.join(a.out, fname); fig.savefig(p, dpi=300); plt.close(fig); print("wrote", p)


slicerow([("Attacker-side", "A", None), ("Defender-side", "B", None), ("Co-originator", "O", None)], "fig_H2ab_lines.png")

# ---- H2c ties ------------------------------------------------------------------------------------------------------------------------
T = pd.read_csv(os.path.join(a.in_dir, "ties_RUNG2C.csv"))
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.2), sharey=True, layout="constrained")
for ax, tie in zip(axes, ["Ties to own side", "Ties to opposing side"]):
    sub = T[T.tie == tie].reset_index(drop=True); assert len(sub) == 3
    for j, r in sub.iterrows():
        ax.errorbar(r["mean"], j, xerr=[[r["mean"] - r.lo], [r.hi - r["mean"]]], fmt=MK[j], color=D2[j], ms=6, capsize=3, lw=1.4)
        ax.text(r.hi + 0.03, j, f"{r['mean']:.2f}", va="center", fontsize=7)
    ax.axvline(0, color="#6B6B6B", lw=0.8); ax.set_title(tie); ax.set_xlabel("Effect on joining that side (log-odds per SD)")
    ax.set_yticks(range(3)); ax.set_yticklabels(list(sub.role)); ax.set_ylim(-0.6, 2.6); ax.invert_yaxis(); ax.set_xlim(-0.75, 0.95)
p = os.path.join(a.out, "fig_H2c_ties.png"); fig.savefig(p, dpi=300); plt.close(fig); print("wrote", p)

# ---- H1c and H2d realized shares with benchmarks -------------------------------------------------------------------------------------
# ../realized/realized_tests.csv (bayes/realized/realized_tests.R): realized share with a war-clustered 95% bootstrap interval; "chance" =
# expected share if the opponent were drawn at random from the options actually available; "model" = rung-2c posterior predictive (95%).
R = pd.read_csv(os.path.join(a.in_dir, "..", "realized", "realized_tests.csv"))
assert set(R.measure) == {"weak", "lessemb"} and len(R) == 12


G = pd.read_csv(os.path.join(a.in_dir, "..", "realized", "realized_gaps.csv"))   # realized_gaps.R: mean gaps, war-clustered 95% CIs


def sharefig(stage, roles, fname, titles):
    """Top row: share of choices against a weaker / less embedded opponent. Bottom row: mean gap (same direction, per SD of the
    gap over all stage-1 alternatives), realized with war-clustered 95% CI, and the mean over the options available."""
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 2 * (0.8 * len(roles) + 0.9) + 0.6), sharey="row", layout="constrained")
    for col, (v, dim) in enumerate([("weak", "material"), ("lessemb", "relational")]):
        ax = axes[0, col]
        for j, (rl, short) in enumerate(roles):
            r = R[(R.stage == stage) & (R.role == rl) & (R.measure == v)]; assert len(r) == 1; r = r.iloc[0]
            c = D2[j] if j < 3 else "#4D4D4D"; mk = MK[j] if j < 3 else "D"
            ax.errorbar(r.share, j, xerr=[[r.share - r.lo], [r.hi - r.share]], fmt=mk, color=c, ms=6, capsize=3, lw=1.4,
                        label="Realized (95%, war-clustered)" if j == 0 else None)
            if pd.notna(r.avail):
                ax.plot(r.avail, j - 0.28, "D", mfc="white", mec="black", ms=5, label="Available options (chance)")
            if pd.notna(r.pp):
                ax.errorbar(r.pp, j + 0.28, xerr=[[r.pp - r.pp_lo], [r.pp_hi - r.pp]], fmt="x", color="black", ms=5, capsize=2, lw=0.9,
                            label="Model prediction (95%)")
        ax.axvline(0.5, color="#6B6B6B", lw=0.8, ls="--"); ax.set_xlim(0.25, 1.0); ax.set_title(titles[v]); ax.set_xlabel("Share of choices")
        ax = axes[1, col]
        for j, (rl, short) in enumerate(roles):
            g = G[(G.stage == stage) & (G.role == rl)]
            r = g[g.what == f"{dim}: realized mean gap"]; assert len(r) == 1, (rl, dim); r = r.iloc[0]
            c = D2[j] if j < 3 else "#4D4D4D"; mk = MK[j] if j < 3 else "D"
            ax.errorbar(r.est_sd, j, xerr=[[r.est_sd - r.lo_sd], [r.hi_sd - r.est_sd]], fmt=mk, color=c, ms=6, capsize=3, lw=1.4)
            av = g[g.what == f"{dim}: available mean gap"]
            if len(av):
                ax.plot(av.est_sd.iloc[0], j - 0.28, "D", mfc="white", mec="black", ms=5)
        ax.axvline(0.0, color="#6B6B6B", lw=0.8, ls="--")
        ax.set_title({"material": "Mean strength gap (> 0: opponent weaker)", "relational": "Mean embeddedness gap (> 0: opponent less embedded)"}[dim])
        ax.set_xlabel("Gap, SD units")
    for row in range(2):
        ax = axes[row, 0]
        ax.set_yticks(range(len(roles))); ax.set_yticklabels([f"{s}\n(n = {int(R[(R.stage == stage) & (R.role == rl)].n.iloc[0])})" for rl, s in roles])
        for c in range(2):
            axes[row, c].set_ylim(-0.7, len(roles) - 0.3)
        ax.invert_yaxis()
    h, l = [], []
    for ax in axes[0]:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l: h.append(hh); l.append(ll)
    fig.legend(h, l, loc="outside lower center", ncols=3, frameon=False, fontsize=7)
    p = os.path.join(a.out, fname); fig.savefig(p, dpi=300); plt.close(fig); print("wrote", p)


sharefig(1, [("Solo", "Solo"), ("Coalition", "Coalition")], "fig_H1c_realized.png",
         {"weak": "Wars against a weaker target", "lessemb": "Wars against a less embedded target"})
sharefig(2, [("Attacker-side", "Attacker-side"), ("Defender-side", "Defender-side"), ("Co-originator", "Co-originator"),
             ("A and B pooled", "Attacker- and\ndefender-side")], "fig_H2d_realized.png",
         {"weak": "Joins against a weaker opponent", "lessemb": "Joins against a less embedded opponent"})
print("PLOT_HYPOTHESES_DONE")
