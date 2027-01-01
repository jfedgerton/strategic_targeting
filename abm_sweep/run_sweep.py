#!/usr/bin/env python3
"""Global sensitivity sweep for the strategic targeting ABM (v3c, empirically matched).

Stages (run in order; every stage resumes if interrupted):
  check   reference run (seed 123, defaults) must reproduce known row counts; records package versions
  morris  Morris elementary-effects screen over all 23 parameters, 5 seeds per point
  select  ranks parameters by Morris mu* for every hypothesis; writes a candidate list
  lhs     Latin hypercube over the parameters you approve (others fixed at v3c values), 5 seeds per draw
  plots   figures and summary tables from whatever stages have finished
Design seed 123; model seeds 123-127. See README.md for the exact commands."""
import argparse, json, os, sys, time, textwrap
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sweep_model as sm, sweep_runner as sr

NAMES = list(sr.RANGES)
HLAB = {"H1a_mat": "H1a material", "H1a_rel": "H1a relational", "H1b": "H1b strong and\npoorly embedded", "H1c_dM": "H1c material",
        "H1c_dR": "H1c relational", "H2a_mat": "H2a stronger side", "H2a_rel": "H2a embedded side", "H2b": "H2b strong x\nembedded side",
        "H2c": "H2c more tied\nside (by rule)", "H2d_str": "H2d alongside\nstronger", "H2d_emb": "H2d alongside\nembedded"}
HSHORT = {"H1a_mat": "H1a\nmat.", "H1a_rel": "H1a\nrel.", "H1b": "H1b", "H1c_dM": "H1c\nmat.", "H1c_dR": "H1c\nrel.", "H2a_mat": "H2a\nstr.",
          "H2a_rel": "H2a\nemb.", "H2b": "H2b", "H2c": "H2c", "H2d_str": "H2d\nstr.", "H2d_emb": "H2d\nemb."}
PLAB = {"sd_cap": "strength spread", "rho_cs": "corr(strength, sociability)", "rho_cv": "corr(strength, valuation)",
        "rho_sv": "corr(sociability, valuation)", "soc_slope": "sociability effect on ties", "contig_w": "contiguity effect on ties",
        "dist_w": "distance decay of ties", "density": "network density", "beta_a": "tie-weight shape", "damping": "PageRank damping",
        "choice_decay": "distance decay of choice set", "C": "war cost", "L": "extra cost of losing", "PI0": "leader premium",
        "MU": "choice noise", "U0": "outside option", "Q": "base-rate coalition belief", "TB": "reliability slope",
        "OBS": "information gain from embeddedness", "sig_flat": "baseline noise", "iq_slope": "coalition-visibility slope",
        "late_share": "late joiner share", "Bmax": "max spoils value"}
MEAS = {"raw": "PageRank on raw ties"}
# what each effect size measures, in words (SD = standard deviations of the strength or embeddedness scale; share = joining rate)
YLAB = {"H1a_mat": "coalition - solo: target strength\nabove the options (SD)",
        "H1a_rel": "coalition - solo: target embed-\ndedness above the options (SD)",
        "H1b": "coalition - solo: share of targets\nstronger but less embedded",
        "H1c_dM": "coalition strength minus\ntarget strength (SD)",
        "H1c_dR": "coalition embeddedness minus\ntarget embeddedness (SD)",
        "H2a_mat": "joining rate, stronger side\nminus weaker side",
        "H2a_rel": "joining rate, more embedded side\nminus less embedded side",
        "H2b": "extra joining when a side is\nstronger and more embedded",
        "H2c": "share of joiners on their\nmore-tied side, minus 0.5",
        "H2d_str": "share of joiners on the\nstronger side, minus 0.5",
        "H2d_emb": "share of joiners on the more\nembedded side, minus 0.5"}
SUPPORTS = {h: ("below 0 supports" if sm.WANT[h] < 0 else "above 0 supports") for h in sm.HK}
STAGES = [("Initiation", [h for h in sm.HK if h.startswith("H1")]), ("Joiners", [h for h in sm.HK if h.startswith("H2")])]
HPLAIN = {"H1a_mat": "coalitions pick stronger targets\nthan solo attackers",
          "H1a_rel": "coalitions pick less embedded targets\nthan solo attackers",
          "H1b": "coalitions pick targets that are\nstronger but less embedded",
          "H1c_dM": "coalitions are still stronger\nthan their targets",
          "H1c_dR": "coalitions are still more embedded\nthan their targets",
          "H2a_mat": "third parties join the stronger\nside more often",
          "H2a_rel": "third parties join the more embedded\nside more often",
          "H2b": "joining peaks when a side is both\nstronger and more embedded",
          "H2c": "joiners side with the state they share\nmore ties with (holds by rule)",
          "H2d_str": "joiners fight alongside\nthe stronger side",
          "H2d_emb": "joiners fight alongside\nthe more embedded side"}
XLAB = {"H1a_mat": "stronger\ntargets", "H1a_rel": "less\nembedded\ntargets", "H1b": "stronger,\nless\nembedded",
        "H1c_dM": "coalition\nstronger", "H1c_dR": "coalition\nmore\nembedded",
        "H2a_mat": "join\nstronger\nside", "H2a_rel": "join more\nembedded\nside", "H2b": "strong and\nembedded\nside",
        "H2c": "more tied\nside\n(by rule)", "H2d_str": "alongside\nstronger\nside", "H2d_emb": "alongside\nembedded\nside"}
DARK2 = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666"]

def problem(names):
    return {"num_vars": len(names), "names": names, "bounds": [list(sr.RANGES[k]) for k in names]}

def _same_design(path, meta):
    """Resuming reuses finished points by id, so a different design in the same folder would silently mix results: refuse."""
    if os.path.exists(path):
        old = json.load(open(path))
        assert old == json.loads(json.dumps(meta)), (f"{path} holds a different design ({old}). Use a new --out folder, "
                                                     f"or delete that stage's folder to start it over.")

# ---------------------------------------------------------------- stages
REF_ROWS = (3700, 1017, 1307)          # seed 123 at defaults on the reference machine (Linux aarch64, OpenBLAS, numpy 2.2.6)
REF = {"raw": dict(wars=1062, H1a_mat=0.40, H1a_rel=-0.07, H1b=0.14, H1c_dM=0.18, H1c_dR=1.55, H2a_mat=0.59, H2a_rel=0.53, H2b=0.19,
                   H2c=0.49, H2d_str=0.44, H2d_emb=0.45)}

def stage_check(out):
    os.makedirs(out, exist_ok=True); t0 = time.time()
    a = sm.run(123); b = sm.run(123)
    for x, y in zip(a, b): assert x.equals(y), "two runs with the same seed differ on this machine: results would not be reproducible"
    rows = tuple(len(x) for x in a)
    same = rows == REF_ROWS
    print(f"determinism: passed ({time.time()-t0:.1f}s for two runs)")
    print(f"seed 123 rows {rows}; reference machine {REF_ROWS}: {'identical' if same else 'different (floating-point differences between machines; see the 10-seed comparison)'}")
    fr = [sm.run(sd) for sd in range(123, 133)]; pooled, _ = sm.score_point(fr, list(range(123, 133))); warn = []
    for r in pooled:
        ref = REF[r["measure"]]
        line = "  ".join(f"{k} {r[k]:+.2f} (ref {ref[k]:+.2f})" for k in sm.HK)
        print(f"{r['measure']}: wars {r['wars']} (ref {ref['wars']})\n  {line}")
        warn += [f"{r['measure']} {k}" for k in sm.HK if abs(r[k] - ref[k]) > 0.10]
    v = sr.versions(); v.update(seed123_rows=rows, matches_reference=same); json.dump(v, open(f"{out}/versions.json", "w"), indent=1)
    print("WARNING, differs from reference by more than 0.10: " + ", ".join(warn) if warn else "10-seed defaults match the reference within 0.10")
    print(f"versions: {v}")

def stage_morris(out, traj, workers):
    from SALib.sample import morris as ms
    X = ms.sample(problem(NAMES), N=traj, num_levels=4, seed=123)
    os.makedirs(f"{out}/morris", exist_ok=True)
    meta = dict(trajectories=traj, num_levels=4, seed=123, names=NAMES, ranges={k: list(v) for k, v in sr.RANGES.items()})
    _same_design(f"{out}/morris/design.json", meta)
    np.save(f"{out}/morris/design.npy", X); json.dump(meta, open(f"{out}/morris/design.json", "w"), indent=1)
    pts = [(f"m_{i:05d}", dict(zip(NAMES, map(float, x)))) for i, x in enumerate(X)]
    sr.run_design("morris", pts, f"{out}/morris", workers)
    analyse_morris(out)

def analyse_morris(out):
    """Elementary effects computed step by step; a step is dropped only if either of its two points has a missing outcome."""
    X = np.load(f"{out}/morris/design.npy"); pooled, perseed, fails = sr.load(f"{out}/morris/results.jsonl")
    d = len(NAMES); pids = [f"m_{i:05d}" for i in range(len(X))]
    lo = np.array([sr.RANGES[k][0] for k in NAMES]); hi = np.array([sr.RANGES[k][1] for k in NAMES]); Xu = (X - lo) / (hi - lo)
    steps = []                                                           # (row a, row b, parameter index, signed step in unit scale)
    for t in range(len(X) // (d + 1)):
        for s_ in range(d):
            a, b = t * (d + 1) + s_, t * (d + 1) + s_ + 1; diff = Xu[b] - Xu[a]; j = int(np.argmax(np.abs(diff)))
            assert np.sum(np.abs(diff) > 1e-9) == 1, "Morris design step changes more than one parameter"
            steps.append((a, b, j, diff[j]))
    rng = np.random.default_rng(123); rows = []
    for meas in sm.MEASURES:
        P = pooled[pooled.measure == meas].set_index("pid")
        for h in sm.HK:
            y = np.array([P.at[q, h] if q in P.index else np.nan for q in pids], dtype=float)
            ee = {j: [] for j in range(d)}
            for a, b, j, dx in steps:
                if np.isfinite(y[a]) and np.isfinite(y[b]): ee[j].append((y[b] - y[a]) / dx)
            for j, k in enumerate(NAMES):
                e = np.array(ee[j]); n = len(e)
                if n < 3: rows.append(dict(measure=meas, hypothesis=h, param=k, n_effects=n)); continue
                boot = np.abs(e[rng.integers(0, n, size=(1000, n))]).mean(1)
                rows.append(dict(measure=meas, hypothesis=h, param=k, mu=e.mean(), mu_star=np.abs(e).mean(), sigma=e.std(ddof=1),
                                 mu_star_lo=np.quantile(boot, 0.025), mu_star_hi=np.quantile(boot, 0.975), n_effects=n,
                                 n_possible=len(X) // (d + 1)))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/morris_results.csv", index=False)
    fails.to_csv(f"{out}/morris_failures.csv", index=False)
    n_pts = len(pids); n_fail = len(fails); miss = 1 - R.n_effects.sum() / (len(R) * (len(X) // (d + 1)))
    print(f"[morris] {n_pts} points, {n_fail} failed runs ({n_fail/n_pts:.1%}); {miss:.1%} of elementary effects missing; results in morris_results.csv")

def stage_select(out, top):
    R = pd.read_csv(f"{out}/morris_results.csv")
    R["rank"] = R.groupby(["measure", "hypothesis"]).mu_star.rank(ascending=False, method="first")
    hit = R[R["rank"] <= top]
    tab = hit.groupby("param").agg(times_in_top=("rank", "size"), best_rank=("rank", "min")).sort_values(["times_in_top", "best_rank"], ascending=[False, True])
    tab["label"] = [PLAB[p] for p in tab.index]
    tab.to_csv(f"{out}/selected_params_table.csv")
    open(f"{out}/selected_params.txt", "w").write("\n".join(tab.index) + "\n")
    print(f"[select] parameters in the top {top} by mu* for any hypothesis and either measure: {len(tab)} of {len(NAMES)}")
    print(tab.to_string())
    print(f"\nEdit {out}/selected_params.txt if you want a different list, then run the lhs stage with --params-file.")

def stage_lhs(out, params, draws, workers):
    from scipy.stats import qmc
    bad = [p for p in params if p not in sr.RANGES]; assert not bad, f"unknown parameters {bad}"
    U = qmc.LatinHypercube(d=len(params), seed=123).random(draws)
    os.makedirs(f"{out}/lhs", exist_ok=True)
    meta = dict(draws=draws, seed=123, params=params, fixed={k: v for k, v in sm.P0.items() if k not in params},
                ranges={k: list(sr.RANGES[k]) for k in params})
    _same_design(f"{out}/lhs/design.json", meta)
    json.dump(meta, open(f"{out}/lhs/design.json", "w"), indent=1)
    pts = []
    for i, u in enumerate(U):
        par = {k: float(sr.RANGES[k][0] + u[j] * (sr.RANGES[k][1] - sr.RANGES[k][0])) for j, k in enumerate(params)}
        pts.append((f"l_{i:05d}", par))
    sr.run_design("lhs", pts, f"{out}/lhs", workers)
    analyse_lhs(out)

def prcc(X, y):
    """Partial rank correlation of each column of X with y."""
    Rx = X.rank().values; ry = pd.Series(y).rank().values; out = {}
    for j, c in enumerate(X.columns):
        Z = np.c_[np.ones(len(ry)), np.delete(Rx, j, axis=1)]
        ex = Rx[:, j] - Z @ np.linalg.lstsq(Z, Rx[:, j], rcond=None)[0]; ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
        out[c] = float(np.corrcoef(ex, ey)[0, 1])
    return out

def logit(Xs, yb, ridge=1e-4):
    X = np.c_[np.ones(len(yb)), Xs]; b = np.zeros(X.shape[1])
    for _ in range(100):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30))); W = p * (1 - p)
        step = np.linalg.solve((X * W[:, None]).T @ X + ridge * np.eye(len(b)), X.T @ (yb - p) - ridge * b); b += step
        if np.abs(step).max() < 1e-8: break
    return b

def analyse_lhs(out):
    info = json.load(open(f"{out}/lhs/design.json")); params = info["params"]
    pooled, perseed, fails = sr.load(f"{out}/lhs/results.jsonl")
    pooled.to_csv(f"{out}/lhs_pooled.csv", index=False)
    draws_tab = pd.concat([perseed.assign(failed=False), fails.assign(failed=True)], ignore_index=True)
    draws_tab.to_csv(f"{out}/lhs_draws.csv", index=False)
    total = info["draws"]; rates, pr, lg = [], [], []
    for meas in sm.MEASURES:
        P = pooled[pooled.measure == meas]
        for h in sm.HK:
            fin = P[np.isfinite(P[h])]
            rates.append(dict(measure=meas, hypothesis=h, holds=int(P[f"holds_{h}"].sum()), scored=len(fin), draws=total,
                              failed_runs=len(fails), share=P[f"holds_{h}"].sum() / total))
            if len(fin) > len(params) + 5:
                for k, v in prcc(fin[params], fin[h].values).items(): pr.append(dict(measure=meas, hypothesis=h, param=k, prcc=v, n=len(fin)))
                Xs = (fin[params] - fin[params].mean()) / fin[params].std(); b = logit(Xs.values, fin[f"holds_{h}"].astype(float).values)
                lg.append(dict(measure=meas, hypothesis=h, intercept=b[0], n=len(fin), **{f"b_{k}": v for k, v in zip(params, b[1:])}))
    pd.DataFrame(rates).to_csv(f"{out}/lhs_pass_rates.csv", index=False); pd.DataFrame(pr).to_csv(f"{out}/lhs_prcc.csv", index=False)
    pd.DataFrame(lg).to_csv(f"{out}/lhs_logit.csv", index=False)
    print(f"[lhs] {total} draws, {len(fails)} failed; pass rates (share of all draws):")
    print(pd.DataFrame(rates).pivot(index="hypothesis", columns="measure", values="share").round(2).to_string())

# ---------------------------------------------------------------- plots
def _style():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left", "pdf.fonttype": 42})
    return plt

def plot_morris(out, plt):
    R = pd.read_csv(f"{out}/morris_results.csv"); R = R[np.isfinite(R.mu_star) & (R.measure == "raw")]; nt = int(R.n_possible.max())
    fig = plt.figure(figsize=(7.2, 5.6), layout="constrained"); subs = fig.subfigures(2, 1, hspace=0.04)
    for sf, (lab, hs) in zip(subs, STAGES):
        axes = sf.subplots(1, 6)
        for ax, h in zip(axes, hs):
            d = R[R.hypothesis == h]
            ax.scatter(d.mu_star, d.sigma, s=12, color=DARK2[0], alpha=0.85, linewidths=0)
            top2 = d.nlargest(2, "mu_star")
            ax.scatter(top2.mu_star, top2.sigma, s=40, facecolors="none", edgecolors=DARK2[1], linewidths=1.0, zorder=3)
            ax.text(0.03, 0.98, "ringed:\n" + "\n".join(textwrap.fill(PLAB[q], 18) for q in top2.param), transform=ax.transAxes,
                    fontsize=5.5, va="top", ha="left", color=DARK2[1])
            ax.set_ylim(top=d.sigma.max() * 1.6)
            ax.set_title(HLAB[h], fontsize=7.5); ax.margins(0.15)
            ax.xaxis.set_major_locator(plt.MaxNLocator(2)); ax.yaxis.set_major_locator(plt.MaxNLocator(4))
        for ax in axes[len(hs):]: ax.axis("off")
        sf.suptitle(lab, x=0.01, ha="left", fontsize=9, fontweight="bold")
    fig.supxlabel("average influence on the effect size (mu*, mean absolute elementary effect)", fontsize=8)
    fig.supylabel("how much that influence varies (sigma)", fontsize=8)
    fig.savefig(f"{out}/morris_mu_star.png"); plt.close(fig)

def plot_lhs(out, plt):
    rates = pd.read_csv(f"{out}/lhs_pass_rates.csv"); pooled = pd.read_csv(f"{out}/lhs_pooled.csv")
    pr = pd.read_csv(f"{out}/lhs_prcc.csv") if os.path.getsize(f"{out}/lhs_prcc.csv") > 2 else pd.DataFrame()
    info = json.load(open(f"{out}/lhs/design.json")); params = info["params"]; total = info["draws"]
    # pass rates: one row, Initiation | Joiners; share of draws on y; conditional results (< 0.9) in a second colour and shape
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.5), layout="constrained", sharey=True, width_ratios=[5, 5])
    d = rates[rates.measure == "raw"].set_index("hypothesis")
    stages_fig = [(lab, [h for h in hs if h != "H2c"]) for lab, hs in STAGES]   # H2c holds by construction (D8 siding rule): text, not figure
    for ax, (lab, hs) in zip(axes, stages_fig):
        x = np.arange(len(hs)); v = d.loc[hs, "share"].values; cond = v < 0.9
        ax.vlines(x, 0, v, color="#c9c9c9", lw=1.4, zorder=1)
        ax.scatter(x[~cond], v[~cond], color=DARK2[0], s=42, marker="o", zorder=3, label="holds in 90% of draws or more")
        ax.scatter(x[cond], v[cond], color=DARK2[1], s=48, marker="D", zorder=3, label="conditional on parameters")
        for x_, v_, c_ in zip(x, v, cond):
            ax.text(x_ + 0.12, v_ - 0.035, f"{v_:.2f}", ha="left", va="top", fontsize=7, color=DARK2[1] if c_ else "#555555")
        ax.set_xticks(x, [XLAB[h] for h in hs], fontsize=7); ax.set_xlim(-0.6, len(hs) - 0.4)
        ax.set_title(lab, fontweight="bold"); ax.tick_params(axis="x", length=0)
        ax.spines["bottom"].set_visible(False); ax.yaxis.grid(True, color="#eeeeee", zorder=0)
    axes[0].set_ylim(0, 1.05); axes[0].set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", ".25", ".50", ".75", "1"])
    axes[0].set_ylabel(f"share of {total} parameter draws\nin which the direction holds")
    h_, l_ = axes[0].get_legend_handles_labels()
    fig.legend(h_, l_, loc="outside lower center", ncols=2, fontsize=7)
    fig.savefig(f"{out}/lhs_pass_rates.png"); plt.close(fig)
    if pr.empty:
        print("[plots] too few draws for partial rank correlations; heatmap and boundary figures skipped"); return
    # PRCC heatmap, H1 and H2 side by side
    M = pr[pr.measure == "raw"].pivot(index="param", columns="hypothesis", values="prcc").reindex(index=params)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 0.28 * len(params) + 1.6), layout="constrained", sharey=True,
                             width_ratios=[len(STAGES[0][1]), len(STAGES[1][1])])
    for ax, (lab, hs) in zip(axes, STAGES):
        V = M[hs].values; im = ax.imshow(V, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
        for i in range(V.shape[0]):
            for j in range(V.shape[1]):
                v = V[i, j]
                if np.isfinite(v): ax.text(j, i, f"{v:.2f}".replace("0.", "."), ha="center", va="center", fontsize=7, color="white" if abs(v) > 0.55 else "black")
        ax.set_xticks(range(len(hs)), [HSHORT[h] for h in hs]); ax.set_title(lab, fontweight="bold"); ax.tick_params(length=0)
        for s_ in ax.spines.values(): s_.set_visible(False)
    axes[0].set_yticks(range(len(params)), [PLAB[q] for q in params])
    cb = fig.colorbar(im, ax=axes, shrink=0.6, ticks=[-1, -0.5, 0, 0.5, 1]); cb.set_label("partial rank correlation with effect size")
    fig.savefig(f"{out}/lhs_prcc_heatmap.png"); plt.close(fig)
    # boundaries: fragile hypotheses against their two strongest parameters
    rn = rates[rates.measure == "raw"].set_index("hypothesis").share
    frag = [h for h in sm.HK if rn[h] < 0.9][:4]
    if not frag: print("[plots] no hypothesis below 90%; lhs_boundaries.png skipped"); return
    P = pooled[pooled.measure == "raw"]
    fig, axes = plt.subplots(len(frag), 2, figsize=(6.4, 2.0 * len(frag) + 0.4), layout="constrained", squeeze=False)
    for r_, h in enumerate(frag):
        top = pr[(pr.measure == "raw") & (pr.hypothesis == h)].assign(a=lambda d: d.prcc.abs()).nlargest(2, "a")
        for c_, (_, t) in enumerate(top.iterrows()):
            ax = axes[r_, c_]; d = P[np.isfinite(P[h])]
            ax.scatter(d[t.param], d[h], s=4, color="#999999", alpha=0.35, linewidths=0)
            bins = np.linspace(*sr.RANGES[t.param], 11); mid = (bins[1:] + bins[:-1]) / 2
            m = [d[(d[t.param] >= a) & (d[t.param] < b)][h].mean() for a, b in zip(bins[:-1], bins[1:])]
            ax.plot(mid, m, color=DARK2[c_], marker="os"[c_], ms=3.5, lw=1.3)
            ax.axhline(0, color="black", lw=0.6, ls="--"); ax.axvline(sm.P0[t.param], color="#666666", lw=0.6, ls=":")
            stage = "initiation" if h.startswith("H1") else "joiners"
            ax.set_xlabel(PLAB[t.param]); ax.set_title(f"{HLAB[h].replace(chr(10), ' ')} ({stage})\n{SUPPORTS[h]}; PRCC {t.prcc:+.2f}", fontsize=7.5)
            if c_ == 0: ax.set_ylabel(YLAB[h], fontsize=7)
    fig.suptitle(f"n = {len(P)} draws; grey = one draw; line = binned mean; dotted = v3c value; dashed = no effect", fontsize=7, x=0.01, ha="left")
    fig.savefig(f"{out}/lhs_boundaries.png"); plt.close(fig)

def stage_plots(out):
    plt = _style(); made = []
    if os.path.exists(f"{out}/morris_results.csv"): plot_morris(out, plt); made.append("morris_mu_star.png")
    if os.path.exists(f"{out}/lhs/results.jsonl"):
        analyse_lhs(out); plot_lhs(out, plt); made += ["lhs_pass_rates.png", "lhs_prcc_heatmap.png", "lhs_boundaries.png"]
    print("[plots] written:", ", ".join(f for f in made if os.path.exists(f"{out}/{f}")))

if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--stage", required=True, choices=["check", "morris", "select", "lhs", "plots"])
    a.add_argument("--out", default=os.path.join(HERE, "out"))
    a.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    a.add_argument("--trajectories", type=int, default=50)
    a.add_argument("--top", type=int, default=8)
    a.add_argument("--draws", type=int, default=1000)
    a.add_argument("--params", default=None, help="comma-separated parameters for the lhs stage")
    a.add_argument("--params-file", default=None, help="file with one parameter per line (e.g. out/selected_params.txt)")
    g = a.parse_args(); t0 = time.time()
    if g.stage == "check": stage_check(g.out)
    elif g.stage == "morris": stage_morris(g.out, g.trajectories, g.workers)
    elif g.stage == "select": stage_select(g.out, g.top)
    elif g.stage == "lhs":
        ps = g.params.split(",") if g.params else [l.strip() for l in open(g.params_file) if l.strip()] if g.params_file else None
        assert ps, "give --params or --params-file"
        stage_lhs(g.out, ps, g.draws, g.workers)
    elif g.stage == "plots": stage_plots(g.out)
    print(f"done in {(time.time()-t0)/60:.1f} min")
