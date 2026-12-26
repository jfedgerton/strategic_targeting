## bayes/rung1_recovery.py -- recovery simulation for rung 1 (bayes/rung1.stan: grand-mean surface + role deviations + role scales), Dec 26 2026.
## Same simulator as bayes/rung0_recovery.py; the five role surfaces are now DRAWN from the rung-1 model with known beta_bar, tau, c
## (seed 123 for the draw), so the test is whether the fit separates the grand mean, the role deviations and the role scales.
## Pass: role surface coefficients and role contrasts covered; beta_bar, tau and c reported with coverage (tau leans on its prior with 5 roles).
## Fake data built the way the real exports are built, so the likelihood pieces are tested, not just the sampler:
##   stage 1: every state-year chooses stay out | attack j alone | attack j in a coalition over J candidate targets (true model);
##            war strata kept at weight 1, no-war strata sampled at RATE1 with weight 1 / RATE1 (WESML), then K target rows per type
##            kept (chosen one always) with offset log(J / K) -- as R/s1_stayout.R --export.
##   stage 2: candidates x disputes x months, competing options A / B / O (O only in month 1 and likely tier), a joiner leaves the
##            risk set; stay-out rows subsampled at RATE2 with offset log(1 / RATE2) on every join utility.
## Sizes are close to the main frame (about 500 war decisions, 60-100 of them coalitions; a few hundred disputes).
## Pass: every surface coefficient's 95% interval covers the truth in most replicates; posterior means within sampling noise.
## Usage: python bayes/rung0_recovery.py [n_rep=1] [out_dir=bayes/out_recovery]   (seed 123; replicate r uses seed 123 + r)
import sys, os, json, time
import numpy as np, pandas as pd
import cmdstanpy

HERE = os.path.dirname(os.path.abspath(__file__))
NREP = int(sys.argv[1]) if len(sys.argv) > 1 else 1
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "out_recovery_r1")
os.makedirs(OUT, exist_ok=True)
SURF = ["dM", "dM2", "dR", "dR2", "dMR"]

## ---- true parameters (my picks: shapes roughly like the frequentist fits, not copied from them) ----
TRUE = {
  "s1": {"k": {"bil": -7.2, "coal": -9.0},
         "surf": {"bil": [0.60, -0.15, -0.20, -0.05, 0.10], "coal": [0.90, -0.10, -0.50, -0.08, 0.35]},
         "Mi": {"bil": 0.40, "coal": 0.60}, "Z": [0.50, -0.30]},
  "s2": {"a": {"A": -5.0, "B": -4.6, "O": -3.0},
         "surf": {"A": [0.50, -0.10, 0.00, -0.02, 0.05], "B": [-0.80, -0.10, 0.10, -0.05, -0.20], "O": [0.40, -0.10, -0.30, 0.00, 0.30]},
         "tie": {"A": 0.80, "B": 0.90, "O": 0.80}},
}
## rung-1 truth (my picks): grand mean, per-term role spread, role scales (solo = 1); role deviations drawn once with seed 123
BETA_BAR = np.array([0.50, -0.10, -0.20, -0.04, 0.10]); TAU = np.array([0.30, 0.05, 0.25, 0.04, 0.15]); CSCALE = np.array([1.0, 1.2, 0.8, 1.0, 0.7])
_Z = np.random.default_rng(123).normal(size=(5, 5)); BETA_ROLE = CSCALE[:, None] * (BETA_BAR[None, :] + TAU[None, :] * _Z)
for i, g in enumerate(["bil", "coal"]): TRUE["s1"]["surf"][g] = list(BETA_ROLE[i])
for i, o in enumerate(["A", "B", "O"]): TRUE["s2"]["surf"][o] = list(BETA_ROLE[2 + i])
N_SY, J, K, RATE1 = 6000, 60, 20, 0.25
D, C, TMAX, RATE2 = 300, 60, 12, 0.05

def surf_cols(dM, dR):
    return np.stack([dM, dM**2, dR, dR**2, dM * dR], axis=-1)

def build_stage1(rng):
    """Simulate stage 1 and return Stan data pieces (explicit loop; clear over clever)."""
    T = TRUE["s1"]
    Mi = rng.normal(size=N_SY)
    G = rng.multivariate_normal([0, 0], [[1, .3], [.3, 1]], size=(N_SY, J)); dM, dR = G[..., 0], G[..., 1]
    Z = rng.normal(size=(N_SY, J, 2)); S = surf_cols(dM, dR); zc = Z @ np.array(T["Z"])
    U = {g: T["k"][g] + T["Mi"][g] * Mi[:, None] + S @ np.array(T["surf"][g]) + zc for g in ("bil", "coal")}
    allU = np.concatenate([np.zeros((N_SY, 1)), U["bil"], U["coal"]], axis=1)
    p = np.exp(allU - allU.max(1, keepdims=True)); p /= p.sum(1, keepdims=True)
    cdf = p.cumsum(1); ch = (rng.random((N_SY, 1)) > cdf).sum(1)                           # 0 stay out, 1..J bil, J+1..2J coal
    war = ch > 0
    keep = war | (rng.random(N_SY) < RATE1)
    X1, off1, gs, ge, gc, w1 = [], [], [], [], [], []
    for i in np.where(keep)[0]:
        start = len(X1) + 1
        X1.append(np.zeros(16)); off1.append(0.0); chrow = start                           # stay out (cols: k_bil k_coal Mi_bil Mi_coal surf_bil surf_coal Z1 Z2)
        for gi in (0, 1):
            chj = ch[i] - 1 - gi * J if war[i] and (ch[i] - 1) // J == gi else -1
            others = np.setdiff1d(np.arange(J), [chj]) if chj >= 0 else np.arange(J)
            js = np.sort(np.r_[rng.choice(others, K - int(chj >= 0), replace=False), [chj] if chj >= 0 else []]).astype(int)
            for j in js:
                x = np.zeros(16); x[gi] = 1; x[2 + gi] = Mi[i]; x[4 + 5 * gi: 9 + 5 * gi] = S[i, j]; x[14:16] = Z[i, j]
                X1.append(x); off1.append(np.log(J / K))
                if j == chj: chrow = len(X1)
        gs.append(start); ge.append(len(X1)); gc.append(chrow); w1.append(1.0 if war[i] else 1.0 / RATE1)
    names = ["k_bil", "k_coal", "Mi_bil", "Mi_coal"] + [f"{s}_bil" for s in SURF] + [f"{s}_coal" for s in SURF] + ["Z1", "Z2"]
    truth = [T["k"]["bil"], T["k"]["coal"], T["Mi"]["bil"], T["Mi"]["coal"]] + T["surf"]["bil"] + T["surf"]["coal"] + T["Z"]
    info = {"n_war": int(war.sum()), "n_coal": int((ch > J).sum()), "n_strata": len(gs), "n_rows": len(X1)}
    return dict(N1=len(X1), K1=16, X1=np.array(X1), off1=np.array(off1), G1=len(gs), g_start=gs, g_end=ge, g_ch=gc, w1=w1,
                sI=[[5, 6, 7, 8, 9], [10, 11, 12, 13, 14]], is_const1=[1, 1] + [0] * 14), names, truth, info

def build_stage2(rng):
    """Disputes x candidates x months; options A, B, O with availability; joiners leave; out rows subsampled."""
    T = TRUE["s2"]; rows = []
    for d in range(D):
        ndur = min(TMAX, 1 + rng.geometric(0.15))
        gB = rng.multivariate_normal([0, 0], [[1, .3], [.3, 1]], size=C)                     # candidate's gaps to side B (fought by A / O joiners)
        gA = rng.multivariate_normal([0, 0], [[1, .3], [.3, 1]], size=C)                     # gaps to side A (fought by B joiners)
        tieA, tieB = rng.normal(size=C), rng.normal(size=C)
        likely = rng.random(C) < 0.3
        active = np.ones(C, bool)
        for m in range(1, ndur + 1):
            for c in np.where(active)[0]:
                sA, sB = surf_cols(*gB[c]), surf_cols(*gA[c])
                uA = T["a"]["A"] + sA @ np.array(T["surf"]["A"]) + T["tie"]["A"] * tieA[c]
                uB = T["a"]["B"] + sB @ np.array(T["surf"]["B"]) + T["tie"]["B"] * tieB[c]
                avO = int(m == 1 and likely[c])
                uO = T["a"]["O"] + sA @ np.array(T["surf"]["O"]) + T["tie"]["O"] * tieA[c] if avO else -np.inf
                v = np.array([0, uA, uB, uO]); pr = np.exp(v - v.max()); pr /= pr.sum()
                y = int(rng.choice(4, p=pr))
                rows.append((d, y, 1, 1, avO, sA, sB, tieA[c], tieB[c]))
                if y > 0: active[c] = False
    y = np.array([r[1] for r in rows]); keep = (y > 0) | (rng.random(len(rows)) < RATE2)
    R = [r for r, k in zip(rows, keep) if k]
    ZA = np.array([np.r_[r[5], r[7]] for r in R]); ZB = np.array([np.r_[r[6], r[8]] for r in R]); ZO = ZA.copy()
    info = {"n_rows_full": len(rows), "n_rows_kept": len(R), "joins": {k: int((y == v).sum()) for k, v in (("A", 1), ("B", 2), ("O", 3))}}
    names = [f"{o}_{s}" for o in ("A", "B", "O") for s in SURF + ["tie"]] + ["aA", "aB", "aO"]
    truth = [v for o in ("A", "B", "O") for v in T["surf"][o] + [T["tie"][o]]] + [T["a"]["A"], T["a"]["B"], T["a"]["O"]]
    return dict(N2=len(R), KA=6, KB=6, KO=6, ZA=ZA, ZB=ZB, ZO=ZO, avA=[1] * len(R), avB=[1] * len(R), avO=[r[4] for r in R],
                y2=[r[1] for r in R], w2=[1.0] * len(R), off2=float(np.log(1 / RATE2)), sA=[1, 2, 3, 4, 5], sB=[1, 2, 3, 4, 5], sO=[1, 2, 3, 4, 5]), names, truth, info

model = cmdstanpy.CmdStanModel(stan_file=os.path.join(HERE, "rung1.stan"))
allres = []
for rep in range(NREP):
    seed = 123 + rep; rng = np.random.default_rng(seed); t0 = time.time()
    d1, n1, t1, i1 = build_stage1(rng); d2, n2, t2, i2 = build_stage2(rng)
    assert all(np.isfinite(d1["X1"]).ravel()) and min(d1["g_end"][g] - d1["g_start"][g] for g in range(d1["G1"])) >= 2 * K
    assert sum(1 for g in range(d1["G1"]) if not d1["g_start"][g] <= d1["g_ch"][g] <= d1["g_end"][g]) == 0
    data = {**d1, **d2, "prior_sd": 2.5, "prior_sd_int": 10.0, "use_s1": 1, "use_s2": 1, "sd_bar": 1.0, "sd_tau": 0.5, "sd_logc": 0.5}
    print(f"rep {rep} seed {seed}: stage 1 {i1}; stage 2 {i2}", flush=True)
    fit = model.sample(data=data, chains=4, parallel_chains=4, iter_warmup=1000, iter_sampling=1000, seed=seed, show_progress=False, adapt_delta=0.95)
    sm = fit.summary(percentiles=(2.5, 50, 97.5))
    diag = fit.diagnose()
    pars = [f"b1[{k + 1}]" for k in range(16)] + [f"g{o}[{k + 1}]" for o in "ABO" for k in range(6)] + ["aA", "aB", "aO"]
    names = n1 + n2[:-3] + n2[-3:]; truth = t1 + t2
    hp = [f"beta_bar[{k + 1}]" for k in range(5)] + [f"tau[{k + 1}]" for k in range(5)] + [f"c[{k + 1}]" for k in range(1, 5)]
    pars = pars + hp; names = names + [f"bbar_{s_}" for s_ in SURF] + [f"tau_{s_}" for s_ in SURF] + ["c_coal", "c_A", "c_B", "c_O"]
    truth = truth + list(BETA_BAR) + list(TAU) + list(CSCALE[1:])
    res = pd.DataFrame({"rep": rep, "term": names, "truth": truth, "mean": sm.loc[pars, "Mean"].values,
                        "lo": sm.loc[pars, "2.5%"].values, "hi": sm.loc[pars, "97.5%"].values,
                        "rhat": sm.loc[pars, "R_hat"].values, "ess_bulk": sm.loc[pars].filter(like="ESS_bulk").iloc[:, 0].values})
    res["covered"] = (res.lo <= res.truth) & (res.truth <= res.hi)
    res["z"] = (res["mean"] - res.truth) / ((res.hi - res.lo) / 3.92)
    res["divergent"] = int(fit.method_variables()["divergent__"].sum())
    res["secs"] = round(time.time() - t0, 1)
    allres.append(res)
    print(res.round(3).to_string(index=False), flush=True)
out = pd.concat(allres)
out.to_csv(os.path.join(OUT, "rung1_recovery.csv"), index=False)
is_surf = out.term.str.contains("dM|dR") & ~out.term.str.startswith(("bbar_", "tau_"))
for grp, m in (("beta_bar", out.term.str.startswith("bbar_")), ("tau", out.term.str.startswith("tau_")), ("c", out.term.str.startswith("c_"))):
    print(f"{grp}: coverage {out[m].covered.mean():.3f} ({m.sum()}), mean z {out[m].z.mean():.2f}")
print("\nSUMMARY: coverage all terms %.3f (%d), surface terms %.3f (%d); max R-hat %.3f; min bulk ESS %.0f; divergences %d"
      % (out.covered.mean(), len(out), out[is_surf].covered.mean(), is_surf.sum(), out.rhat.max(), out.ess_bulk.min(), out.groupby("rep").divergent.first().sum()))
