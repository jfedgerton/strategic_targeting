## bayes/rung2c_recovery.py -- recovery simulation for rung 2c (bayes/rung2c.stan = rung 2b + AME-style sender x target term, K = 1), Dec 27
## 2026 (PI: "I'd like to see it still"). Derived from rung2a_recovery.py: the DGP adds sig_uv * u_i * v_j (states i, j) to stage-1 attack rows;
## the model adds a target state-era random intercept and the multiplicative term. Scored: every coalition - solo contrast at the six gap
## points (the estimand; target and dyad terms cancel in it), stage-2 surfaces, lam_a, theta_*, sig_a, sig_e, sig_uv. Stage-1 slope LEVELS are
## not scored (with a target RE assumed independent of the gaps they are a blend).
## Original header (rung 2a):
## bayes/rung2a_recovery.py -- recovery simulation for rung 2a (bayes/rung2a.stan: joint Bayes likelihood of stages 1-2, FIXED role
## surfaces as in rung 0, shared sender effect per state with lam_a > 0, stage-2 dispute effect, no target random effect), Dec 27 2026.
## Derived from rung2_recovery.py. The DGP keeps target effects b correlated with M and R (as in the real world); the model has no target
## effect, so the stage-1 dM, dR slopes are TOTAL effects (truth = hierarchical draw via BDGP). Stage 2 sees the dispute's mean target
## effect bbar as an observed plug-in column (as theta in the main frame), so stage-2 surfaces are structural and theta_k truth = LAM[k].
## Expected small attenuation of stage-1 slopes from the omitted residual target effect (SD 0.6) in the conditional logit.
## The fake world has states with eras. Each state-era k has capability M_k and centrality R_k; gaps are differences (dM = M_i - M_j,
## dR = R_i - R_j, scaled by their SDs). Sender effects a_k and target effects b_k are CORRELATED with M_k and R_k, the confounding that
## distorted the Dec 21-22 joint models; Mundlak means of the gap terms by sender-era and target-era enter as columns.
## Key pass criteria: (1) the stage-1 surfaces of solo and coalition and the coalition - solo contrasts are recovered (no distortion);
## (2) loadings lam_a, lam_A, lam_B, lam_O are covered; (3) sig_a, sig_b, sig_e are near the SD of the true effects net of the Mundlak part.
## Usage: python bayes/rung2_recovery.py [n_rep=1] [out_dir=bayes/out_recovery_r2]   (seed 123; replicate r uses 123 + r)
import sys, os, time
import numpy as np, pandas as pd
import cmdstanpy

HERE = os.path.dirname(os.path.abspath(__file__))
NREP = int(sys.argv[1]) if len(sys.argv) > 1 else 1
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "out_recovery_r2c")
os.makedirs(OUT, exist_ok=True)
SURF = ["dM", "dM2", "dR", "dR2", "dMR"]

## ---- truth (my picks) ----
BETA_BAR = np.array([0.50, -0.10, -0.20, -0.04, 0.10]); TAU = np.array([0.30, 0.05, 0.25, 0.04, 0.15]); CSCALE = np.array([1.0, 1.2, 0.8, 1.0, 0.7])
_Z = np.random.default_rng(123).normal(size=(5, 5)); BETA_ROLE = CSCALE[:, None] * (BETA_BAR[None, :] + TAU[None, :] * _Z)
K_MODE = {"bil": -6.6, "coal": -8.4}; MI = {"bil": 0.40, "coal": 0.60}; LAMZ = [0.50, -0.30]
A_CONST = {"A": -5.0, "B": -4.6, "O": -3.0}; TIE = {"A": 0.80, "B": 0.90, "O": 0.80}
SIG_UV = 0.7                                    # SD scale of the multiplicative sender x target term (u, v ~ N(0, 1))
SIG_A, SIG_B, SIG_E = 0.5, 0.6, 0.5            # SD of the parts of a, b not explained by M and R
LAM = {"a": 0.8, "A": -0.6, "B": -0.6, "O": -0.3}
N_STATE, N_ERA = 150, 3
N_SY, J, K, RATE1 = 6000, 60, 20, 0.25
D, C_CAND, TMAX, RATE2 = 300, 60, 12, 0.05
ITER = 1000
if os.environ.get("R2_SMOKE"):                                    # quick wiring check only: small data, short chains
    N_SY, D, ITER = 1500, 60, 150

def surf(dM, dR): return np.stack([dM, dM ** 2, dR, dR ** 2, dM * dR], axis=-1)

def world(rng):
    SE = N_STATE * N_ERA; era = np.repeat(np.arange(N_ERA), N_STATE)
    M = rng.normal(size=SE); R = 0.3 * M + rng.normal(size=SE) * np.sqrt(1 - 0.09)
    state = np.tile(np.arange(N_STATE), N_ERA)
    Ms = np.array([M[state == s].mean() for s in range(N_STATE)]); Rs = np.array([R[state == s].mean() for s in range(N_STATE)])
    a = 0.4 * Ms - 0.3 * Rs + SIG_A * rng.normal(size=N_STATE)     # belligerence per STATE, correlated with its traits (confounding)
    b = 0.5 * M - 0.4 * R + SIG_B * rng.normal(size=SE)            # attractiveness correlated with traits
    if os.environ.get("R2A_NOB"): b = np.zeros(SE)                   # diagnostic: no target effects in the DGP
    sM, sR = np.sqrt(2) * M.std(), np.sqrt(2) * R.std()           # SD of a difference of two independent draws
    ## Dec 27: b_eff in the model is orthogonal to target (1, M, R), so the model estimates TOTAL surfaces (structural + the linear part of b
    ## that moves into dM, dR via Mj = Mi - sM*dM, Rj = Ri - sR*dR). The DGP's structural surfaces are set so that the TOTAL surfaces equal the
    ## hierarchical BETA_ROLE draw; beta_bar, tau and c then keep their meaning as truths.
    cb = np.linalg.lstsq(np.c_[np.ones(SE), M, R], b, rcond=None)[0]; BDGP = BETA_ROLE.copy()
    BDGP[:2, 0] += cb[1] * sM; BDGP[:2, 2] += cb[2] * sR
    return dict(SE=SE, era=era, state=state, Ms=Ms, Rs=Rs, M=M, R=R, a=a, b=b, sM=sM, sR=sR, BDGP=BDGP)

def stage1(rng, W):
    era, M, R = W["era"], W["M"], W["R"]
    send = rng.integers(0, W["SE"], size=N_SY)
    tg = np.stack([rng.choice(np.where((era == era[s]) & (np.arange(W["SE"]) != s))[0], J, replace=False) for s in send])
    dM = (M[send][:, None] - M[tg]) / W["sM"]; dR = (R[send][:, None] - R[tg]) / W["sR"]; S = surf(dM, dR)
    Z = rng.normal(size=(N_SY, J, 2)); zc = Z @ np.array(LAMZ)
    U = {g: K_MODE[g] + MI[g] * M[send][:, None] + S @ W["BDGP"][i] + zc + W["a"][W["state"][send]][:, None] + W["b"][tg] + SIG_UV * W["u"][W["state"][send]][:, None] * W["v"][W["state"][tg]] for i, g in enumerate(("bil", "coal"))}
    allU = np.concatenate([np.zeros((N_SY, 1)), U["bil"], U["coal"]], axis=1)
    p = np.exp(allU - allU.max(1, keepdims=True)); p /= p.sum(1, keepdims=True)
    ch = (rng.random((N_SY, 1)) > p.cumsum(1)).sum(1); war = ch > 0
    keep = war | (rng.random(N_SY) < RATE1)
    rows = []                                                       # (stratum, send, targ, mode, chosen, off, surf(5), Z(2), Mi)
    for i in np.where(keep)[0]:
        rows.append((i, send[i], -1, -1, int(ch[i] == 0), 0.0, *([0.0] * 7), 0.0, 0.0))
        for gi in (0, 1):
            chj = ch[i] - 1 - gi * J if war[i] and (ch[i] - 1) // J == gi else -1
            others = np.setdiff1d(np.arange(J), [chj]) if chj >= 0 else np.arange(J)
            js = np.sort(np.r_[rng.choice(others, K - int(chj >= 0), replace=False), [chj] if chj >= 0 else []]).astype(int)
            for j in js: rows.append((i, send[i], tg[i, j], gi, int(j == chj), np.log(J / K), *S[i, j], *Z[i, j], M[send[i]], R[send[i]]))
    R1 = pd.DataFrame(rows, columns=["g", "send", "targ", "mode", "chosen", "off"] + SURF + ["Z1", "Z2", "Mi", "Ri"])
    ## audit fix (Dec 27): exact outcome-based-sampling offset log(1 / RATE1) on every attack row, unit weights (was weight 1 / RATE1 on
    ## sampled no-war strata, a pseudo-likelihood); matches bayes/fit_rung2*.R --s1_weights=offset
    wstr = {i: 1.0 for i in np.where(keep)[0]}
    R1.loc[R1["mode"] >= 0, "off"] += np.log(1.0 / RATE1)
    ## Mundlak means over attack rows: sender and target-era means of dR, dM2, dR2, dMR; the target-era mean of dM is added below (Dec 26 fix)
    att = R1["mode"] >= 0
    R1["send"] = W["state"][R1["send"].values]                     # sender = state from here on
    for who in ("send",):                                           # Dec 27: target-side Mundlak dropped; b_eff is orthogonal to target M, R instead
        mu = R1[att].groupby(who)[["dR", "dM2", "dR2", "dMR"]].mean()
        for v in ["dR", "dM2", "dR2", "dMR"]:
            R1[f"mu_{who}_{v}"] = np.where(att, R1[who].map(mu[v]).fillna(0.0), 0.0)
    ## design columns: k_bil k_coal Mi_bil Mi_coal surf_bil(5) surf_coal(5) Z1 Z2 sender Mundlak(4) Ri_bil Ri_coal
    ## audit fix (Dec 27): Ri_bil / Ri_coal added, as in the real design (R/s1_stayout.R initiator term Rz by mode); without them the target
    ## effect's R_i part loaded onto the dR slopes (the dR level bias was a simulation artifact)
    K1 = 22
    X = np.zeros((len(R1), K1))
    for gi in (0, 1):
        m = (R1["mode"] == gi).values
        X[m, gi] = 1; X[m, 2 + gi] = R1.loc[m, "Mi"]; X[m, 4 + 5 * gi: 9 + 5 * gi] = R1.loc[m, SURF].values
    X[:, 14:16] = R1[["Z1", "Z2"]].values
    X[:, 16:20] = R1[[f"mu_send_{v}" for v in ["dR", "dM2", "dR2", "dMR"]]].values
    for gi in (0, 1):
        m = (R1["mode"] == gi).values; X[m, 20 + gi] = R1.loc[m, "Ri"]
    R1["r"] = np.arange(1, len(R1) + 1)
    G = R1.groupby("g").agg(g_start=("r", "min"), g_end=("r", "max"))
    G["g_ch"] = R1[R1.chosen == 1].groupby("g").r.first(); G["w1"] = [wstr[i] for i in G.index]
    assert G.g_ch.notna().all() and np.linalg.matrix_rank(X) == X.shape[1], "stage-1 design rank deficient"
    info = {"n_war": int(war.sum()), "n_coal": int((ch > J).sum()), "n_strata": len(G), "n_rows": len(R1)}
    d = dict(N1=len(R1), K1=K1, X1=X, off1=R1.off.values, G1=len(G), g_start=G.g_start.tolist(), g_end=G.g_end.tolist(),
             g_ch=G.g_ch.astype(int).tolist(), w1=G.w1.tolist(), sI=[[5, 6, 7, 8, 9], [10, 11, 12, 13, 14]], is_const1=[1, 1] + [0] * (K1 - 2),
             s1_send=(R1.send + 1).astype(int).tolist(), s1_att=(R1.targ >= 0).astype(int).tolist(),
             s1_targ=np.where(R1.targ >= 0, R1.targ + 1, 0).astype(int).tolist(),
             s1_tst=np.where(R1.targ >= 0, W["state"][np.maximum(R1.targ.values, 0)] + 1, 0).astype(int).tolist())
    return d, info

def stage2(rng, W):
    era, M, R = W["era"], W["M"], W["R"]; rows = []; tlist = []
    eta = SIG_E * rng.normal(size=D)
    for d in range(D):
        e = rng.integers(N_ERA); pool = np.where(era == e)[0]
        side_b = rng.choice(pool, rng.integers(1, 3), replace=False); side_a = rng.choice(np.setdiff1d(pool, side_b), 1)
        cands = rng.choice(np.setdiff1d(pool, np.r_[side_a, side_b]), C_CAND, replace=False)
        tlist.append(side_b); bbar = W["b"][side_b].mean()
        gB = np.stack([(M[cands] - M[side_b].mean()) / W["sM"], (R[cands] - R[side_b].mean()) / W["sR"]], 1)   # fought by A / O joiners
        gA = np.stack([(M[cands] - M[side_a].mean()) / W["sM"], (R[cands] - R[side_a].mean()) / W["sR"]], 1)   # fought by B joiners
        tieA, tieB = rng.normal(size=C_CAND), rng.normal(size=C_CAND); likely = rng.random(C_CAND) < 0.3
        active = np.ones(C_CAND, bool); ndur = min(TMAX, 1 + rng.geometric(0.15))
        for m in range(1, ndur + 1):
            for c in np.where(active)[0]:
                sA, sB = surf(*gB[c]), surf(*gA[c]); com = LAM["a"] * W["a"][W["state"][cands[c]]] + eta[d]
                uA = A_CONST["A"] + sA @ W["BDGP"][2] + TIE["A"] * tieA[c] + com + LAM["A"] * bbar
                uB = A_CONST["B"] + sB @ W["BDGP"][3] + TIE["B"] * tieB[c] + com + LAM["B"] * bbar
                avO = int(m == 1 and likely[c])
                uO = A_CONST["O"] + sA @ W["BDGP"][4] + TIE["O"] * tieA[c] + com + LAM["O"] * bbar if avO else -np.inf
                v = np.array([0, uA, uB, uO]); pr = np.exp(v - v.max()); pr /= pr.sum(); y = int(rng.choice(4, p=pr))
                rows.append((d, cands[c], y, avO, *sA, tieA[c], *sB, tieB[c], bbar))
                if y > 0: active[c] = False
    R2 = pd.DataFrame(rows, columns=["d", "cand", "y", "avO"] + [f"A_{s}" for s in SURF] + ["tieA"] + [f"B_{s}" for s in SURF] + ["tieB", "bbar"])
    ## Mundlak: candidate-era means of its gap terms (A-side gaps for A and O, B-side gaps for B)
    R2["cand"] = W["state"][R2["cand"].values]                     # candidate = state
    for v in ("A_dM", "A_dR", "B_dM", "B_dR"): R2[f"mu_{v}"] = R2.cand.map(R2.groupby("cand")[v].mean())
    keep = (R2.y > 0) | (rng.random(len(R2)) < RATE2); K2 = R2[keep]
    ZA = K2[[f"A_{s}" for s in SURF] + ["tieA", "mu_A_dM", "mu_A_dR", "bbar"]].values; ZO = ZA.copy()
    ZB = K2[[f"B_{s}" for s in SURF] + ["tieB", "mu_B_dM", "mu_B_dR", "bbar"]].values
    dt_start, dt_end, dt_idx = [], [], []
    for t in tlist: dt_start.append(len(dt_idx) + 1); dt_idx += [int(x) + 1 for x in t]; dt_end.append(len(dt_idx))
    info = {"rows_full": len(R2), "rows_kept": int(keep.sum()), "joins": {k: int((R2.y == v).sum()) for k, v in (("A", 1), ("B", 2), ("O", 3))}}
    d = dict(N2=len(K2), KA=9, KB=9, KO=9, ZA=ZA, ZB=ZB, ZO=ZO, avA=[1] * len(K2), avB=[1] * len(K2), avO=K2.avO.tolist(), y2=K2.y.tolist(),
             w2=[1.0] * len(K2), off2=float(np.log(1 / RATE2)), sA=[1, 2, 3, 4, 5], sB=[1, 2, 3, 4, 5], sO=[1, 2, 3, 4, 5],
             s2_cand=(K2.cand + 1).tolist(), D2=D, s2_disp=(K2.d + 1).tolist())
    return d, info

model = cmdstanpy.CmdStanModel(stan_file=os.path.join(HERE, "rung2c.stan"))
allres = []
START = int(sys.argv[3]) if len(sys.argv) > 3 else 0   # first replicate index (array tasks: 0, 5, 10, 15)
for rep in range(START, START + NREP):
    seed = 123 + rep; rng = np.random.default_rng(seed); t0 = time.time()
    W = world(rng); W["u"] = rng.normal(size=N_STATE); W["v"] = rng.normal(size=N_STATE)   # latent sender / target positions (K = 1)
    d1, i1 = stage1(rng, W); d2, i2 = stage2(rng, W)
    data = {**d1, **d2, "NS": N_STATE, "SE": W["SE"], "prior_sd": 2.5, "prior_sd_int": 10.0, "use_s1": 1, "use_s2": 0 if os.environ.get("R2_S1ONLY") else 1,
            "sd_re": 1.0}
    print(f"rep {rep} seed {seed}: stage 1 {i1}; stage 2 {i2}", flush=True)
    fit = model.sample(data=data, chains=4, parallel_chains=4, iter_warmup=ITER, iter_sampling=ITER, seed=seed, show_progress=False, adapt_delta=0.95)
    sm = fit.summary(percentiles=(2.5, 50, 97.5))
    ## truth for sig_*: SD of the true effects net of their linear projection on (M, R) -- the part the random effect must carry
    def net_sd(x, M_, R_): Xm = np.c_[np.ones(len(x)), M_, R_]; return float(np.std(x - Xm @ np.linalg.lstsq(Xm, x, rcond=None)[0]))
    ## Dec 27: b_eff is orthogonal to target (1, M, R), so the stage-1 dM and dR slopes are TOTAL effects: Mj = Mi - sM*dM, Rj = Ri - sR*dR
    TRUE = BETA_ROLE                                                 # total surfaces (see world())
    rows = [(f"{g}_{s}", f"beta_role[{r + 1},{t + 1}]", TRUE[r, t]) for r, g in enumerate(["A", "B", "O"], start=2) for t, s in enumerate(SURF)]
    rows += [("lam_a", "lam_a", LAM["a"]), ("theta_A", "gA[9]", LAM["A"]), ("theta_B", "gB[9]", LAM["B"]), ("theta_O", "gO[9]", LAM["O"])]
    rows += [("sig_a", "sig_a", net_sd(W["a"], W["Ms"], W["Rs"])), ("sig_e", "sig_e", SIG_E), ("sig_uv", "sig_uv", SIG_UV)]
    res = pd.DataFrame([{"rep": rep, "term": n, "truth": tv, "mean": sm.loc[p, "Mean"], "lo": sm.loc[p, "2.5%"], "hi": sm.loc[p, "97.5%"],
                         "rhat": sm.loc[p, "R_hat"], "ess_bulk": sm.loc[p].filter(like="ESS_bulk").iloc[0]} for n, p, tv in rows])
    ## the headline contrast: coalition - solo surface at the diagonal (dM = -1, dR = +1)
    dr = fit.draws_pd(vars=["beta_role"]); cb = np.array([[dr[f"beta_role[{r},{t}]"] for t in range(1, 6)] for r in (1, 2)])
    PTS = {"M-1": [-1, 1, 0, 0, 0], "M+1": [1, 1, 0, 0, 0], "R-1": [0, 0, -1, 1, 0], "R+1": [0, 0, 1, 1, 0], "diagonal": [-1, 1, 1, 1, -1], "MR": [1, 1, 1, 1, 1]}
    for nm_, pv in PTS.items():
        pv = np.array(pv); dd = (cb[1] - cb[0]).T @ pv; tt = (TRUE[1] - TRUE[0]) @ pv
        res = pd.concat([res, pd.DataFrame([{"rep": rep, "term": f"coal-bil {nm_}", "truth": tt, "mean": dd.mean(), "lo": np.quantile(dd, .025),
                                              "hi": np.quantile(dd, .975), "rhat": np.nan, "ess_bulk": np.nan}])])
    res["covered"] = (res.lo <= res.truth) & (res.truth <= res.hi); res["z"] = (res["mean"] - res.truth) / ((res.hi - res.lo) / 3.92)
    res["divergent"] = int(fit.method_variables()["divergent__"].sum()); res["secs"] = round(time.time() - t0, 1)
    allres.append(res); print(res.round(3).to_string(index=False), flush=True)
out = pd.concat(allres); out.to_csv(os.path.join(OUT, "rung2_recovery.csv"), index=False)
grp = {"stage-1 surfaces": out.term.str.match(r"^(bil|coal)_"), "stage-2 surfaces": out.term.str.match(r"^(A|B|O)_"),
       "loadings": out.term.str.match(r"^(lam_|theta_)"), "RE SDs": out.term.str.startswith("sig_"), "coal-bil contrasts (6 points)": out.term.str.startswith("coal-bil")}
for k, m in grp.items(): print(f"{k}: coverage {out[m].covered.mean():.3f} ({m.sum()}), mean z {out[m].z.mean():.2f}")
print("SUMMARY: coverage all %.3f (%d); max R-hat %.3f; min bulk ESS %.0f; divergences %s"
      % (out.covered.mean(), len(out), out.rhat.max(), out.ess_bulk.min(), out.groupby("rep").divergent.first().tolist()))
