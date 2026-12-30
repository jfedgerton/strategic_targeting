## sim/game/game_sim22.py -- targeting game v2.2 (doc section "Version 2.2 changes", Dec 29 2026: partners from the real pool, shares follow
## weight, per-partner defection; approved by Jared to try). Built on v2.1, whose header follows.
## sim/game/game_sim21.py -- targeting game v2.1 (Claude Doc "Targeting game v2 - simulation setup", sections "Version 2.1 ...", Dec 29 2026,
## approved by Jared with its defaults). Seed 123. Builds on sim/game/game_sim.py (v2): same choice sets, fits, scores and pass rule.
## New in v2.1: cohesion C = thM*m + thR*zeta (leader's standardized capability m and centrality zeta, real, per stratum) sets the
##   credibility of the promised share q = logistic(C) and the partner's defection d = logistic(eta0 + etaT*tauPT - C); the coalition fights
##   with A = 1 + rho*(1 - d); an isolated target misses the partner with prob omega = om0*logistic(dR) and bargains against the leader
##   alone; the leader's war cost c_I = c*exp(-xi*m); contest decisiveness gamma; joiners see the realized coalition (partner stayed or not).
## Inputs: sim/game/data/s1_gaps.csv.gz (dump_gaps.R) and sim/game/data/s1_init.csv.gz (dump_init.R).
import os, sys, time
import numpy as np, pandas as pd, scipy
from scipy.optimize import minimize
from scipy.stats import qmc

SEED = 123
S_M = 3.2682            # strength-gap scale of the frame: log capability gap = dM * S_M (R/s1_stayout.R)
PASS = 0.80
MIN_COAL_WARS = 5.0
N_J = 5
NX = 201                # demand grid for the coalition optimum (plus the two kinks), then a local refinement
KMAX = 3                # most partners a leader can recruit
N_POOL = 5              # real states in each leader's partner pool

def logistic(x): return 1.0 / (1.0 + np.exp(-x))

def load(dgap, dinit):
    d = pd.read_csv(dgap).sort_values(["s", "mode"], kind="stable").reset_index(drop=True)
    S = d["s"].nunique(); assert S == 4232 and len(d) == S * 40 and d.groupby(["s", "mode"]).size().eq(20).all()
    dM = d["dM"].to_numpy().reshape(S, 2, 20); dR = d["dR"].to_numpy().reshape(S, 2, 20)
    war = d.groupby("s")["war"].first().to_numpy()
    I = pd.read_csv(dinit).sort_values("s").reset_index(drop=True)
    assert len(I) == S and (I["s"].to_numpy() == np.arange(1, S + 1)).all() and I[["Mi", "Rz"]].notna().all().all()
    m = ((I["Mi"] - I["Mi"].mean()) / I["Mi"].std()).to_numpy(); z = ((I["Rz"] - I["Rz"].mean()) / I["Rz"].std()).to_numpy()
    assert np.isfinite(dM).all() and np.isfinite(dR).all() and np.isfinite(m).all() and np.isfinite(z).all()
    return dM, dR, war, m, z

PAR = [("c", 0.05, 0.40), ("k", 0.0, 0.30), ("F", 0.0, 0.20), ("delta", 0.0, 2.0), ("kappa", 0.0, 0.50),
       ("mu", 0.05, 0.50), ("phi", 0.0, 1.0), ("eta", 0.0, 0.50), ("cJ", 0.05, 0.40),
       ("gamma", 0.2, 1.0), ("thM", 0.0, 2.0), ("thR", 0.0, 2.0), ("eta0", -2.0, 1.0), ("etaT", 0.0, 2.0), ("om0", 0.0, 0.8), ("xi", 0.0, 1.0)]

def draws(n):
    U = qmc.LatinHypercube(d=len(PAR), seed=SEED).random(n)
    P = pd.DataFrame({nm: lo + U[:, i] * (hi - lo) for i, (nm, lo, hi) in enumerate(PAR)})
    ip = [nm for nm, _, _ in PAR].index("phi"); P["phi"] = np.choose(np.minimum((U[:, ip] * 3).astype(int), 2), [0.0, 0.5, 1.0])
    return P

def clip01(x): return np.clip(x, 0.0, 1.0)

def coal_eu(x, P2, P1c, om, D, PR, q, r, c, cI, k, F):
    ## leader's payoff with k partners at demand x; D = partners' defection probs, PR = their capability shares rho_j(1-d_j)/A_k,
    ## both with a trailing partner axis (length k); -inf where the shares sum above 1
    w = (1 - om) * clip01(x - P2) + om * clip01(x - P1c)
    G = np.maximum((1 - w) * x + w * P2, 1e-12)   # G = 0 only at x = 0, where the coalition is infeasible anyway
    lam = np.maximum((w[..., None] * (1 - D) * c + r[..., None]) / (q[..., None] * G[..., None]), PR / q[..., None])
    L = lam.sum(-1); eu = G * (1 - L) - w * cI - k - F
    return np.where(L <= 1, eu, -np.inf), w

def solve_stage1(p, dM, dR, m, z, tau, pool):
    c, k, F, de, ka, g = p["c"], p["k"], p["F"], p["delta"], p["kappa"], p["gamma"]
    L = dM * S_M; s = 1.0 + de * logistic(-dR); B = (s * np.exp(-L)) ** g
    cI = (c * np.exp(-p["xi"] * m))[:, None]
    P1 = 1.0 / (1.0 + B[:, 0])
    z1 = np.clip(np.minimum((1 - cI) / 2, 1 - P1), 0, None)
    EU1 = P1 + z1 - z1 ** 2 - z1 * cI - k
    C = (p["thM"] * m + p["thR"] * z)[:, None]
    q = logistic(C) * np.ones((1, 20))
    d = logistic(p["eta0"] + p["etaT"] * tau - C[..., None])                      # (S, 20, KMAX): each partner's defection
    P1c = 1.0 / (1.0 + B[:, 1]); om = p["om0"] * logistic(dR[:, 1]); r = ka * np.exp(-dR[:, 1])
    S = dM.shape[0]; u = np.linspace(0, 1, NX)
    EU2 = np.full((S, 20), -np.inf); X2 = np.zeros((S, 20)); W2 = np.zeros((S, 20)); K2 = np.zeros((S, 20), int)
    A2 = np.ones((S, 20)); P2b = np.zeros((S, 20)); N2 = np.ones((S, 20))
    for kk in range(1, KMAX + 1):
        rho = pool[:, None, :kk]; Dk = d[..., :kk]; keep = rho * (1 - Dk)
        A = 1 + keep.sum(-1); PR = keep / A[..., None]; P2 = A ** g / (A ** g + B[:, 1])
        for a in range(0, S, 400):
            sl = slice(a, a + 400); n_ = P2[sl].shape
            args = (P1c[sl][..., None], om[sl][..., None], Dk[sl][:, :, None, :], PR[sl][:, :, None, :], q[sl][..., None], r[sl][..., None], c, cI[sl][..., None], k, F)
            xs = np.concatenate([np.broadcast_to(u, n_ + (NX,)), P2[sl][..., None], P1c[sl][..., None]], -1)
            e, w = coal_eu(xs, P2[sl][..., None], *args)
            j = e.argmax(-1); xb = np.take_along_axis(xs, j[..., None], -1)[..., 0]
            xr = np.clip(xb[..., None] + np.linspace(-1.0 / (NX - 1), 1.0 / (NX - 1), 81), 0.0, 1.0)
            er, wr = coal_eu(xr, P2[sl][..., None], *args)
            xs = np.concatenate([xs, xr], -1); e = np.concatenate([e, er], -1); w = np.concatenate([w, wr], -1)
            j = e.argmax(-1); eb = np.take_along_axis(e, j[..., None], -1)[..., 0]
            better = eb > EU2[sl]
            EU2[sl] = np.where(better, eb, EU2[sl]); X2[sl] = np.where(better, np.take_along_axis(xs, j[..., None], -1)[..., 0], X2[sl])
            W2[sl] = np.where(better, np.take_along_axis(w, j[..., None], -1)[..., 0], W2[sl]); K2[sl] = np.where(better, kk, K2[sl])
            A2[sl] = np.where(better, A[sl], A2[sl]); P2b[sl] = np.where(better, P2[sl], P2b[sl]); N2[sl] = np.where(better, 1 + (1 - Dk[sl]).sum(-1), N2[sl])
    W2 = np.where(np.isfinite(EU2), W2, 0.0)
    return dict(P1=P1, P2=P2b, P1c=P1c, z1=z1, w2=W2, x2=X2, EU1=EU1, EU2=EU2, ok=np.isfinite(EU2), k2=K2, A2=A2, n2=N2,
                d=d, q=q, om=om, r=r, s=s, L=L, cI=cI, B=B)

def grid_check(p, sol, pool, rng, n=300):
    ## coalition optimum (at its chosen number of partners) vs a 20,001-point grid on random rows; solo closed form vs a grid
    c, k, F, g = p["c"], p["k"], p["F"], p["gamma"]; S = sol["P1"].shape[0]
    i = rng.integers(0, S, n); j = rng.integers(0, 20, n); u = np.linspace(0, 1, 20001)
    P1 = sol["P1"][i, j]; cI = sol["cI"][i, 0]; zg = u[None, :] * (1 - P1)[:, None]
    e1 = np.abs((P1[:, None] + zg - zg ** 2 - zg * cI[:, None] - k).max(1) - sol["EU1"][i, j]).max(); e2 = 0.0
    for kk in range(1, KMAX + 1):
        ix = (sol["k2"][i, j] == kk) & sol["ok"][i, j]
        if not ix.any(): continue
        ii, jj = i[ix], j[ix]; rho = pool[ii, :kk]; Dk = sol["d"][ii, jj, :kk]; keep = rho * (1 - Dk); A = 1 + keep.sum(-1)
        PR = keep / A[:, None]; P2 = A ** g / (A ** g + sol["B"][ii, 1, jj])
        e, _ = coal_eu(u[None, :], P2[:, None], sol["P1c"][ii, jj][:, None], sol["om"][ii, jj][:, None], Dk[:, None, :], PR[:, None, :],
                       sol["q"][ii, jj][:, None], sol["r"][ii, jj][:, None], c, cI[ix][:, None], k, F)
        e2 = max(e2, np.max(e.max(1) - sol["EU2"][ii, jj]))
    assert e1 < 1e-4 and e2 < 5e-4, (e1, e2)
    return max(e1, e2)

def feats(dM, dR): return np.stack([dM, dM ** 2, dR, dR ** 2, dM * dR], -1)

def fit_s1(q0, q1, q2, F1, F2):
    S = q0.shape[0]; Q = np.concatenate([q0[:, None], q1, q2], 1)
    X = np.zeros((S, 41, 12)); X[:, 1:21, 0] = 1; X[:, 1:21, 1:6] = F1; X[:, 21:, 6] = 1; X[:, 21:, 7:] = F2
    def f(th):
        V = X @ th; mx = V.max(1, keepdims=True); lse = mx[:, 0] + np.log(np.exp(V - mx).sum(1)); Pp = np.exp(V - lse[:, None])
        ll = (Q * V).sum() - (Q.sum(1) * lse).sum(); gr = np.einsum("sa,sak->k", Q - Pp * Q.sum(1, keepdims=True), X)
        return -ll, -gr
    o = minimize(f, np.zeros(12), jac=True, method="L-BFGS-B", options=dict(maxiter=2000, gtol=1e-7))
    return o.x, o.success, np.abs(o.jac).max()

def fit_s2(W, Xa, Xb, PA, PB, Po):
    QA, QB = W * PA, W * PB
    def f(th):
        VA = th[0] + Xa @ th[2:]; VB = th[1] + Xb @ th[2:]; mx = np.maximum(np.maximum(VA, VB), 0)
        lse = mx + np.log(np.exp(-mx) + np.exp(VA - mx) + np.exp(VB - mx)); pA = np.exp(VA - lse); pB = np.exp(VB - lse)
        ll = (QA * VA + QB * VB - W * lse).sum(); gA = QA - W * pA; gB = QB - W * pB
        gx = (gA[..., None] * Xa).reshape(-1, 2).sum(0) + (gB[..., None] * Xb).reshape(-1, 2).sum(0)
        return -ll, -np.array([gA.sum(), gB.sum(), gx[0], gx[1]])
    o = minimize(f, np.zeros(4), jac=True, method="L-BFGS-B", options=dict(maxiter=2000, gtol=1e-7))
    return o.x, o.success

PTS = {"stronger": (-1, 0), "less_emb": (0, 1), "diag": (-1, 1)}
def U_at(b, dm, dr): return b @ np.array([dm, dm ** 2, dr, dr ** 2, dm * dr])

def one_draw(p, dM, dR, m, z, tau, pool, tauA, tauB, rng):
    sol = solve_stage1(p, dM, dR, m, z, tau, pool); gerr = grid_check(p, sol, pool, rng)
    mu = p["mu"]; S = dM.shape[0]
    V = np.concatenate([np.zeros((S, 1)), sol["EU1"], sol["EU2"]], 1) / mu
    V = V - V.max(1, keepdims=True); E = np.exp(V); pi = E / E.sum(1, keepdims=True)
    q1 = pi[:, 1:21] * sol["z1"]; q2 = pi[:, 21:] * sol["w2"]; q0 = 1 - q1.sum(1) - q2.sum(1)
    assert (q0 > -1e-12).all() and np.isfinite(q1).all() and np.isfinite(q2).all()
    th, conv, gmax = fit_s1(q0, q1, q2, feats(dM[:, 0], dR[:, 0]), feats(dM[:, 1], dR[:, 1]))
    bs, bc = th[1:6], th[7:12]
    out = dict(grid_err=gerr, s1_conv=conv, s1_gmax=gmax, wars=q1.sum() + q2.sum(), coal_wars=q2.sum(),
               coal_share=q2.sum() / (q1.sum() + q2.sum()), coal_avail=sol["ok"].mean(),
               defect_war=(q2 * sol["d"].mean(-1)).sum() / max(q2.sum(), 1e-12), k_coal_war=(q2 * sol["k2"]).sum() / max(q2.sum(), 1e-12), A_coal_war=(q2 * np.log(sol["A2"])).sum() / max(q2.sum(), 1e-12) / S_M, misread_war=(q2 * sol["om"]).sum() / max(q2.sum(), 1e-12),
               m_solo_war=(q1.sum(1) * m).sum() / q1.sum(), m_coal_war=(q2.sum(1) * m).sum() / max(q2.sum(), 1e-12))
    for nm, (a, b) in PTS.items(): out[f"cs_{nm}"] = U_at(bc, a, b) - U_at(bs, a, b)
    out["cs_inter"] = -(bc[4] - bs[4])
    w2 = q2.ravel(); L2 = sol["L"][:, 1].ravel(); P2 = sol["P2"].ravel()
    out["h1c_share"] = (w2 * ((P2 > 0.5) & (L2 < 0))).sum() / w2.sum() if w2.sum() > 0 else np.nan
    w1 = q1.ravel(); a1 = np.abs(dM[:, 0]).ravel(); out["solo_peer"] = (w1 * a1).sum() / w1.sum() - a1.mean()
    ## stage 2: joiners see the coalition's expected strength and size (v2.2 simplification of v2.1's stay/defect branches)
    g = p["gamma"]; LJ = dM[:, 0, :N_J] * S_M; J = np.exp(-LJ)[:, None, :]
    Bobs = np.exp(-np.concatenate([sol["L"][:, 0], sol["L"][:, 1]], 1))[:, :, None]
    B = Bobs * np.concatenate([sol["s"][:, 0], sol["s"][:, 1]], 1)[:, :, None]
    A = np.concatenate([np.ones((S, 20)), sol["A2"]], 1)[:, :, None]
    nA = np.concatenate([np.ones((S, 20)), sol["n2"]], 1)[:, :, None]
    Wb = np.concatenate([q1, q2], 1)[:, :, None] * np.ones((1, 1, N_J))
    PAJ = (A + J) ** g / ((A + J) ** g + B ** g); PBJ = (B + J) ** g / ((B + J) ** g + A ** g)
    UA = PAJ / (nA + 1) ** p["phi"] + p["eta"] * tauA - p["cJ"]; UB = PBJ / 2 ** p["phi"] + p["eta"] * tauB - p["cJ"]
    mx = np.maximum(np.maximum(UA, UB), 0) / mu; eo, ea, eb = np.exp(-mx), np.exp(UA / mu - mx), np.exp(UB / mu - mx); den = eo + ea + eb
    xA = np.stack([np.broadcast_to((np.log(A) - np.log(Bobs)) / S_M, UA.shape), np.broadcast_to(tauA, UA.shape)], -1)
    xB = np.stack([np.broadcast_to((np.log(Bobs) - np.log(A)) / S_M, UA.shape), np.broadcast_to(tauB, UA.shape)], -1)
    gg, conv2 = fit_s2(Wb, xA, xB, ea / den, eb / den, eo / den)
    out.update(s2_conv=conv2, h2a=gg[2], h2c=gg[3], join_rate=((ea + eb) / den * Wb).sum() / Wb.sum())
    return out

_CTX = None
def _run_one(i):
    P, dM, dR, m, z, tau, pool, tauA, tauB = _CTX; p = P.iloc[i].to_dict()
    r = one_draw(p, dM, dR, m, z, tau, pool, tauA, tauB, np.random.default_rng(SEED + 1 + i)); r.update(p); r["draw"] = i + 1; return r

def main(dgap, dinit, outdir, n=None):
    n = n or int(os.environ.get("GAME_DRAWS", "2000"))
    print(f"python {sys.version.split()[0]} | numpy {np.__version__} | pandas {pd.__version__} | scipy {scipy.__version__} | draws {n} | seed {SEED}")
    dM, dR, war, m, z = load(dgap, dinit); S = dM.shape[0]
    print(f"strata {S} | real war strata {np.sum(war > 0)} (solo {np.sum(war == 1)}, coalition {np.sum(war == 2)}) | cor(m, zeta) {np.corrcoef(m, z)[0, 1]:.2f}")
    print(f"real leaders, mean standardized capability: solo wars {m[war == 1].mean():.2f}, coalition wars {m[war == 2].mean():.2f}")
    rng = np.random.default_rng(SEED)
    tauA = rng.uniform(size=(S, 1, N_J)); tauB = rng.uniform(size=(S, 1, N_J)); tau = rng.uniform(size=(S, 20, KMAX))
    ## partner pool: N_POOL real states drawn from each leader's own solo-mode candidates; their capability relative to the leader, strongest first
    pick = np.argsort(rng.uniform(size=(S, 20)), 1)[:, :N_POOL]
    pool = -np.sort(-np.exp(-np.take_along_axis(dM[:, 0], pick, 1) * S_M), 1)[:, :KMAX]
    print(f"partner pool: strongest partner / leader capability, median {np.median(pool[:, 0]):.2f}, share of leaders whose strongest partner outweighs them {np.mean(pool[:, 0] > 1):.2f}")
    P = draws(n); t0 = time.time()
    global _CTX; _CTX = (P, dM, dR, m, z, tau, pool, tauA, tauB)
    import multiprocessing as mp
    nproc = int(os.environ.get("GAME_PROCS", str(os.cpu_count() or 1))); print(f"processes {nproc}", flush=True)
    os.makedirs(outdir, exist_ok=True); part = os.path.join(outdir, "game22_draws_partial.csv"); rows = []
    def keep(r):   # results saved as draws finish, so a stop keeps what ran (Dec 29)
        rows.append(r)
        if len(rows) % 100 == 0:
            pd.DataFrame(rows).to_csv(part, index=False); print(f"  {len(rows)}/{n} draws, {time.time() - t0:.0f}s", flush=True)
    if nproc > 1:
        with mp.get_context("fork").Pool(nproc) as pool:
            for r in pool.imap_unordered(_run_one, range(n), chunksize=2): keep(r)
    else:
        for i in range(n): keep(_run_one(i))
    rows = sorted(rows, key=lambda r: r["draw"])
    print(f"  {n} draws, {time.time() - t0:.0f}s", flush=True)
    R = pd.DataFrame(rows)
    assert R["s1_conv"].all() and R["s2_conv"].all(), "a fit did not converge"
    os.makedirs(outdir, exist_ok=True); R.to_csv(os.path.join(outdir, "game22_draws.csv"), index=False)
    coal_ok = (R["coal_wars"] >= MIN_COAL_WARS).to_numpy()
    tests = [("H1a stronger targets", "cs_stronger", 1, True), ("H1a less embedded targets", "cs_less_emb", 1, True),
             ("H1b corner (diagonal)", "cs_diag", 1, True), ("H1b interaction beyond parts", "cs_inter", 1, True),
             ("H1c relative weakness (share > 0.5)", "h1c_share", 0.5, True), ("Solo near peers", "solo_peer", -1, False),
             ("H2a stronger side", "h2a", 1, False), ("H2c better-tied side", "h2c", 1, False)]
    srows = []; hits = {}
    for lab, col, sgn, needs_coal in tests:
        v = R[col].to_numpy(); hit = (v > 0.5) if sgn == 0.5 else ((v > 0) if sgn == 1 else (v < 0))
        if needs_coal: hit = hit & coal_ok
        hit = hit & np.isfinite(v); hits[col] = hit
        srows.append(dict(hypothesis=lab, quantity=col, share_pass=hit.mean(), passes=hit.mean() >= PASS, draws=len(v),
                          median=np.nanmedian(v), q10=np.nanquantile(v, 0.1), q90=np.nanquantile(v, 0.9)))
    Sm = pd.DataFrame(srows); Sm.to_csv(os.path.join(outdir, "game22_summary.csv"), index=False)
    ## where in the parameter space the strength hypotheses hold: pass share by tercile of each new parameter
    reg = []
    for nm in ["gamma", "thM", "thR", "eta0", "etaT", "om0", "xi", "kappa"]:
        b = pd.qcut(R[nm], 3, labels=["low", "mid", "high"])
        for lvl in ["low", "mid", "high"]:
            ix = (b == lvl).to_numpy()
            reg.append(dict(parameter=nm, tercile=lvl, lo=R.loc[ix, nm].min(), hi=R.loc[ix, nm].max(), draws=int(ix.sum()),
                            pass_stronger=hits["cs_stronger"][ix].mean(), pass_diag=hits["cs_diag"][ix].mean(), pass_h1c=hits["h1c_share"][ix].mean(),
                            pass_less_emb=hits["cs_less_emb"][ix].mean(), pass_solo_peer=hits["solo_peer"][ix].mean()))
    Rg = pd.DataFrame(reg); Rg.to_csv(os.path.join(outdir, "game22_regions.csv"), index=False)
    print(f"draws with >= {MIN_COAL_WARS:.0f} expected coalition wars: {coal_ok.sum()} of {n}")
    print(f"max grid error {R['grid_err'].max():.2e} | coalition share of wars: median {R['coal_share'].median():.3f} (real {np.mean(war == 2) / np.mean(war > 0):.3f})")
    print(f"simulated leaders, mean standardized capability: solo wars {R['m_solo_war'].median():.2f}, coalition wars {R['m_coal_war'].median():.2f} (medians over draws)")
    print(f"coalition wars: median partners {R['k_coal_war'].median():.2f}, median coalition / leader capability gap {R['A_coal_war'].median():.2f} SD")
    print(Sm.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(Rg.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    return R, Sm, Rg

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else None)
