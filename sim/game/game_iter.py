## sim/game/game_iter.py -- one-change-at-a-time iterations on v2.1 (Dec 29 2026, Jared: add one mechanism at a time, keep it if it fixes
##   the failing tests). Step 1 (ITER_STEP>=1): burden sharing. Extra war cost beta*(1 - P) grows as the target gets stronger; a coalition
##   splits it by capability (leader 1/A, partner rho(1-d)/A). beta = 0 is v2.1 exactly; beta drawn on [0, 2] by its own LHS (seed 124)
##   so the v2.1 parameters are the same draws.
## Base: sim/game/game_sim21.py -- targeting game v2.1 (Claude Doc "Targeting game v2 - simulation setup", sections "Version 2.1 ...", Dec 29 2026,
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
RHO = None
S_M = 3.2682            # strength-gap scale of the frame: log capability gap = dM * S_M (R/s1_stayout.R)
PASS = 0.80
MIN_COAL_WARS = 5.0
N_J = 5
STEP = int(os.environ.get("ITER_STEP", "1"))
## Step R1 (Dec 30 2026, Jared approved; one change on v2.1 with beta = 0): the partner is real. Each stratum's partner is the initiator's most
## strongly tied state in the main network at t-1 (my pick: the closest tie; top 5 kept in the data for later steps). Its capability relative to
## the initiator, rho = exp(log-capability gap), replaces the drawn rho (no cap: a partner can be stronger), and its real tie to each candidate
## target, as a percentile in [0, 1], replaces the uniform tau in the defection rule. Inputs: sim/game/data/s1_partner.csv.gz (s, rho_log) and
## sim/game/data/s1_partner_ties.csv.gz (s, j, tau; coalition-mode slots in s1_gaps order), written on Roar by sim/game/dump_partners.R.
R1 = os.environ.get("ITER_R1", "0") == "1"
NX = 401                # demand grid for the coalition optimum (plus the two kinks as extra candidates)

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
       ("rho", 0.25, 1.0), ("mu", 0.05, 0.50), ("phi", 0.0, 1.0), ("eta", 0.0, 0.50), ("cJ", 0.05, 0.40),
       ("gamma", 0.2, 1.0), ("thM", 0.0, 2.0), ("thR", 0.0, 2.0), ("eta0", -2.0, 1.0), ("etaT", 0.0, 2.0), ("om0", 0.0, 0.8), ("xi", 0.0, 1.0)]

def draws(n):
    U = qmc.LatinHypercube(d=len(PAR), seed=SEED).random(n)
    P = pd.DataFrame({nm: lo + U[:, i] * (hi - lo) for i, (nm, lo, hi) in enumerate(PAR)})
    P["phi"] = np.choose(np.minimum((U[:, 7] * 3).astype(int), 2), [0.0, 0.5, 1.0])
    P["beta"] = 2.0 * qmc.LatinHypercube(d=1, seed=SEED + 1).random(n)[:, 0] if STEP >= 1 else 0.0
    return P

def clip01(x): return np.clip(x, 0.0, 1.0)

def coal_eu(x, P2, P1c, om, d, q, r, c, cI, k, F, cP=None):
    ## coalition payoff to the leader at demand x (broadcast); -inf where the partner's share would exceed 1
    ## cP = partner's war cost (step 1: c plus its capability share of the extra cost); cI = leader's war cost
    if cP is None: cP = c
    w = (1 - om) * clip01(x - P2) + om * clip01(x - P1c)
    G = (1 - w) * x + w * P2
    need = w * (1 - d) * cP + r
    eu = G - need / q - w * cI - k - F
    return np.where(need <= q * G, eu, -np.inf), w

def solve_stage1(p, dM, dR, m, z, tau):
    c, k, F, de, ka, rho, g = p["c"], p["k"], p["F"], p["delta"], p["kappa"], (RHO if R1 else p["rho"]), p["gamma"]
    L = dM * S_M; s = 1.0 + de * logistic(-dR); B = (s * np.exp(-L)) ** g          # target's effective strength, raised to gamma
    cI = (c * np.exp(-p["xi"] * m))[:, None]                                       # leader's war cost (hard bargaining)
    P1 = 1.0 / (1.0 + B[:, 0])
    cI1 = cI * (1 + p["beta"] * (1 - P1))                                          # step 1: solo initiator bears all the extra cost
    z1 = np.clip(np.minimum((1 - cI1) / 2, 1 - P1), 0, None)
    EU1 = P1 + z1 - z1 ** 2 - z1 * cI1 - k
    C = (p["thM"] * m + p["thR"] * z)[:, None]
    q = logistic(C) * np.ones((1, 20)); d = logistic(p["eta0"] + p["etaT"] * tau - C)
    A = 1 + rho * (1 - d); P2 = A ** g / (A ** g + B[:, 1]); P1c = 1.0 / (1.0 + B[:, 1])
    om = p["om0"] * logistic(dR[:, 1]); r = ka * np.exp(-dR[:, 1])
    ex = p["beta"] * (1 - P2)                                                      # step 1: extra cost of fighting this target as a coalition
    cI2 = cI * (1 + ex / A); cP2 = c * (1 + ex * rho / A)                          # split by capability: leader 1/A, partner rho/A
    S = dM.shape[0]; EU2 = np.empty((S, 20)); X2 = np.empty((S, 20)); W2 = np.empty((S, 20))
    u = np.linspace(0, 1, NX)
    for a in range(0, S, 400):                                                     # chunks keep memory small
        sl = slice(a, a + 400)
        xs = np.concatenate([np.broadcast_to(u, P2[sl].shape + (NX,)), P2[sl][..., None], P1c[sl][..., None]], -1)
        e, w = coal_eu(xs, P2[sl][..., None], P1c[sl][..., None], om[sl][..., None], d[sl][..., None], q[sl][..., None],
                       r[sl][..., None], c, cI2[sl][..., None], k, F, cP2[sl][..., None])
        j = e.argmax(-1); xb = np.take_along_axis(xs, j[..., None], -1)[..., 0]
        ## local refinement (Dec 29, after the first full run stopped on a 0.0036 grid miss): 81 points within one coarse step of the best
        xr = np.clip(xb[..., None] + np.linspace(-1.0 / (NX - 1), 1.0 / (NX - 1), 81), 0.0, 1.0)
        er, wr = coal_eu(xr, P2[sl][..., None], P1c[sl][..., None], om[sl][..., None], d[sl][..., None], q[sl][..., None],
                         r[sl][..., None], c, cI2[sl][..., None], k, F, cP2[sl][..., None])
        xs = np.concatenate([xs, xr], -1); e = np.concatenate([e, er], -1); w = np.concatenate([w, wr], -1)
        j = e.argmax(-1); EU2[sl] = np.take_along_axis(e, j[..., None], -1)[..., 0]
        X2[sl] = np.take_along_axis(xs, j[..., None], -1)[..., 0]; W2[sl] = np.take_along_axis(w, j[..., None], -1)[..., 0]
    W2 = np.where(np.isfinite(EU2), W2, 0.0)
    return dict(P1=P1, P2=P2, P1c=P1c, z1=z1, w2=W2, x2=X2, EU1=EU1, EU2=EU2, ok=np.isfinite(EU2), d=d, q=q, om=om, A=A, r=r, s=s, L=L, cI=cI, cI1=cI1, cI2=cI2, cP2=cP2)

def grid_check(p, sol, rng, n=300):
    ## coalition optimum vs a 20,001-point grid on random rows; solo closed form vs a grid
    c, k, F = p["c"], p["k"], p["F"]; S = sol["P1"].shape[0]
    i = rng.integers(0, S, n); j = rng.integers(0, 20, n); u = np.linspace(0, 1, 20001)
    P1 = sol["P1"][i, j]; cI = sol["cI1"][i, j]; zg = u[None, :] * (1 - P1)[:, None]
    g1 = (P1[:, None] + zg - zg ** 2 - zg * cI[:, None] - k).max(1); e1 = np.abs(g1 - sol["EU1"][i, j]).max()
    e, _ = coal_eu(u[None, :], sol["P2"][i, j][:, None], sol["P1c"][i, j][:, None], sol["om"][i, j][:, None], sol["d"][i, j][:, None],
                   sol["q"][i, j][:, None], sol["r"][i, j][:, None], c, sol["cI2"][i, j][:, None], k, F, sol["cP2"][i, j][:, None])
    v = e.max(1); ee = sol["EU2"][i, j]; both = np.isfinite(v) & np.isfinite(ee)
    assert (np.isfinite(v) == np.isfinite(ee)).mean() > 0.99, "coalition feasibility disagrees with the fine grid"
    e2 = np.max(v[both] - ee[both]) if both.any() else 0.0                          # how much the fine grid beats the coarse optimum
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

def one_draw(p, dM, dR, m, z, tau, tauA, tauB, rng):
    sol = solve_stage1(p, dM, dR, m, z, tau); gerr = grid_check(p, sol, rng)
    mu = p["mu"]; S = dM.shape[0]
    V = np.concatenate([np.zeros((S, 1)), sol["EU1"], sol["EU2"]], 1) / mu
    V = V - V.max(1, keepdims=True); E = np.exp(V); pi = E / E.sum(1, keepdims=True)
    q1 = pi[:, 1:21] * sol["z1"]; q2 = pi[:, 21:] * sol["w2"]; q0 = 1 - q1.sum(1) - q2.sum(1)
    assert (q0 > -1e-12).all() and np.isfinite(q1).all() and np.isfinite(q2).all()
    th, conv, gmax = fit_s1(q0, q1, q2, feats(dM[:, 0], dR[:, 0]), feats(dM[:, 1], dR[:, 1]))
    bs, bc = th[1:6], th[7:12]
    out = dict(grid_err=gerr, s1_conv=conv, s1_gmax=gmax, wars=q1.sum() + q2.sum(), coal_wars=q2.sum(),
               coal_share=q2.sum() / (q1.sum() + q2.sum()), coal_avail=sol["ok"].mean(),
               defect_war=(q2 * sol["d"]).sum() / max(q2.sum(), 1e-12), misread_war=(q2 * sol["om"]).sum() / max(q2.sum(), 1e-12),
               m_solo_war=(q1.sum(1) * m).sum() / q1.sum(), m_coal_war=(q2.sum(1) * m).sum() / max(q2.sum(), 1e-12))
    for nm, (a, b) in PTS.items(): out[f"cs_{nm}"] = U_at(bc, a, b) - U_at(bs, a, b)
    out["cs_inter"] = -(bc[4] - bs[4])
    w2 = q2.ravel(); L2 = sol["L"][:, 1].ravel(); P2 = sol["P2"].ravel()
    out["h1c_share"] = (w2 * ((P2 > 0.5) & (L2 < 0))).sum() / w2.sum() if w2.sum() > 0 else np.nan   # old H1c rule; diagnostic only (Dec 29)
    ## H1c as Jared stated it (Dec 29 rescoring): coalitions fight weaker and less embedded states in absolute terms, i.e. the realized
    ## coalition-war gaps (attacker - target) are positive on both axes. h1c_abs = min of the two means; passes when > 0.
    tw = max(q2.sum(), 1e-12); out["coal_dM_war"] = (q2 * dM[:, 1]).sum() / tw; out["coal_dR_war"] = (q2 * dR[:, 1]).sum() / tw
    out["coal_str_share"] = (q2 * (dM[:, 1] < 0)).sum() / tw; out["h1c_abs"] = min(out["coal_dM_war"], out["coal_dR_war"])
    sw = q1.sum(); out["solo_dM_war"] = (q1 * dM[:, 0]).sum() / sw; out["solo_dR_war"] = (q1 * dR[:, 0]).sum() / sw
    w1 = q1.ravel(); a1 = np.abs(dM[:, 0]).ravel(); out["solo_peer"] = (w1 * a1).sum() / w1.sum() - a1.mean()
    ## stage 2: joiners see the realized war; coalition wars split into partner-stayed (1 - d) and partner-defected (d) branches
    g = p["gamma"]; LJ = dM[:, 0, :N_J] * S_M; J = np.exp(-LJ)[:, None, :]
    Bobs = np.exp(-np.concatenate([sol["L"][:, 0], sol["L"][:, 1], sol["L"][:, 1]], 1))[:, :, None]
    B = Bobs * np.concatenate([sol["s"][:, 0], sol["s"][:, 1], sol["s"][:, 1]], 1)[:, :, None]
    Ac = (1 + RHO) * np.ones((S, 20)) if R1 else np.full((S, 20), 1 + p["rho"])
    A = np.concatenate([np.ones((S, 20)), Ac, np.ones((S, 20))], 1)[:, :, None]
    nA = np.concatenate([np.ones((S, 20)), np.full((S, 20), 2.0), np.ones((S, 20))], 1)[:, :, None]
    Wb = np.concatenate([q1, q2 * (1 - sol["d"]), q2 * sol["d"]], 1)[:, :, None] * np.ones((1, 1, N_J))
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
    P, dM, dR, m, z, tau, tauA, tauB = _CTX; p = P.iloc[i].to_dict()
    r = one_draw(p, dM, dR, m, z, tau, tauA, tauB, np.random.default_rng(SEED + 1 + i)); r.update(p); r["draw"] = i + 1; return r

def main(dgap, dinit, outdir, n=None):
    n = n or int(os.environ.get("GAME_DRAWS", "2000"))
    print(f"python {sys.version.split()[0]} | numpy {np.__version__} | pandas {pd.__version__} | scipy {scipy.__version__} | draws {n} | seed {SEED}")
    dM, dR, war, m, z = load(dgap, dinit); S = dM.shape[0]
    print(f"strata {S} | real war strata {np.sum(war > 0)} (solo {np.sum(war == 1)}, coalition {np.sum(war == 2)}) | cor(m, zeta) {np.corrcoef(m, z)[0, 1]:.2f}")
    print(f"real leaders, mean standardized capability: solo wars {m[war == 1].mean():.2f}, coalition wars {m[war == 2].mean():.2f}")
    rng = np.random.default_rng(SEED)
    tauA = rng.uniform(size=(S, 1, N_J)); tauB = rng.uniform(size=(S, 1, N_J)); tau = rng.uniform(size=(S, 20))
    if R1:
        global RHO
        dd = os.path.dirname(dgap); Pp = pd.read_csv(os.path.join(dd, "s1_partner.csv.gz")).sort_values("s")
        Pt = pd.read_csv(os.path.join(dd, "s1_partner_ties.csv.gz")).sort_values(["s", "j"])
        assert len(Pp) == S and (Pp["s"].to_numpy() == np.arange(1, S + 1)).all() and np.isfinite(Pp["rho_log"]).all()
        assert len(Pt) == S * 20 and Pt["tau"].between(0, 1).all() and (Pt.groupby("s")["j"].apply(lambda v: list(v) == list(range(1, 21)))).all()
        RHO = np.exp(Pp["rho_log"].to_numpy())[:, None]; tau = Pt["tau"].to_numpy().reshape(S, 20)
        print(f"R1 real partners: partner / initiator capability median {np.median(RHO):.2f}, share partner stronger {np.mean(RHO > 1):.2f}, "
              f"q10-q90 {np.quantile(RHO, 0.1):.2f}-{np.quantile(RHO, 0.9):.2f} | partner-target tie percentile mean {tau.mean():.2f}")
    P = draws(n); t0 = time.time()
    global _CTX; _CTX = (P, dM, dR, m, z, tau, tauA, tauB)
    import multiprocessing as mp
    nproc = int(os.environ.get("GAME_PROCS", str(os.cpu_count() or 1))); print(f"processes {nproc}", flush=True)
    os.makedirs(outdir, exist_ok=True); part = os.path.join(outdir, f"iter{STEP}{'_R1' if R1 else ''}_draws_partial.csv"); rows = []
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
    os.makedirs(outdir, exist_ok=True); R.to_csv(os.path.join(outdir, f"iter{STEP}{'_R1' if R1 else ''}_draws.csv"), index=False)
    coal_ok = (R["coal_wars"] >= MIN_COAL_WARS).to_numpy()
    tests = [("H1a stronger targets", "cs_stronger", 1, True), ("H1a less embedded targets", "cs_less_emb", 1, True),
             ("H1b corner (diagonal)", "cs_diag", 1, True), ("H1b interaction beyond parts", "cs_inter", 1, True),
             ("H1c weaker and less embedded, absolute", "h1c_abs", 1, True), ("Solo near peers", "solo_peer", -1, False),
             ("H2a stronger side", "h2a", 1, False), ("H2c better-tied side", "h2c", 1, False)]
    srows = []; hits = {}
    for lab, col, sgn, needs_coal in tests:
        v = R[col].to_numpy(); hit = (v > 0.5) if sgn == 0.5 else ((v > 0) if sgn == 1 else (v < 0))
        if needs_coal: hit = hit & coal_ok
        hit = hit & np.isfinite(v); hits[col] = hit
        srows.append(dict(hypothesis=lab, quantity=col, share_pass=hit.mean(), passes=hit.mean() >= PASS, draws=len(v),
                          median=np.nanmedian(v), q10=np.nanquantile(v, 0.1), q90=np.nanquantile(v, 0.9)))
    Sm = pd.DataFrame(srows); Sm.to_csv(os.path.join(outdir, f"iter{STEP}{'_R1' if R1 else ''}_summary.csv"), index=False)
    ## where in the parameter space the strength hypotheses hold: pass share by tercile of each new parameter
    reg = []
    for nm in ["gamma", "thM", "thR", "eta0", "etaT", "om0", "xi"] + ([] if R1 else ["rho"]) + (["beta"] if STEP >= 1 else []):
        b = pd.qcut(R[nm], 3, labels=["low", "mid", "high"])
        for lvl in ["low", "mid", "high"]:
            ix = (b == lvl).to_numpy()
            reg.append(dict(parameter=nm, tercile=lvl, lo=R.loc[ix, nm].min(), hi=R.loc[ix, nm].max(), draws=int(ix.sum()),
                            pass_stronger=hits["cs_stronger"][ix].mean(), pass_diag=hits["cs_diag"][ix].mean(), pass_h1c=hits["h1c_abs"][ix].mean(),
                            pass_less_emb=hits["cs_less_emb"][ix].mean(), pass_solo_peer=hits["solo_peer"][ix].mean()))
    Rg = pd.DataFrame(reg); Rg.to_csv(os.path.join(outdir, f"iter{STEP}{'_R1' if R1 else ''}_regions.csv"), index=False)
    print(f"draws with >= {MIN_COAL_WARS:.0f} expected coalition wars: {coal_ok.sum()} of {n}")
    print(f"max grid error {R['grid_err'].max():.2e} | coalition share of wars: median {R['coal_share'].median():.3f} (real {np.mean(war == 2) / np.mean(war > 0):.3f})")
    print(f"simulated leaders, mean standardized capability: solo wars {R['m_solo_war'].median():.2f}, coalition wars {R['m_coal_war'].median():.2f} (medians over draws)")
    ## real values, main 1/n frame (Roar export, 1/n weights, Dec 29): coalition wars dM +0.412, dR +0.483, share target stronger 0.372;
    ## solo wars dM +0.141, dR +0.055, share target stronger 0.429
    print("realized gaps in war (median over draws vs real): coalition dM %.2f (+0.41) dR %.2f (+0.48) share stronger %.2f (0.37) | solo dM %.2f (+0.14) dR %.2f (+0.06)"
          % tuple(R[c].median() for c in ["coal_dM_war", "coal_dR_war", "coal_str_share", "solo_dM_war", "solo_dR_war"]))
    print(Sm.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(Rg.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    return R, Sm, Rg

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else None)
