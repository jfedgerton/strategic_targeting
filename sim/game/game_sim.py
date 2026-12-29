## sim/game/game_sim.py -- targeting game v2: numerical equilibrium on the real stage-1 choice sets, then the paper's fits on the simulated wars.
## Spec = the Claude Doc "Targeting game v2 - simulation setup" (Dec 29 2026, approved by Jared with its defaults). Seed 123.
## Stage 1: initiator picks stay-out, (target, solo) or (target, coalition) by logit on its equilibrium expected utility; the target's war cost is
##   private ~ U[0, 1]; demands are Fearon risk-return optima (closed forms below, checked against a grid every draw); a war follows with prob z.
## Stage 2: joiners choose out / attacker side / defender side by logit on spoils-diluted win chances plus ties.
## Fits use expected outcome shares (no sampling noise), so each draw gives the model's pseudo-true staying-out clogit and joiner MNL.
## Inputs: sim/game/data/s1_gaps.csv.gz (sim/game/dump_gaps.R). Gaps are attacker - target in SD units; strength log ratio = dM * S_M.
import os, sys, time
import numpy as np, pandas as pd, scipy
from scipy.optimize import minimize
from scipy.stats import qmc

SEED = 123
S_M = 3.2682            # scale of the strength gap, logged by R/s1_stayout.R for this frame ("S_M 3.2682"); treated as SD of log capability
PASS = 0.80             # Doc: a hypothesis passes when its sign holds in >= 80% of draws
MIN_COAL_WARS = 5.0     # expected coalition wars below this -> coalition hypotheses scored as fails (Doc: no pass from coalitions that never form)
N_J = 5                 # potential joiners per war (the stratum's first five solo-mode candidates; their real strengths)

def load(repo):
    d = pd.read_csv(os.path.join(repo, "sim/game/data/s1_gaps.csv.gz"))
    d = d.sort_values(["s", "mode"], kind="stable").reset_index(drop=True)
    S = d["s"].nunique()
    assert S == 4232 and len(d) == S * 40, (S, len(d))
    assert d.groupby(["s", "mode"]).size().eq(20).all()
    dM = d["dM"].to_numpy().reshape(S, 2, 20); dR = d["dR"].to_numpy().reshape(S, 2, 20)
    war = d.groupby("s")["war"].first().to_numpy()
    assert np.isfinite(dM).all() and np.isfinite(dR).all()
    return dM, dR, war

PAR = [("c", 0.05, 0.40), ("k", 0.0, 0.30), ("F", 0.0, 0.20), ("delta", 0.0, 2.0), ("kappa", 0.0, 0.50),
       ("rho", 0.25, 1.0), ("mu", 0.05, 0.50), ("phi", 0.0, 1.0), ("eta", 0.0, 0.50), ("cJ", 0.05, 0.40)]

def draws(n):
    U = qmc.LatinHypercube(d=len(PAR), seed=SEED).random(n)
    P = pd.DataFrame({nm: lo + U[:, i] * (hi - lo) for i, (nm, lo, hi) in enumerate(PAR)})
    P["phi"] = np.choose(np.minimum((U[:, 7] * 3).astype(int), 2), [0.0, 0.5, 1.0])   # Doc: phi in {0, 0.5, 1}
    return P

def logistic(x): return 1.0 / (1.0 + np.exp(-x))

def solve_stage1(p, dM, dR):
    c, k, F, de, ka, rho = p["c"], p["k"], p["F"], p["delta"], p["kappa"], p["rho"]
    L = dM * S_M; s = 1.0 + de * logistic(-dR)                     # target support from its ties (more embedded than attacker -> larger)
    P1 = 1.0 / (1.0 + s[:, 0] * np.exp(-L[:, 0]))                  # solo rows
    P2 = (1 + rho) / ((1 + rho) + s[:, 1] * np.exp(-L[:, 1]))      # coalition rows
    z1 = np.clip(np.minimum((1 - c) / 2, 1 - P1), 0, None)
    EU1 = P1 + z1 - z1 ** 2 - z1 * c - k
    r = ka * np.exp(-dR[:, 1])                                     # partner's recruitment cost
    D = (1 - c) ** 2 + 4 * (P2 - r)                                # partner surplus P2 + z(1-c) - z^2 - r >= 0
    sq = np.sqrt(np.clip(D, 0, None)); zlo = np.maximum(((1 - c) - sq) / 2, 0); zhi = np.minimum(((1 - c) + sq) / 2, 1 - P2)
    ok = (D >= 0) & (zlo <= zhi)
    z2 = np.clip((1 - 2 * c) / 2, zlo, zhi)
    EU2 = np.where(ok, P2 + z2 - z2 ** 2 - 2 * z2 * c - r - k - F, -np.inf)
    z2 = np.where(ok, z2, 0.0)
    return dict(P1=P1, P2=P2, z1=z1, z2=z2, EU1=EU1, EU2=EU2, ok=ok, r=r, s=s, L=L)

def grid_check(p, sol, rng, n=400):
    ## numeric optimum over z (grid of 4001) vs the closed form, on n random solo and n random coalition rows
    c, k, F = p["c"], p["k"], p["F"]; S = sol["P1"].shape[0]
    i = rng.integers(0, S, n); j = rng.integers(0, 20, n); u = np.linspace(0, 1, 4001)
    P1 = sol["P1"][i, j]; zg = u[None, :] * (1 - P1)[:, None]
    g1 = (P1[:, None] + zg - zg ** 2 - zg * c - k).max(1)
    e1 = np.abs(g1 - sol["EU1"][i, j]).max()
    P2 = sol["P2"][i, j]; r = sol["r"][i, j]; zg = u[None, :] * (1 - P2)[:, None]
    G = P2[:, None] + zg - zg ** 2; lam = (zg * c + r[:, None]) / G
    v = np.where(lam <= 1, G - 2 * zg * c - r[:, None] - k - F, -np.inf).max(1)
    e = sol["EU2"][i, j]; both = np.isfinite(v) & np.isfinite(e)
    assert (np.isfinite(v) == np.isfinite(e)).mean() > 0.995, "coalition feasibility disagrees with the grid"
    e2 = np.abs(v[both] - e[both]).max() if both.any() else 0.0
    assert e1 < 1e-4 and e2 < 1e-4, (e1, e2)
    return max(e1, e2)

def feats(dM, dR):  # the paper's surface terms
    return np.stack([dM, dM ** 2, dR, dR ** 2, dM * dR], -1)

def fit_s1(q0, q1, q2, F1, F2):
    ## expected-outcome conditional logit: alternatives stay-out (0), 20 solo, 20 coalition; params [k_s, b_s(5), k_c, b_c(5)]
    S = q0.shape[0]; Q = np.concatenate([q0[:, None], q1, q2], 1)
    X = np.zeros((S, 41, 12)); X[:, 1:21, 0] = 1; X[:, 1:21, 1:6] = F1; X[:, 21:, 6] = 1; X[:, 21:, 7:] = F2
    def f(th):
        V = X @ th; m = V.max(1, keepdims=True); lse = m[:, 0] + np.log(np.exp(V - m).sum(1)); Pp = np.exp(V - lse[:, None])
        ll = (Q * V).sum() - (Q.sum(1) * lse).sum(); g = np.einsum("sa,sak->k", Q - Pp * Q.sum(1, keepdims=True), X)
        return -ll, -g
    o = minimize(f, np.zeros(12), jac=True, method="L-BFGS-B", options=dict(maxiter=2000, gtol=1e-7))
    return o.x, o.success, np.abs(o.jac).max()

def fit_s2(W, Xa, Xb, PA, PB, Po):
    ## expected-outcome MNL for joiners: out (0), A, B; params [alpha_A, alpha_B, g_strength, g_ties]
    Qo, QA, QB = W * Po, W * PA, W * PB
    def f(th):
        VA = th[0] + Xa @ th[2:]; VB = th[1] + Xb @ th[2:]; m = np.maximum(np.maximum(VA, VB), 0)
        lse = m + np.log(np.exp(-m) + np.exp(VA - m) + np.exp(VB - m)); pA = np.exp(VA - lse); pB = np.exp(VB - lse)
        ll = (QA * VA + QB * VB - W * lse).sum()
        gA = QA - W * pA; gB = QB - W * pB
        g = np.array([gA.sum(), gB.sum(), (gA[..., None] * Xa).sum((0, 1, 2))[0] + (gB[..., None] * Xb).sum((0, 1, 2))[0],
                      (gA[..., None] * Xa).sum((0, 1, 2))[1] + (gB[..., None] * Xb).sum((0, 1, 2))[1]])
        return -ll, -g
    o = minimize(f, np.zeros(4), jac=True, method="L-BFGS-B", options=dict(maxiter=2000, gtol=1e-7))
    return o.x, o.success

PTS = {"stronger": (-1, 0), "less_emb": (0, 1), "diag": (-1, 1)}
def U_at(b, dm, dr): return b @ np.array([dm, dm ** 2, dr, dr ** 2, dm * dr])

def one_draw(p, dM, dR, tauA, tauB, rng):
    sol = solve_stage1(p, dM, dR); gerr = grid_check(p, sol, rng)
    mu = p["mu"]; S = dM.shape[0]
    V = np.concatenate([np.zeros((S, 1)), sol["EU1"], sol["EU2"]], 1) / mu
    V = V - V.max(1, keepdims=True); E = np.exp(V); pi = E / E.sum(1, keepdims=True)
    q1 = pi[:, 1:21] * sol["z1"]; q2 = pi[:, 21:] * sol["z2"]; q0 = 1 - q1.sum(1) - q2.sum(1)
    assert (q0 > -1e-12).all() and np.isfinite(q1).all() and np.isfinite(q2).all()
    F1 = feats(dM[:, 0], dR[:, 0]); F2 = feats(dM[:, 1], dR[:, 1])
    th, conv, gmax = fit_s1(q0, q1, q2, F1, F2)
    bs, bc = th[1:6], th[7:12]
    out = dict(grid_err=gerr, s1_conv=conv, s1_gmax=gmax, wars=q1.sum() + q2.sum(), coal_wars=q2.sum(),
               coal_share=q2.sum() / (q1.sum() + q2.sum()), coal_avail=sol["ok"].mean())
    for nm, (a, b) in PTS.items(): out[f"cs_{nm}"] = U_at(bc, a, b) - U_at(bs, a, b)
    out["cs_inter"] = -(bc[4] - bs[4])                                         # diag beyond the sum of its parts
    for i, nm in enumerate(["dM", "dM2", "dR", "dR2", "dMR"]): out[f"b_solo_{nm}"], out[f"b_coal_{nm}"] = bs[i], bc[i]
    w2 = q2.ravel(); L2 = sol["L"][:, 1].ravel(); P2 = sol["P2"].ravel()
    out["h1c_share"] = (w2 * ((P2 > 0.5) & (L2 < 0))).sum() / w2.sum() if w2.sum() > 0 else np.nan
    w1 = q1.ravel(); a1 = np.abs(dM[:, 0]).ravel()
    out["solo_peer"] = (w1 * a1).sum() / w1.sum() - a1.mean()
    ## stage 2: each expected war (stratum, alternative) meets N_J joiners with real strengths; ties are fixed uniform draws (seed 123)
    LJ = dM[:, 0, :N_J] * S_M                                                    # initiator - joiner log strength
    J = np.exp(-LJ)[:, None, :]                                                  # joiner strength, initiator = 1
    A = np.concatenate([np.ones((S, 20)), np.full((S, 20), 1 + p["rho"])], 1)[:, :, None]
    Bobs = np.exp(-np.concatenate([sol["L"][:, 0], sol["L"][:, 1]], 1))[:, :, None]   # target capability (observed)
    B = Bobs * np.concatenate([sol["s"][:, 0], sol["s"][:, 1]], 1)[:, :, None]          # with its tie support (in the game)
    nA = np.concatenate([np.ones((S, 20)), np.full((S, 20), 2.0)], 1)[:, :, None]
    PAJ = (A + J) / (A + J + B); PBJ = (B + J) / (A + B + J)
    UA = PAJ / (nA + 1) ** p["phi"] + p["eta"] * tauA - p["cJ"]; UB = PBJ / 2 ** p["phi"] + p["eta"] * tauB - p["cJ"]
    m = np.maximum(np.maximum(UA, UB), 0) / mu; eo, ea, eb = np.exp(-m), np.exp(UA / mu - m), np.exp(UB / mu - m); den = eo + ea + eb
    W = np.concatenate([q1, q2], 1)[:, :, None] * np.ones_like(UA)
    xA = np.stack([np.broadcast_to((np.log(A) - np.log(Bobs)) / S_M, UA.shape), np.broadcast_to(tauA, UA.shape)], -1)
    xB = np.stack([np.broadcast_to((np.log(Bobs) - np.log(A)) / S_M, UA.shape), np.broadcast_to(tauB, UA.shape)], -1)
    g, conv2 = fit_s2(W, xA, xB, ea / den, eb / den, eo / den)
    out.update(s2_conv=conv2, h2a=g[2], h2c=g[3], join_rate=((ea + eb) / den * W).sum() / W.sum())
    return out

_CTX = None
def _run_one(i):
    ## each draw gets its own grid-check stream (seed 123 + draw), so results do not depend on the number of processes
    P, dM, dR, tauA, tauB = _CTX; p = P.iloc[i].to_dict()
    r = one_draw(p, dM, dR, tauA, tauB, np.random.default_rng(SEED + 1 + i)); r.update(p); r["draw"] = i + 1; return r

def main(repo, outdir, n=None):
    n = n or int(os.environ.get("GAME_DRAWS", "2000"))
    print(f"python {sys.version.split()[0]} | numpy {np.__version__} | pandas {pd.__version__} | scipy {scipy.__version__} | draws {n} | seed {SEED}")
    dM, dR, war = load(repo); S = dM.shape[0]
    print(f"strata {S} | real war strata {np.sum(war > 0)} (solo {np.sum(war == 1)}, coalition {np.sum(war == 2)})")
    rng = np.random.default_rng(SEED)
    tauA = rng.uniform(size=(S, 1, N_J)); tauB = rng.uniform(size=(S, 1, N_J))
    P = draws(n); t0 = time.time()
    global _CTX; _CTX = (P, dM, dR, tauA, tauB)
    import multiprocessing as mp
    nproc = int(os.environ.get("GAME_PROCS", str(max(1, (os.cpu_count() or 1) - 1))))
    print(f"processes {nproc}", flush=True)
    if nproc > 1:
        with mp.get_context("fork").Pool(nproc) as pool: rows = pool.map(_run_one, range(n), chunksize=4)
    else: rows = [_run_one(i) for i in range(n)]
    print(f"  {n} draws, {time.time() - t0:.0f}s", flush=True)
    R = pd.DataFrame(rows)
    assert R["s1_conv"].all() and R["s2_conv"].all(), "a fit did not converge"
    os.makedirs(outdir, exist_ok=True); R.to_csv(os.path.join(outdir, "game_draws.csv"), index=False)
    coal_ok = R["coal_wars"] >= MIN_COAL_WARS
    tests = [("H1a stronger targets", "cs_stronger", 1, True), ("H1a less embedded targets", "cs_less_emb", 1, True),
             ("H1b corner (diagonal)", "cs_diag", 1, True), ("H1b interaction beyond parts", "cs_inter", 1, True),
             ("H1c relative weakness (share > 0.5)", "h1c_share", 0.5, True), ("Solo near peers", "solo_peer", -1, False),
             ("H2a stronger side", "h2a", 1, False), ("H2c better-tied side", "h2c", 1, False)]
    srows = []
    for lab, col, sgn, needs_coal in tests:
        v = R[col].to_numpy()
        hit = (v > 0.5) if sgn == 0.5 else ((v > 0) if sgn == 1 else (v < 0))
        if needs_coal: hit = hit & coal_ok.to_numpy()
        hit = hit & np.isfinite(v)
        srows.append(dict(hypothesis=lab, quantity=col, share_pass=hit.mean(), passes=hit.mean() >= PASS, draws=len(v),
                          median=np.nanmedian(v), q10=np.nanquantile(v, 0.1), q90=np.nanquantile(v, 0.9)))
    Sm = pd.DataFrame(srows); Sm.to_csv(os.path.join(outdir, "game_summary.csv"), index=False)
    print(f"draws with >= {MIN_COAL_WARS:.0f} expected coalition wars: {coal_ok.sum()} of {n}")
    print(f"max grid error {R['grid_err'].max():.2e} | coalition share of wars: median {R['coal_share'].median():.3f} (real 0.113)")
    print(Sm.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    return R, Sm

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else None)
