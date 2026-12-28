"""Threshold-model tournament for initiation and joining (PI-approved plan, 2026-12-23).

One shared shell, five joining mechanisms (T0-T4). Each replicate draws initiation opportunities on the real
state system until it has N_WARS wars, runs monthly joining rounds for each war, then fits the paper's two
estimators to the simulated wars and returns the frozen fingerprints (fingerprints.json) plus diagnostics.

Shell (identical for every entry):
  world       real state-years (log CINC share M at t, relational position R, book-measure ties, capital distance)
  initiation  initiator i (drawn with weight cs^0.5) scores every candidate j by
                  U_ij = V0 * P_A * s_i * prize_ij - DIST * logD_ij + PHI * z_j + Gumbel
              P_A   = expected win probability with the anticipated cascade (EA, EB: capability expected to join A, B)
              s_i   = cs_i / (cs_i + EA), the initiator's share of the spoils
              prize = cs_j / (cs_i + cs_j)
              attacks its best target if U* > KAPPA0 + Gumbel (outside option); otherwise no war (deterrence)
  joining     12 monthly rounds; each non-participant k picks out / A / B with
                  u_ks = a0 + BT * tie(k, s) - BO * tie(k, other) - GAMMA * logD(k, s) + g_s(k)
              tie(k, s) = mean tie of k to the members of side s; logD(k, s) = log distance to the nearest member
              g_s is the mechanism term; sides update after every round
  coding      coalition war = at least one state joins A in round 1 (the 1-month window)
  estimation  stage 1: conditional logit over all candidates, (dM, dM2, dR, dR2, dMxdR) by type + logD + contiguity
              stage 2: multinomial logit (out / A / B) on every non-participant-round, alternative-specific
                       own tie, opposing tie, side capability share, log side sizes, log distance

Mechanism terms g_s(k) (P_s = win probability of side s without k, P_s' = with k):
  T0 ties only      g = 0 (tie weight BT = BO varies)
  T1 bandwagoning   g = OMEGA * (2 P_s' - 1)                      join the likely winner
  T2 balancing      g = OMEGA * 4 (P_s' - P_s) * 1[P_s < 0.5]     join the weaker side when your entry moves it
  T3 mixed          g = ALPHA * T2 + (1 - ALPHA) * T1 (OMEGA = 2)
  T4 pariah         T3 at ALPHA = 0.5, plus a hidden target trait z_j = -RHO * R_std + sqrt(1 - RHO^2) e that adds PHI z_j
                    to the value of attacking j (isolated states attacked for another reason)
"""
import json, time
import numpy as np
import pandas as pd

# ---- fixed shell parameters (set before any run; never tuned to the fingerprints) --------------------------------------------
SHELL = dict(N_WARS=500, ROUNDS=12, V0=4.0, DIST=0.5, KAPPA0=None, BT=2.0, BO=2.0, GAMMA=1.0, RHO=0.6,
             JOINERS_PER_WAR=0.69)  # target mean joiners per war: (121 A + 184 B + 71 O) / 544 disputes in the main cell
ENTRIES = {
    "T0": [dict(BT=1.0, BO=1.0), dict(BT=2.0, BO=2.0), dict(BT=3.0, BO=3.0)],
    "T1": [dict(OMEGA=1.0), dict(OMEGA=2.0), dict(OMEGA=4.0)],
    "T2": [dict(OMEGA=1.0), dict(OMEGA=2.0), dict(OMEGA=4.0)],
    "T3": [dict(ALPHA=0.25, OMEGA=2.0), dict(ALPHA=0.5, OMEGA=2.0), dict(ALPHA=0.75, OMEGA=2.0)],
    "T4": [dict(ALPHA=0.5, OMEGA=2.0, PHI=0.5), dict(ALPHA=0.5, OMEGA=2.0, PHI=1.0), dict(ALPHA=0.5, OMEGA=2.0, PHI=2.0)],
}


# ---- world ---------------------------------------------------------------------------------------------------------------------
def load_world(folder):
    import os
    ext = ".csv" if os.path.exists(f"{folder}/state_years.csv") else ".csv.gz"   # Dec 28: the repo carries world_gz/ (gzip)
    sy = pd.read_csv(f"{folder}/state_years{ext}")
    ties = pd.read_csv(f"{folder}/ties{ext}")
    dy = pd.read_csv(f"{folder}/dyads{ext}")
    assert sy.duplicated(["ccode", "year"]).sum() == 0 and (ties.w > 0).all()
    world = {}
    tg = dict(tuple(ties.groupby("year"))); dg = dict(tuple(dy.groupby("year")))
    for y, g in sy.groupby("year"):
        cc = g.ccode.to_numpy(); n = len(cc); pos = {c: i for i, c in enumerate(cc)}
        T = np.zeros((n, n)); L = np.full((n, n), np.nan); C = np.zeros((n, n))
        if y in tg:
            t = tg[y]; a = t.a.map(pos); b = t.b.map(pos); ok = a.notna() & b.notna()
            ia, ib = a[ok].astype(int).to_numpy(), b[ok].astype(int).to_numpy(); w = t.w[ok].to_numpy()
            T[ia, ib] = w; T[ib, ia] = w
        if y in dg:
            d = dg[y]; a = d.c1.map(pos); b = d.c2.map(pos); ok = a.notna() & b.notna()
            ia, ib = a[ok].astype(int).to_numpy(), b[ok].astype(int).to_numpy()
            ld = np.log1p(d.capdist[ok].to_numpy()); ct = d.contig[ok].to_numpy()
            L[ia, ib] = ld; L[ib, ia] = ld; C[ia, ib] = ct; C[ib, ia] = ct
        fill = np.nanmedian(L) if np.isfinite(L).any() else 8.0
        L = np.where(np.isfinite(L), L, fill); np.fill_diagonal(L, 0.0); np.fill_diagonal(T, 0.0)
        M = g.M.to_numpy(); R = g.R.to_numpy()
        world[int(y)] = dict(cc=cc, n=n, M=M, R=R, cs=np.exp(M), Rstd=(R - R.mean()) / (R.std() + 1e-12), T=T, L=L, C=C)
    return world


# ---- mechanism ---------------------------------------------------------------------------------------------------------------
def g_term(entry, par, capS, capO, csk):
    """mechanism term for joining side S (capability capS) against side O, for joiner capability csk (broadcastable)."""
    tot = capS + capO
    p_without = capS / tot
    p_with = (capS + csk) / (tot + csk)
    band = 2.0 * p_with - 1.0
    bal = 4.0 * (p_with - p_without) * (p_without < 0.5)
    if entry == "T0":
        return np.zeros(np.broadcast(capS, capO, csk).shape)
    if entry == "T1":
        return par["OMEGA"] * band
    if entry == "T2":
        return par["OMEGA"] * bal
    a = par["ALPHA"]
    return par["OMEGA"] * (a * bal + (1 - a) * band)  # T3, T4


def join_probs(entry, par, a0, tA, tB, lA, lB, capA, capB, csk):
    """per-round probabilities of joining A and B (out is the base option)."""
    BT, BO, GA = par.get("BT", SHELL["BT"]), par.get("BO", SHELL["BO"]), SHELL["GAMMA"]
    uA = a0 + BT * tA - BO * tB - GA * lA + g_term(entry, par, capA, capB, csk)
    uB = a0 + BT * tB - BO * tA - GA * lB + g_term(entry, par, capB, capA, csk)
    m = np.maximum(0.0, np.maximum(uA, uB))
    eA, eB, e0 = np.exp(uA - m), np.exp(uB - m), np.exp(-m)
    den = e0 + eA + eB
    return eA / den, eB / den


# ---- one replicate ---------------------------------------------------------------------------------------------------------------
def simulate(world, entry, par, a0, kappa0, seed, n_wars=None, keep_rows=True):
    rng = np.random.default_rng(seed)
    n_wars = n_wars or SHELL["N_WARS"]; R_ = SHELL["ROUNDS"]
    years = np.array(sorted(world)); yw = np.array([world[y]["n"] for y in years], float); yw /= yw.sum()
    phi = par.get("PHI", 0.0); rho = SHELL["RHO"]
    zcache = {}
    s1, s2, diag = [], [], dict(opps=0, wars=0, coal=0, joiners=0, pivotal=0, joinA=0, joinB=0)
    while diag["wars"] < n_wars:
        y = int(rng.choice(years, p=yw)); w = world[y]; n = w["n"]
        if n < 3:
            continue
        diag["opps"] += 1
        wi = np.sqrt(w["cs"]); i = int(rng.choice(n, p=wi / wi.sum()))
        if phi > 0:
            if y not in zcache:
                zcache[y] = -rho * w["Rstd"] + np.sqrt(1 - rho ** 2) * rng.standard_normal(n)
            z = zcache[y]
        else:
            z = np.zeros(n)
        cs, T, L = w["cs"], w["T"], w["L"]
        # anticipated cascade for every candidate j: A = {i}, B = {j}; joiners k over all states (k != i, j)
        tA = np.repeat(T[:, [i]], n, axis=1)          # k x j: tie of k to i
        tB = T                                          # k x j: tie of k to j
        lA = np.repeat(L[:, [i]], n, axis=1); lB = L
        pA, pB = join_probs(entry, par, a0, tA, tB, lA, lB, cs[i], cs[None, :], cs[:, None])
        mask = np.ones((n, n)); mask[i, :] = 0; np.fill_diagonal(mask, 0)
        qA = (1 - (1 - pA) ** R_) * mask; qB = (1 - (1 - pB) ** R_) * mask
        EA = cs @ qA; EB = cs @ qB
        PA = (cs[i] + EA) / (cs[i] + EA + cs + EB); share = cs[i] / (cs[i] + EA); prize = cs / (cs[i] + cs)
        U = SHELL["V0"] * PA * share * prize - SHELL["DIST"] * L[i] + phi * z + rng.gumbel(size=n)
        U[i] = -np.inf
        j = int(np.argmax(U))
        if U[j] <= kappa0 + rng.gumbel():
            continue                                     # deterred / no failed bargain: no war, no record
        # ---- war: monthly joining rounds ----
        A, Bs = [i], [j]; part = np.zeros(n, bool); part[[i, j]] = True; coal = False
        rows = []
        for r in range(R_):
            k = np.where(~part)[0]
            if len(k) == 0:
                break
            capA, capB = cs[A].sum(), cs[Bs].sum()
            tAk = T[np.ix_(k, A)].mean(1); tBk = T[np.ix_(k, Bs)].mean(1)
            lAk = L[np.ix_(k, A)].min(1); lBk = L[np.ix_(k, Bs)].min(1)
            pa, pb = join_probs(entry, par, a0, tAk, tBk, lAk, lBk, capA, capB, cs[k])
            u = rng.random(len(k)); ya = u < pa; yb = (~ya) & (u < pa + pb)
            if keep_rows:
                rows.append(np.column_stack([np.full(len(k), diag["wars"]), np.full(len(k), r), tAk, tBk, np.full(len(k), capA / (capA + capB)),
                                             np.full(len(k), np.log(len(A))), np.full(len(k), np.log(len(Bs))), lAk, lBk, ya, yb]))
            for kk in k[ya | yb]:
                side_a = bool(ya[k == kk][0])
                before = capA > capB; after = (capA + cs[kk] > capB) if side_a else (capA > capB + cs[kk])
                diag["pivotal"] += int(before != after)
            if ya.any() and r == 0:
                coal = True
            A += list(k[ya]); Bs += list(k[yb]); part[k[ya | yb]] = True
            diag["joiners"] += int(ya.sum() + yb.sum()); diag["joinA"] += int(ya.sum()); diag["joinB"] += int(yb.sum())
        diag["coal"] += int(coal)
        if keep_rows:
            s1.append((y, i, j, int(coal))); s2.extend(rows)
        diag["wars"] += 1
    return s1, (np.vstack(s2) if s2 else None), diag


# ---- estimators (Newton with step-halving; same algorithm as sim/twoway_appendix/sim_twoway.R clogit / mnl) --------------------
def _clogit_ll(b, X, ch, grp_start):
    eta = X @ b; out = 0.0
    for s, e, c in zip(grp_start[:-1], grp_start[1:], ch):
        v = eta[s:e]; m = v.max(); out += v[c - s] - m - np.log(np.exp(v - m).sum())
    return out


def clogit(X, ch, grp_start, it=60):
    p = X.shape[1]; b = np.zeros(p); ll = _clogit_ll(b, X, ch, grp_start)
    gid = np.repeat(np.arange(len(ch)), np.diff(grp_start))
    for _ in range(it):
        eta = X @ b; mx = np.maximum.reduceat(eta, grp_start[:-1])[gid]; e = np.exp(eta - mx)
        den = np.add.reduceat(e, grp_start[:-1])[gid]; pr = e / den
        xb = np.vstack([np.add.reduceat(X[:, c] * pr, grp_start[:-1]) for c in range(p)]).T[gid]
        Xc = X - xb; g = Xc[ch].sum(0); H = (Xc * pr[:, None]).T @ Xc
        step = np.linalg.lstsq(H, g, rcond=None)[0]; h = 1.0
        while True:
            ll1 = _clogit_ll(b + h * step, X, ch, grp_start)
            if np.isfinite(ll1) and ll1 >= ll - 1e-10:
                break
            h /= 2
            if h < 1e-8:
                break
        b = b + h * step; d = ll1 - ll; ll = ll1
        if np.max(np.abs(h * step)) < 1e-8 or abs(d) < 1e-10:
            break
    return b


def mnl(XA, XB, yA, yB, it=60):
    pA = XA.shape[1]; b = np.zeros(2 * pA); b[0] = b[pA] = -6.0

    def ll_(b):
        uA = XA @ b[:pA]; uB = XB @ b[pA:]; m = np.maximum(0, np.maximum(uA, uB))
        return np.sum(yA * uA + yB * uB - m - np.log(np.exp(-m) + np.exp(uA - m) + np.exp(uB - m)))
    ll = ll_(b)
    for _ in range(it):
        uA = XA @ b[:pA]; uB = XB @ b[pA:]; m = np.maximum(0, np.maximum(uA, uB)); den = np.exp(-m) + np.exp(uA - m) + np.exp(uB - m)
        qA = np.exp(uA - m) / den; qB = np.exp(uB - m) / den
        g = np.concatenate([XA.T @ (yA - qA), XB.T @ (yB - qB)])
        HAA = (XA * (qA * (1 - qA))[:, None]).T @ XA; HBB = (XB * (qB * (1 - qB))[:, None]).T @ XB; HAB = -(XA * (qA * qB)[:, None]).T @ XB
        H = np.block([[HAA, HAB], [HAB.T, HBB]]); step = np.linalg.lstsq(H, g, rcond=None)[0]; h = 1.0
        while True:
            ll1 = ll_(b + h * step)
            if np.isfinite(ll1) and ll1 >= ll - 1e-10:
                break
            h /= 2
            if h < 1e-8:
                break
        b = b + h * step; d = ll1 - ll; ll = ll1
        if np.max(np.abs(h * step)) < 1e-8 or abs(d) < 1e-10:
            break
    return b


S1_TERMS = ["dM", "dM2", "dR", "dR2", "dMR"]


def fit_stage1(world, s1):
    """conditional logit over all candidates; surface by type (bilateral / coalition) + log distance + contiguity."""
    blocks, ch, starts = [], [], [0]
    for (y, i, j, coal) in s1:
        w = world[y]; cand = np.array([k for k in range(w["n"]) if k != i])
        dM = w["M"][i] - w["M"][cand]; dR = w["R"][i] - w["R"][cand]
        blocks.append(np.column_stack([dM, dR, np.full(len(cand), coal), w["L"][i, cand], w["C"][i, cand]]))
        ch.append(starts[-1] + int(np.where(cand == j)[0][0])); starts.append(starts[-1] + len(cand))
    Z = np.vstack(blocks)
    sM, sR = Z[:, 0].std(), Z[:, 1].std()        # gaps in SD units of the candidate rows (contrasts at +-1 SD)
    dM, dR, co = Z[:, 0] / sM, Z[:, 1] / sR, Z[:, 2]
    surf = np.column_stack([dM, dM ** 2, dR, dR ** 2, dM * dR])
    X = np.column_stack([surf * (1 - co)[:, None], surf * co[:, None], Z[:, 3], Z[:, 4]])
    if co.sum() == 0:                              # no coalition wars: the contrast is not defined
        return dict(M=np.nan, R=np.nan, MR=np.nan)
    b = clogit(X, np.array(ch), np.array(starts))
    bb, bc = b[:5], b[5:10]
    u = lambda bt, w5: float(np.dot(bt, w5))
    wM = np.array([-1, 1, 0, 0, 0]); wR = np.array([0, 0, -1, 1, 0]); wD = np.array([-1, 1, 1, 1, -1])
    return dict(M=u(bc, wM) - u(bb, wM), R=u(bc, wR) - u(bb, wR), MR=u(bc, wD) - u(bb, wD))


def fit_stage2(rows):
    """columns: war, round, tA, tB, shareA, lognA, lognB, lA, lB, yA, yB."""
    tA, tB, shA, nA, nB, lA, lB, yA, yB = (rows[:, c] for c in range(2, 11))
    one = np.ones(len(tA))
    XA = np.column_stack([one, tA, tB, shA, nA, nB, lA]); XB = np.column_stack([one, tB, tA, 1 - shA, nA, nB, lB])
    b = mnl(XA, XB, yA, yB)
    return dict(A_own=b[1], A_opp=b[2], A_share=b[3], B_own=b[8], B_opp=b[9], B_share=b[10])


def calibrate_a0(world, entry, par, kappa0, seed, lo=-12.0, hi=-2.0, n_wars=150, steps=8):
    """base joining rate a0 so mean joiners per war matches the data (a non-fingerprint moment), by bisection on a pilot."""
    for _ in range(steps):
        mid = (lo + hi) / 2
        _, _, d = simulate(world, entry, par, mid, kappa0, seed, n_wars=n_wars, keep_rows=False)
        if d["joiners"] / d["wars"] > SHELL["JOINERS_PER_WAR"]:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def run_replicate(world, entry, par, a0, kappa0, seed):
    t0 = time.time()
    s1, rows, d = simulate(world, entry, par, a0, kappa0, seed)
    f1 = fit_stage1(world, s1); f2 = fit_stage2(rows)
    out = dict(entry=entry, par=par, seed=seed, a0=a0, kappa0=kappa0,
               F1=f1["M"], F2=f1["R"], F3=f1["MR"], F4=f2["B_own"], F5=f2["B_opp"], F6=f2["A_own"], F7=f2["B_share"], F8=f2["A_share"],
               F9=d["coal"] / d["wars"], A_opp=f2["A_opp"],
               deterrence=1 - d["wars"] / d["opps"], joiners_per_war=d["joiners"] / d["wars"],
               pivotal_share=d["pivotal"] / max(d["joiners"], 1), join_B_share=d["joinB"] / max(d["joiners"], 1),
               secs=time.time() - t0)
    return out
