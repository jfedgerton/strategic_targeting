"""sim/abstract/fearon_world.py -- abstract 30-state Fearon bargaining world with coalitions and joiners (PI approved Dec 28 2026).

Borrowed from the hierarchy misalignment ABM (PSRM-2025-0188, R/abm/01_abm_model.R): strength and relational power drawn jointly
with a swept correlation; Fearon take-it-or-leave-it bargaining with private war costs (optimal demand d*, endogenous war chance);
a Latin hypercube sweep; results read straight from the simulated choices (no estimator). Not carried over: ranks, entropy, power
transfers, and the PSRM code's peace-baseline bugs (no peace baseline is built here).

Added for this paper: a tie network (from sociability and distance), a coalition mode, and third-party joiners (bt.py jp_th, the
THEORY entry's kernel).

World (per parameter draw, seed 123 + draw)
  30 states in the unit square. mu_i ~ N(0, 1.5^2); sociability z_i = RHO * std(mu_i) + sqrt(1 - RHO^2) e_i  (RHO swept 0..0.9).
  Each round: M_it = mu_i + AR(1) noise (0.9, SD 0.2); ties w_ijt = logistic(-1.5 + z_i + z_j - 4 dist_ij + u), u ~ N(0, 0.5^2).
  cap = exp(M). Embeddedness R = log mean tie; Rstd = R standardised within the round.
  Effective strength eff = cap * exp(SUB * LAM * Rstd): SUB = 1 means relational power helps win (switch, as PSRM's substitution rate).

Choice (every state, every round; ROUNDS rounds)
  Expected partner strength for i against j:   EA_ij = sum_k eff_k w_ki (1 - w_kj)   (k != i, j)
  Expected defender strength drawn by j's ties: EB_ij = sum_k eff_k w_kj (1 - w_ki)  (k != i, j; public, both modes)
  Win chance (Tullock, decisiveness GD):        solo P = T(eff_i, eff_j + EB);  coalition P = T(eff_i + EA, eff_j + EB)
  Prize pi = S * cap_j. Costs (opponent's power to hurt): initiator cA = C * (cap_j + EB); target cB = C * (cap_i [+ EA in coalition]).
  Target's private cost cB + U(-u, u), u = cB (as PSRM). Optimal demand d* = clip((2 P pi - cA + cB + u) / 2, 0, pi);
  war chance pW = clip((d* - P pi - cB + u) / (2u), 0, 1); EU = pW (P pi - cA) + (1 - pW) d*.
  Coalition spoils and costs split by capability share: EU_coal = cap_i / (cap_i + EA) * EU(P_coal).
  Coalition formation cost: EU_coal -= FC * C * cap_i (FC calibrated, see CAL).
  i takes the best (target, mode) if its EU > 0, else stays out. War iff the target's realised cost is below d* - P pi.
Joining (each war, one round, after onset)
  Coalition partners co-originate with probability w_ki (1 - w_kj). Other states join A, B or stay out with bt.jp_th
  (spoils share x Tullock chance - CL (1 - chance) + ties; embeddedness weight LAM * SUB), intercept A0.

Spoils dilution (--kappa, Dec 28): joiner spoils share (cap_k / (cap_side + cap_k)) ** KAPPA; main 0.5; 1 = proportional (bt.jp_th), 0 = fixed.
Calibration (Dec 28): FC and A0 by alternating bisection at CENTRAL (SUB 0 and 1 pooled, 10 worlds, seed 123 + 1e6), per KAPPA.
Sweep: Latin hypercube over RHO U(0, 0.9), GD U(1, 3), S U(1/30, 1) with C fixed at 0.1 (only S/C matters); each draw with SUB 0 and 1.
Coalition mechanisms (--mech, Dec 28; one at a time, each recalibrated): base = formation cost FC C eff_i (scales with i's
strength); a = leading takes capacity, cost FC C mean(eff) exp(-(Mz_i + Rstd_i)/2); b = partners share war costs (i pays share sh
of cA) and i keeps the whole prize, base formation cost; c = fixed prize S mean(cap), base formation cost; ac = a and c together; d = alliance obligation (partners via ties,
no spoils sharing, i keeps the prize and its own cost, capacity coordination cost as in a).
Information (--info 1, Dec 28): targets see share q_j = logistic(Rstd_j + 1) of an attacking coalition's partners; the leader's
demand assumes full visibility, so the target's refusal rule uses its own lower win chance. Choices are unchanged; only which
disputes become wars changes (a pure selection experiment with common random numbers).
Member-level stage-1 gaps (Dec 28, PI: match the main frame): m1_ = lead1n, every onset member of the attacking side (the
initiator and its co-originating partners) is a decision with its own gap to the target, weight 1/n; ms_ = leadseq, plus later
attacker-side entrants weighted 1/(E + m). Solo wars: one member, weight 1. Sums are pooled across runs and divided by the weight sum.
Audit fixes (Dec 28, v2): demand clipped to [P pi, P pi + 2 cB] (was [0, pi]); every strength term in eff units (prize stays raw
capability) and no second relational boost in joining; joiners' tie alignment reported against the share of potential joiners more
tied to that side; joining has its own random stream (war-side output identical across KAPPA); FC and A0 calibrated once each;
outputs carry sums so runs pool without a sample filter, and each war's excess over its initiator's own choice set.
Outputs read from the choices, per draw and SUB: wars by mode; mean target gaps dM = (M_i - M_j)/sd(M), dR = (R_i - R_j)/sd(R)
(sd within the round); share weaker / less embedded / in the diagonal corner (target stronger and less embedded); the same for the
choice set (every j, availability benchmark); joiner side choices. War rows of the first 100 draws are kept for the estimator check.
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bargain_tournament"))
import bt  # noqa: E402  (tul, jp_th)

C_FIX = 0.10
THETA_P = 1.0   # prize scaling: pi = S cap_j^THETA_P mean(cap)^(1 - THETA_P); 1 = base, 0 = fixed prize (mech c)
FC_FIXED = None
INFO = 0         # 1: targets see only part of an attacking coalition's partners, q_j = logistic(Rstd_j + 1) (my pick); the leader
                 # demands as if the target saw all of it, so a poorly linked target overrates its chances and refuses more often  # if set, FC is held at this value (not calibrated); only A0 is calibrated
MECH = "base"   # coalition mechanism (PI Dec 28: try each separately): base | a | b | c; see the module docstring
FIX = dict(N=30, ROUNDS=20, LAM=0.5, CL=0.1, V0=4.0, KAPPA=0.5)
# calibrated nuisance settings (calibrate() below; at the sweep's central setting, own seed): coalition formation cost FC
# (in units of the initiator's own war cost C * cap_i) -> coalition share of wars 0.11; joining intercept A0 -> joiners per war 0.56
CAL = dict(FC=None, A0=None)
TARGETS = dict(coal_share=61 / 539, joiners_per_war=(121 + 184) / 544)   # main frame, Dec 27 logs (as bt.TARGETS)
CENTRAL = dict(RHO=0.45, GD=2.0, S=0.275, C=C_FIX)
SWEEP = dict(RHO=(0.0, 0.9), GD=(1.0, 3.0), S=(1 / 30, 1.0))   # C fixed at 0.1: only S/C is identified (audit C1), ratio span 0.33-10


def jp_dil(par, a0, tS, tO, lS, lO, capS, capO, rzS, rzO, csk, V0, kappa):
    """bt.jp_th with spoils share (csk / (capS + csk)) ** kappa: kappa = 1 is proportional (bt.jp_th), 0 a fixed prize per joiner.
    """
    BT, BO, GA, g, cl, lam = bt.SHELL["BT"], bt.SHELL["BO"], bt.SHELL["GAMMA"], par["GD"], par["CL"], par["LAM"]
    eS, eO = capS * np.exp(lam * rzS), capO * np.exp(lam * rzO)
    PS = bt.tul(eS + csk, eO, g); PO = bt.tul(eO + csk, eS, g)
    vS = V0 * ((csk / (capS + csk)) ** kappa * PS - cl * (1 - PS)); vO = V0 * ((csk / (capO + csk)) ** kappa * PO - cl * (1 - PO))
    wS = BT * tS - BO * tO - GA * lS; wO = BT * tO - BO * tS - GA * lO
    uS, uO = a0 + wS + vS, a0 + wO + vO
    m = np.maximum(0.0, np.maximum(uS, uO)); xS, xO, x0 = np.exp(uS - m), np.exp(uO - m), np.exp(-m)
    return xS / (x0 + xS + xO), xO / (x0 + xS + xO)


def lhs(n, rng):
    out = {}
    for k, (lo, hi) in SWEEP.items():
        u = (rng.permutation(n) + rng.random(n)) / n
        out[k] = lo + (hi - lo) * u
    out["C"] = C_FIX
    return pd.DataFrame(out)


def eu_fearon(P, pi, cA, cB):
    u = cB
    # interior optimum, clipped to the range where the war chance moves (audit A1, Dec 28: the earlier [0, pi] clip let d* fall
    # below P pi, which the target accepts for sure, so EU was understated whenever cA > 2 cB)
    d = np.minimum(np.clip((2 * P * pi - cA + cB + u) / 2, P * pi + cB - u, P * pi + cB + u), pi)
    pW = np.clip((d - P * pi - cB + u) / (2 * u), 0, 1)
    return pW * (P * pi - cA) + (1 - pW) * d, d, pW


def run_draw(par, sub, seed, keep_rows=False, kappa=None, fc=None, a0=None):
    kappa = FIX["KAPPA"] if kappa is None else kappa; fc = CAL["FC"] if fc is None else fc; a0 = CAL["A0"] if a0 is None else a0
    assert fc is not None and a0 is not None, "run calibrate() first"
    rng = np.random.default_rng(seed); rng_j = np.random.default_rng(seed + 10 ** 7); n = FIX["N"]; gd = par["GD"]; lam = FIX["LAM"] * sub
    pos = rng.uniform(size=(n, 2)); D = np.sqrt(((pos[:, None] - pos[None]) ** 2).sum(-1)); L = np.log(1000 * D + 1.0)
    mu = rng.normal(0, 1.5, n); zs = (mu - mu.mean()) / mu.std()
    z = par["RHO"] * zs + np.sqrt(1 - par["RHO"] ** 2) * rng.standard_normal(n)
    M = mu.copy(); off = ~np.eye(n, dtype=bool)
    wars, joins, cset = [], [], []
    for t in range(FIX["ROUNDS"]):
        M = mu + 0.9 * (M - mu) + rng.normal(0, 0.2, n)
        eta = -1.5 + z[:, None] + z[None, :] - 4 * D + rng.normal(0, 0.5, (n, n)); eta = (eta + eta.T) / 2
        W = 1 / (1 + np.exp(-eta)); np.fill_diagonal(W, 0.0)
        R = np.log(W.sum(1) / (n - 1)); Rstd = (R - R.mean()) / R.std()
        cap = np.exp(M); eff = cap * np.exp(lam * Rstd)
        Cm = (W * eff[:, None]).T @ (1 - W)                       # Cm[i, j] = sum_k eff_k w_ki (1 - w_kj)
        EA = Cm - W * eff[None, :]; EB = Cm.T - W * eff[:, None]   # drop k = j (EA) and k = i (EB)
        EA = np.maximum(EA, 0); EB = np.maximum(EB, 0)
        capi, capj = cap[:, None], cap[None, :]; effi, effj = eff[:, None], eff[None, :]
        if MECH in ("c", "ac"):   # (c) fixed prize: the issue is worth the same whoever holds it (mean capability of the round)
            pi = np.full((n, n), par["S"] * cap.mean())
        else:
            pi = par["S"] * np.broadcast_to(capj ** THETA_P * cap.mean() ** (1 - THETA_P), (n, n))
        cA = par["C"] * (effj + EB)   # prize in raw capability; strength terms in eff
        Ps = bt.tul(effi, effj + EB, gd); Pc = bt.tul(effi + EA, effj + EB, gd)
        EUs, ds, pWs = eu_fearon(Ps, pi, cA, par["C"] * effi)
        sh = effi / (effi + EA)
        if MECH == "d":   # (d) alliance obligation: partners come through ties, not for spoils; i keeps the whole prize, bears its
            # own war cost, and pays a coordination cost that falls with its strength and ties (as in a)
            EUc0, dc, pWc = eu_fearon(Pc, pi, cA, par["C"] * (effi + EA))
            Mz = (M - M.mean()) / M.std()
            EUc = EUc0 - fc * par["C"] * eff.mean() * np.exp(-(Mz + Rstd) / 2)[:, None]
        elif MECH == "b":   # (b) partners share the war cost; i keeps the whole prize
            EUc0, dc, pWc = eu_fearon(Pc, pi, cA * sh, par["C"] * (effi + EA))
            EUc = EUc0 - fc * par["C"] * effi
        else:
            EUc0, dc, pWc = eu_fearon(Pc, pi, cA, par["C"] * (effi + EA))   # i's spoils and costs: share sh of the coalition's
            EUc = sh * EUc0
            if MECH in ("a", "ac"):   # (a) leading takes capacity: coordination is cheaper for strong and well-tied initiators
                Mz = (M - M.mean()) / M.std()
                EUc = EUc - fc * par["C"] * eff.mean() * np.exp(-(Mz + Rstd) / 2)[:, None]
            else:
                EUc = EUc - fc * par["C"] * effi          # base: formation cost scales with i's own strength
        EUs[~off] = -np.inf; EUc[~off] = -np.inf
        sdM, sdR = M.std(), R.std()
        dM = (M[:, None] - M[None, :]) / sdM; dR = (R[:, None] - R[None, :]) / sdR
        for i in range(n):
            js, jc = int(np.argmax(EUs[i])), int(np.argmax(EUc[i]))
            coal = EUc[i, jc] > EUs[i, js]
            j = jc if coal else js; best = EUc[i, j] if coal else EUs[i, j]
            if not best > 0:
                continue
            P_ = Pc[i, j] if coal else Ps[i, j]; d_ = dc[i, j] if coal else ds[i, j]
            cB = par["C"] * (eff[i] + (EA[i, j] if coal else 0.0)); cBt = cB + rng.uniform(-cB, cB)
            # the choice set: every target i could have picked in the mode it chose (availability benchmark)
            m = off[i]
            setv = (dM[i, m].mean(), dR[i, m].mean(), (dM[i, m] > 0).mean(), (dR[i, m] > 0).mean(), ((dM[i, m] < 0) & (dR[i, m] > 0)).mean())
            cset.append((coal,) + setv)
            P_T = P_
            if INFO and coal:   # target's perceived win chance uses only the share of partners it can see
                qv = 1 / (1 + np.exp(-(Rstd[j] + 1)))
                P_T = float(bt.tul(eff[i] + qv * EA[i, j], eff[j] + EB[i, j], gd))
            if not cBt < d_ - P_T * pi[i, j]:
                continue                                           # target concedes: no war
            # co-originators (coalition only), then joiners
            k_all = np.setdiff1d(np.arange(n), [i, j])
            A, B = [i], [j]
            if coal:
                qk = W[k_all, i] * (1 - W[k_all, j]); co = k_all[rng.random(len(k_all)) < qk]; A += list(co)
            def mem(ks):   # each member's own gap to the target and its own choice-set means
                out = []
                for kk in ks:
                    mk = off[kk]
                    out.append((dM[kk, j], dR[kk, j], dM[kk, mk].mean(), dR[kk, mk].mean(), (dM[kk, mk] > 0).mean(), (dR[kk, mk] > 0).mean(),
                                ((dM[kk, mk] < 0) & (dR[kk, mk] > 0)).mean()))
                return np.array(out)
            onset = list(A); MO = mem(onset); n_on = len(onset)
            k = np.setdiff1d(k_all, A)
            tA = W[np.ix_(k, A)].mean(1); tB = W[np.ix_(k, B)].mean(1); lA = L[np.ix_(k, A)].min(1); lB = L[np.ix_(k, B)].min(1)
            capA, capB = eff[A].sum(), eff[B].sum()
            jpar = dict(GD=gd, CL=FIX["CL"], LAM=0.0)      # sides already in eff: no second relational boost (audit A2)
            pa, pb = jp_dil(jpar, a0, tA, tB, lA, lB, capA, capB, 0.0, 0.0, eff[k], FIX["V0"], kappa)
            uu = rng_j.random(len(k)); ya = uu < pa; yb = (~ya) & (uu < pa + pb)
            # tie benchmark (audit A3): share of this war's potential joiners more tied to each side
            baseA, baseB = (tA > tB).mean(), (tB > tA).mean()
            for kk, a_, b_, ta, tb in zip(k, ya, yb, tA, tB):
                if a_ or b_:
                    s_strong = (capA > capB) if a_ else (capB > capA); s_tied = (ta > tb) if a_ else (tb > ta)
                    joins.append((int(a_), int(s_strong), int(s_tied), baseA if a_ else baseB, float(capA > capB) if a_ else float(capB > capA)))
            # lead1n: onset members 1/n each; leadseq: plus later attacker-side entrants, 1/(E + m) with E = n_on and m entering together
            late = list(k[ya]); ML = mem(late) if late else np.zeros((0, 7))
            wl = np.full(n_on, 1 / n_on); ws = np.concatenate([wl, np.full(len(late), 1 / (n_on + len(late))) if late else np.zeros(0)])
            MS = np.vstack([MO, ML]) if late else MO
            def agg(Mx, wx, pre):
                g_dM, g_dR = Mx[:, 0], Mx[:, 1]
                return {f"{pre}w": wx.sum(), f"{pre}dM": (wx * g_dM).sum(), f"{pre}dR": (wx * g_dR).sum(),
                        f"{pre}weaker": (wx * (g_dM > 0)).sum(), f"{pre}lessemb": (wx * (g_dR > 0)).sum(), f"{pre}diag": (wx * ((g_dM < 0) & (g_dR > 0))).sum(),
                        f"{pre}set_dM": (wx * Mx[:, 2]).sum(), f"{pre}set_dR": (wx * Mx[:, 3]).sum(), f"{pre}set_weaker": (wx * Mx[:, 4]).sum(),
                        f"{pre}set_lessemb": (wx * Mx[:, 5]).sum(), f"{pre}set_diag": (wx * Mx[:, 6]).sum()}
            memrow = {**agg(MO, wl, "m1_"), **agg(MS, ws, "ms_"), "n_onset": n_on, "n_late": len(late)}
            wars.append(dict(**memrow, t=t, i=i, j=j, coal=int(coal), dM=dM[i, j], dR=dR[i, j], P=P_, pW=pWc[i, j] if coal else pWs[i, j],
                             n_co=len(A) - 1, n_A=int(ya.sum()), n_B=int(yb.sum()),
                             set_dM=setv[0], set_dR=setv[1], set_weaker=setv[2], set_lessemb=setv[3], set_diag=setv[4]))
    return pd.DataFrame(wars), pd.DataFrame(joins, columns=["A", "strong", "tied", "tied_base", "strong_base"]), \
        pd.DataFrame(cset, columns=["coal", "dM", "dR", "weaker", "lessemb", "diag"])


def summarise(wv, jv, cs):
    """Per run: counts and sums (so runs can be pooled without a sample filter), plus run-level means for convenience.
    Excess = realised target value minus the mean over the initiator's own choice set (every j != i) for that war."""
    out = dict(n_wars=len(wv), n_opps=len(cs), n_solo=0, n_coal=0)
    if len(wv) == 0:
        return out
    out["coal_share"] = wv.coal.mean(); out["joiners_per_war"] = (wv.n_A + wv.n_B).mean(); out["coorig_per_war"] = wv.n_co.mean()
    wv = wv.assign(weaker=(wv.dM > 0).astype(float), lessemb=(wv.dR > 0).astype(float), diag=((wv.dM < 0) & (wv.dR > 0)).astype(float))
    for lab, g in (("solo", wv[wv.coal == 0]), ("coal", wv[wv.coal == 1])):
        out[f"n_{lab}"] = len(g)
        for v in ("dM", "dR", "weaker", "lessemb", "diag"):
            out[f"{lab}_sum_{v}"] = g[v].sum(); out[f"{lab}_sum_set_{v}"] = g["set_" + v].sum()
            out[f"{lab}_{v}"] = g[v].mean() if len(g) else np.nan
            out[f"{lab}_xs_{v}"] = (g[v] - g["set_" + v]).mean() if len(g) else np.nan
    for lab, g in (("solo", wv[wv.coal == 0]), ("coal", wv[wv.coal == 1])):
        for pre in ("m1_", "ms_"):
            for v in ("w", "dM", "dR", "weaker", "lessemb", "diag", "set_dM", "set_dR", "set_weaker", "set_lessemb", "set_diag"):
                out[f"{lab}_{pre}sum_{v}"] = g[pre + v].sum()
    out["coal_n_onset_mean"] = wv[wv.coal == 1].n_onset.mean() if (wv.coal == 1).any() else np.nan
    if len(jv):
        for lab, g in (("A", jv[jv.A == 1]), ("B", jv[jv.A == 0])):
            out[f"n_join{lab}"] = len(g)
            for v in ("strong", "tied", "tied_base", "strong_base"):
                out[f"join{lab}_sum_{v}"] = g[v].sum()
    return out


def calibrate(seed, n_worlds=10, steps=14):
    """FC -> coalition share, then A0 -> joiners per war, by bisection at CENTRAL (SUB 0 and 1 pooled, own seed).
    FC is set first and once: wars do not depend on A0 or KAPPA (joining has its own random stream)."""
    def stats(fc, a0):
        w = pd.concat([run_draw(pd.Series(CENTRAL), sub, seed + 10 ** 6 + r, fc=fc, a0=a0)[0] for r in range(n_worlds) for sub in (0, 1)])
        return w.coal.mean(), (w.n_A + w.n_B).mean()
    if FC_FIXED is not None:
        fc = FC_FIXED
    lo, hi = 0.0, 50.0
    while FC_FIXED is None and stats(hi, 0.0)[0] > TARGETS["coal_share"] and hi < 1e5:   # widen the bracket if coalitions are still too common
        lo, hi = hi, hi * 4
    if FC_FIXED is None:
        assert stats(lo, 0.0)[0] > TARGETS["coal_share"] > stats(hi, 0.0)[0], f"FC bracket fails (hi {hi})"
        for _ in range(steps):
            fc = (lo + hi) / 2; lo, hi = (fc, hi) if stats(fc, 0.0)[0] > TARGETS["coal_share"] else (lo, fc)
        fc = (lo + hi) / 2
    lo, hi = -8.0, 4.0
    assert stats(fc, lo)[1] < TARGETS["joiners_per_war"] < stats(fc, hi)[1], "A0 bracket fails"
    for _ in range(steps):
        a0 = (lo + hi) / 2; lo, hi = (a0, hi) if stats(fc, a0)[1] < TARGETS["joiners_per_war"] else (lo, a0)
    a0 = (lo + hi) / 2
    cs, jw = stats(fc, a0)
    print(f"calibrated FC={fc:.4f} A0={a0:.4f}: coal share {cs:.3f} (target {TARGETS['coal_share']:.3f}), joiners/war {jw:.3f} "
          f"(target {TARGETS['joiners_per_war']:.3f})", flush=True)
    assert (FC_FIXED is not None or abs(cs - TARGETS["coal_share"]) < 0.03) and abs(jw - TARGETS["joiners_per_war"]) < 0.1, "calibration missed its targets"
    return fc, a0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--draws", type=int, default=2000); ap.add_argument("--seed", type=int, default=123)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"))
    ap.add_argument("--mech", default="base", choices=["base", "a", "b", "c", "ac", "d"])
    ap.add_argument("--theta", type=float, default=1.0, help="prize scaling with target strength (1 base, 0 fixed)")
    ap.add_argument("--fc", type=float, default=None, help="hold the formation cost at this value (no FC calibration)")
    ap.add_argument("--info", type=int, default=0, help="1: targets underestimate coalitions by their embeddedness")
    ap.add_argument("--kappa", type=float, default=FIX["KAPPA"], help="spoils dilution: 1 proportional (bt.jp_th), 0 fixed prize per joiner")
    ap.add_argument("--keep", type=int, default=100, help="draws whose war rows are kept for the estimator check")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    FIX["KAPPA"] = a.kappa; MECH = a.mech; THETA_P = a.theta; FC_FIXED = a.fc; INFO = a.info
    CAL["FC"], CAL["A0"] = calibrate(a.seed)            # recalibrated for each KAPPA (joiner payoffs change with it)
    rng = np.random.default_rng(a.seed); grid = lhs(a.draws, rng); grid.insert(0, "draw", np.arange(a.draws))
    grid.to_csv(f"{a.out}/fearon_grid.csv", index=False)
    rows, keep, t0, fails = [], [], time.time(), 0
    for _, g in grid.iterrows():
        for sub in (0, 1):
            try:
                wv, jv, cs = run_draw(g, sub, a.seed + int(g.draw))
                s = summarise(wv, jv, cs); s.update(draw=int(g.draw), SUB=sub, KAPPA=a.kappa, MECH=a.mech, THETA_P=a.theta, INFO=a.info, FC=CAL["FC"], A0=CAL["A0"], status="ok")
                if g.draw < a.keep and len(wv):
                    keep.append(wv.assign(draw=int(g.draw), SUB=sub))
            except Exception as e:  # record failures, keep going
                s = dict(draw=int(g.draw), SUB=sub, status=f"fail: {type(e).__name__}: {e}"); fails += 1
            rows.append(s)
        if g.draw % 200 == 0:
            print(f"draw {int(g.draw)} ({time.time() - t0:.0f}s, fails {fails})", flush=True)
    res = grid.merge(pd.DataFrame(rows), on="draw")
    tag = f"_v2_k{a.kappa:g}" if a.mech == "base" else f"_v2_mech{a.mech}"
    if a.theta != 1.0 or a.fc is not None:
        tag += f"_th{a.theta:g}" + ("" if a.fc is None else f"_fc{a.fc:g}")
    if a.info:
        tag += "_info"
    res.to_csv(f"{a.out}/fearon_sweep{tag}.csv", index=False)
    if keep:
        pd.concat(keep).to_csv(f"{a.out}/fearon_wars_kept{tag}.csv", index=False)
    ok = res[res.status == "ok"]
    print(f"done: {len(res)} runs, {fails} failures, {(ok.n_wars > 0).mean():.3f} with wars; {time.time() - t0:.0f}s")
    assert fails == 0, "some runs failed: see status column"
