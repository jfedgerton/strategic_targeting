"""Failed-bargain ABM tournament (PI-approved plan, revised Dec 27 2026 after two independent reviews).

Each replicate simulates wars on the real state system (sim/threshold_tournament/world), refits simplified versions of the paper's
two estimators, and returns the quantities frozen in sim/bargain_tournament/fingerprints.json (Dec 27 hypotheses).

Shell (shared by every entry; extends sim/threshold_tournament/tt.py, whose world loader, joining kernel and Newton fits it reuses)
  opportunity   a state-year y and an initiator i (weight cs^0.5, as tt.py; a stated, uncalibrated shell setting)
  targeting     U_ij = V0 * P_ij * s_i * prize_ij - DIST * logD_ij + PHI * z_j + Gumbel           (tt.py)
                P_ij = (cs_i + EA_ij) / (cs_i + EA_ij + cs_j + EB_ij), EA/EB = capability expected to join each side
                attack the best j if U* > KAPPA0 + Gumbel (outside option)
  bargaining    B0: every attack is a war. B1 / B2: the target sees a noisy win probability and concedes unless
                p_hat < p - MARGIN (the initiator's demand leaves MARGIN of slack). B1 noise is on the capability odds
                (logit p_hat = logit p + SIG_C e), B2 noise is on the expected attacker-side joiners (EA_hat = EA exp(SIG_J e)).
                A conceded demand is no war and is never recorded, as in the data.
  joining       month 0: third parties may co-originate (join A) with intercept A0_O; months 1..ROUNDS-1: join A or B with A0.
                u_ks = a0 + BT tie(k,s) - BO tie(k,other) - GAMMA logD(k,s) + g_s(k)   (tt.py; g_s = mechanism term)
  coding        coalition war = at least one co-originator in month 0 (window-1 coding of the main frame)
  estimation    stage 1: conditional logit over all candidates, surfaces (dM, dM2, dR, dR2, dMR) by mode + logD + contiguity
                stage 2: MNL (out / A / B) on months 1+, own tie, opposing tie, side share, log side sizes, log distance and the
                         joiner - opponent gap surface (A: vs side B; B: vs side A), as the paper's sA_/sB_ terms
  gaps          dM = (M_i - M_j) / S_M with the paper's pooled S_M; dR = (R_i - R_j) / sR[year], sR = the paper's year scale
                (R/lib/s2.R s2_gap_scale) computed on the world's R. Fixed across replicates (methods review point 4).

Entries (one central setting each, fixed before any run; settings grids only for the threshold sweeps):
  NULL     targets by distance only (V0 = 0), T0 joining                      negative control
  POS      targets from the reference fit's own surfaces, mode drawn at the observed coalition share, T0  positive control
  B0_T3    no bargaining, mixed joining (ALPHA 0.5)
  B1_T3    private information on capability
  B2_T3    private information on joining
  NOANT    initiators ignore future joiners (EA = EB = 0 in targeting), T3
  PARIAH   B0 + hidden target trait z = -RHO R_std + sqrt(1 - RHO^2) e with PHI = 1, T3
  B0_T0    ties-only joining
  B0_T2    balancing joining
Calibrated nuisance intercepts (bisection, own seed, asserted to bracket): A0 -> joiners per war (A + B), A0_O -> coalition share,
KAPPA0 -> wars per opportunity.
"""
import argparse, json, os, sys, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "threshold_tournament"))
import tt  # noqa: E402  (load_world, g_term, clogit, mnl)

# ---- fixed settings (never tuned to the fingerprints) ------------------------------------------------------------------------
S_M = 3.2682                      # the paper's pooled material gap scale (staying-out log, Dec 27)
SHELL = dict(N_WARS=539, ROUNDS=12, V0=4.0, DIST=0.5, BT=2.0, BO=2.0, GAMMA=1.0, RHO=0.6, MARGIN=0.10, SIG_C=1.0, SIG_J=1.0)
TARGETS = dict(joiners_per_war=(121 + 184) / 544, coal_share=61 / 539, war_rate=539 / (539 + 14821), coorig_per_war=71 / 544)   # main frame, Dec 27 logs
ENTRIES = {
    "NULL":   dict(bargain="B0", join="T0", V0=0.0),
    "POS":    dict(bargain="B0", join="T0", pos=True),
    "B0_T3":  dict(bargain="B0", join="T3", ALPHA=0.5, OMEGA=2.0),
    "B1_T3":  dict(bargain="B1", join="T3", ALPHA=0.5, OMEGA=2.0),
    "B2_T3":  dict(bargain="B2", join="T3", ALPHA=0.5, OMEGA=2.0),
    "NOANT":  dict(bargain="B0", join="T3", ALPHA=0.5, OMEGA=2.0, noant=True),
    "PARIAH": dict(bargain="B0", join="T3", ALPHA=0.5, OMEGA=2.0, PHI=1.0),
    "B0_T0":  dict(bargain="B0", join="T0"),
    "B0_T2":  dict(bargain="B0", join="T2", OMEGA=2.0),
    # PI Dec 28: networks make support largely PUBLIC; bargaining fails on PRIVATE activation of ties. The initiator chooses target AND
    # mode (alone / with partners recruited from its own ties); partners and defenders are those whose public threshold utility for a side
    # exceeds THETA; each activates with probability PI_ACT (private). The target knows its own activated defenders but only the expected
    # attacker partners; it fights iff it underrates the attacker by more than MARGIN. A0_O is the coalition-mode intercept (calibrated
    # to the coalition share). Co-originators = the activated partners.
    "NET":    dict(bargain="NET", join="T3", ALPHA=0.5, OMEGA=2.0, THETA=0.0, PI_ACT=0.7, net=True, smooth=False),
    # PI Dec 28: support is continuous: each third party backs a side with probability PI_ACT * logistic((u - THETA) / SCALE); THETA and
    # SCALE set how selective (how readable from ties) support is; reported as a response curve, not a tipping point.
    "NETC":   dict(bargain="NET", join="T3", ALPHA=0.5, OMEGA=2.0, THETA=0.0, SCALE=1.0, PI_ACT=0.7, net=True, smooth=True),
    # PI Dec 28 (theory entry, approved; options 1 + 2): NETC's public ties / private activation / mode choice, plus
    #   GD  Tullock decisiveness: P(a beats b) = a^GD / (a^GD + b^GD), in targeting, beliefs and joining (GD = 1 makes pooling and
    #       bandwagoning payoff-neutral under capability-proportional spoils; see the Dec 28 note)
    #   CL  cost of losing, in units of the prize scale: payoff = share * P * prize - CL * (1 - P)
    #   LAM joiners read a side's win chance from capability scaled by exp(LAM * mean standardized embeddedness of the side)
    # Joining (months 1+) is spoils + ties: u_ks = a0 + BT tie(k,s) - BO tie(k,o) - GAMMA logD(k,s) + V0 [share_ks P_s - CL (1 - P_s)].
    # All three fixed before any run; only the base-rate intercepts are calibrated.
    "THEORY": dict(bargain="NET", join="TH", OMEGA=2.0, THETA=0.0, SCALE=1.0, PI_ACT=0.7, net=True, smooth=True, GD=2.0, CL=0.1, LAM=0.5),
}
TERMS = ["dM", "dM2", "dR", "dR2", "dMR"]


def gap_scale(v):
    n = len(v)
    return np.sqrt(2 * n * np.sum((v - v.mean()) ** 2) / (n * (n - 1)))


def load(folder):
    w = tt.load_world(folder)
    for y in w:
        w[y]["sR"] = gap_scale(w[y]["R"]) if w[y]["n"] > 1 else 1.0
        assert np.isfinite(w[y]["sR"]) and w[y]["sR"] > 0
    return w


def tul(a, b, g):
    """Tullock contest win probability of a against b with decisiveness g."""
    a = np.asarray(a, float) ** g; b = np.asarray(b, float) ** g
    return a / (a + b)


def jp_th(par, a0, tS, tO, lS, lO, capS, capO, rzS, rzO, csk, V0):
    """THEORY joining kernel: spoils share x Tullock win chance (embeddedness-scaled) minus the cost of losing, plus ties."""
    BT, BO, GA, g, cl, lam = par.get("BT", SHELL["BT"]), par.get("BO", SHELL["BO"]), SHELL["GAMMA"], par["GD"], par["CL"], par["LAM"]
    eS, eO = capS * np.exp(lam * rzS), capO * np.exp(lam * rzO)
    PS = tul(eS + csk, eO, g); PO = tul(eO + csk, eS, g)
    vS = V0 * (csk / (capS + csk) * PS - cl * (1 - PS)); vO = V0 * (csk / (capO + csk) * PO - cl * (1 - PO))
    uS = a0 + BT * tS - BO * tO - GA * lS + vS
    uO = a0 + BT * tO - BO * tS - GA * lO + vO
    m = np.maximum(0.0, np.maximum(uS, uO)); xS, xO, x0 = np.exp(uS - m), np.exp(uO - m), np.exp(-m)
    return xS / (x0 + xS + xO), xO / (x0 + xS + xO)


def surf(dm, dr):
    return np.column_stack([dm, dm ** 2, dr, dr ** 2, dm * dr])


def jp(entry, par, a0, tS, tO, lS, lO, capS, capO, csk):
    """probabilities of joining side S and side O (out is the base); same kernel as tt.join_probs."""
    BT, BO, GA = par.get("BT", SHELL["BT"]), par.get("BO", SHELL["BO"]), SHELL["GAMMA"]
    uS = a0 + BT * tS - BO * tO - GA * lS + tt.g_term(entry, par, capS, capO, csk)
    uO = a0 + BT * tO - BO * tS - GA * lO + tt.g_term(entry, par, capO, capS, csk)
    m = np.maximum(0.0, np.maximum(uS, uO)); eS, eO, e0 = np.exp(uS - m), np.exp(uO - m), np.exp(-m)
    return eS / (e0 + eS + eO), eO / (e0 + eS + eO)


# ---- one replicate ---------------------------------------------------------------------------------------------------------------
def simulate(world, name, cal, seed, n_wars=None, keep=True, pos_b=None, max_opps=None):
    E = ENTRIES[name]; par = dict(E); jr = E["join"]; R_ = SHELL["ROUNDS"]
    rng = np.random.default_rng(seed); n_wars = n_wars or SHELL["N_WARS"]
    years = np.array(sorted(world)); yw = np.array([world[y]["n"] for y in years], float); yw /= yw.sum()
    V0 = E.get("V0", SHELL["V0"]); phi = E.get("PHI", 0.0); rho = SHELL["RHO"]; zc = {}
    s1, s2, s0 = [], [], []
    d = dict(opps=0, attacks=0, wars=0, coal=0, joinA=0, joinB=0, coorig=0)
    max_opps = max_opps or 10 ** 9
    while d["wars"] < n_wars and d["opps"] < max_opps:
        y = int(rng.choice(years, p=yw)); w = world[y]; n = w["n"]
        if n < 3:
            continue
        d["opps"] += 1
        cs, T, L = w["cs"], w["T"], w["L"]
        wi = np.sqrt(cs); i = int(rng.choice(n, p=wi / wi.sum()))
        z = np.zeros(n)
        if phi > 0:
            if y not in zc:
                zc[y] = -rho * w["Rstd"] + np.sqrt(1 - rho ** 2) * rng.standard_normal(n)
            z = zc[y]
        # anticipated cascade (months pooled), A = {i}, B = {j}
        tA = np.repeat(T[:, [i]], n, axis=1); lA = np.repeat(L[:, [i]], n, axis=1)
        pA, pB = jp("T0" if jr == "TH" else jr, par, cal["A0"], tA, T, lA, L, cs[i], cs[None, :], cs[:, None])   # EA/EB unused by NET entries
        mask = np.ones((n, n)); mask[i, :] = 0; np.fill_diagonal(mask, 0)
        qA = (1 - (1 - pA) ** R_) * mask; qB = (1 - (1 - pB) ** R_) * mask
        EA, EB = cs @ qA, cs @ qB
        if E.get("net"):
            th, pi_ = par["THETA"], par["PI_ACT"]; BT_, BO_, GA_, OM_ = par.get("BT", SHELL["BT"]), par.get("BO", SHELL["BO"]), SHELL["GAMMA"], par["OMEGA"]
            gd = par.get("GD", 1.0); cl = par.get("CL", 0.0)
            P0 = tul(cs[i], cs, gd)                                            # public baseline odds of i against each j
            uA = BT_ * T[:, [i]] - BO_ * T - GA_ * L[:, [i]] + OM_ * (2 * P0[None, :] - 1)          # k x j: side with i against j
            uB = BT_ * T - BO_ * T[:, [i]] - GA_ * L + OM_ * (2 * (1 - P0[None, :]) - 1)          # k x j: side with j
            mk = np.ones((n, n), bool); mk[i, :] = False; np.fill_diagonal(mk, False)
            if par.get("smooth"):   # continuous support: probability of backing each side (the larger of the two), public
                # base rates as in the other entries: A0_O for partners (co-originators), A0 for defenders; SCALE = selectivity of support
                sc = par.get("SCALE", 1.0); qa = 1 / (1 + np.exp(-(uA + cal["A0_O"] - th) / sc)); qb = 1 / (1 + np.exp(-(uB + cal["A0"] - th) / sc))
                inA = np.where(mk & (uA >= uB), pi_ * qa, 0.0); inB = np.where(mk & (uB > uA), pi_ * qb, 0.0)
            else:
                inA = (mk & (uA > th) & (uA >= uB)) * pi_; inB = (mk & (uB > th) & (uB > uA)) * pi_
            EAc = cs @ inA; EBn = cs @ inB                                       # public expected partner / defender capability
            prize = cs / (cs[i] + cs)
            if gd == 1.0 and cl == 0.0:   # NET / NETC as scored on Dec 28 (unchanged)
                Us = V0 * (cs[i] / (cs[i] + cs + EBn)) * prize - SHELL["DIST"] * L[i] + rng.gumbel(size=n)
                Uc = V0 * ((cs[i] + EAc) / (cs[i] + EAc + cs + EBn)) * (cs[i] / (cs[i] + EAc)) * prize - SHELL["DIST"] * L[i] + rng.gumbel(size=n)
            else:                          # THEORY: Tullock win chance, capability-proportional spoils, cost of losing
                Ps = tul(cs[i], cs + EBn, gd); Pc = tul(cs[i] + EAc, cs + EBn, gd)
                Us = V0 * (Ps * prize - cl * (1 - Ps)) - SHELL["DIST"] * L[i] + rng.gumbel(size=n)
                Uc = V0 * (Pc * (cs[i] / (cs[i] + EAc)) * prize - cl * (1 - Pc)) - SHELL["DIST"] * L[i] + rng.gumbel(size=n)
            Uc[EAc <= 0] = -np.inf; Us[i] = -np.inf; Uc[i] = -np.inf
            coal_mode = Uc.max() > Us.max(); U = Uc if coal_mode else Us
        elif E.get("pos"):
            coal_mode = rng.random() < TARGETS["coal_share"]
            dm = (w["M"][i] - w["M"]) / S_M; dr = (w["R"][i] - w["R"]) / w["sR"]
            b = pos_b["coal"] if coal_mode else pos_b["bil"]
            U = surf(dm, dr) @ b + pos_b["logD"] * L[i] + pos_b["contig"] * w["C"][i] + rng.gumbel(size=n)
        else:
            EAu, EBu = (np.zeros(n), np.zeros(n)) if E.get("noant") else (EA, EB)
            PA = (cs[i] + EAu) / (cs[i] + EAu + cs + EBu); share = cs[i] / (cs[i] + EAu); prize = cs / (cs[i] + cs)
            U = V0 * PA * share * prize - SHELL["DIST"] * L[i] + phi * z + rng.gumbel(size=n)
        U[i] = -np.inf; j = int(np.argmax(U))
        if U[j] <= cal["KAPPA0"] + rng.gumbel():
            continue
        d["attacks"] += 1
        # ---- bargaining: does the target fight? ----
        net_partners = []
        if E["bargain"] == "NET":
            # private activation: each potential partner / defender shows up with its (public) probability; each side knows its own
            # activation and expects the other's. Attacker belief p_A (own partners known, defenders expected); target belief p_T
            # (own defenders known, partners expected). Demand ~ p_A; the target refuses (war) iff p_A - p_T > MARGIN (incompatible beliefs).
            qP = inA[:, j] if coal_mode else np.zeros(n); qD = inB[:, j]
            actP = rng.random(n) < qP; actD = rng.random(n) < qD
            capP, capD, ecapP, ecapD = cs[actP].sum(), cs[actD].sum(), cs @ qP, cs @ qD
            gd = par.get("GD", 1.0)
            p_A = tul(cs[i] + capP, cs[j] + ecapD, gd); p_T = tul(cs[i] + ecapP, cs[j] + capD, gd)
            p_A, p_T = float(np.clip(p_A, 1e-9, 1 - 1e-9)), float(np.clip(p_T, 1e-9, 1 - 1e-9))
            # Dec 28: activation uncertainty alone almost never splits beliefs for solo wars (war rate ceiling ~0.1%), so each side also
            # reads capability with private noise (as B1, SIG_C_NET on the logit scale); the network part is the activation of ties
            sgc = par.get("SIG_C_NET", 0.5)
            p_A = 1 / (1 + np.exp(-(np.log(p_A / (1 - p_A)) + sgc * rng.standard_normal())))
            p_T = 1 / (1 + np.exp(-(np.log(p_T / (1 - p_T)) + sgc * rng.standard_normal())))
            if not (p_A - p_T > cal.get("MARGIN", SHELL["MARGIN"])):
                continue                                  # beliefs compatible: the target concedes, no war, no record
            pact = np.where(actP)[0]
            net_partners = list(pact)
        elif E["bargain"] != "B0":
            p = (cs[i] + EA[j]) / (cs[i] + EA[j] + cs[j] + EB[j])
            if E["bargain"] == "B1":
                lp = np.log(p / (1 - p)) + SHELL["SIG_C"] * rng.standard_normal(); p_hat = 1 / (1 + np.exp(-lp))
            else:
                ea = EA[j] * np.exp(SHELL["SIG_J"] * rng.standard_normal() - SHELL["SIG_J"] ** 2 / 2)   # mean-one noise (audit 4)
                p_hat = (cs[i] + ea) / (cs[i] + ea + cs[j] + EB[j])
            if not (p_hat < p - SHELL["MARGIN"]):
                continue                                  # target concedes: no war, no record
        # ---- war: month 0 co-origination, then monthly joining ----
        A, Bs = [i], [j]; part = np.zeros(n, bool); part[[i, j]] = True; coal = False; war_id = d["wars"]
        for r in range(R_):
            k = np.where(~part)[0]
            if len(k) == 0:
                break
            capA, capB = cs[A].sum(), cs[Bs].sum()
            if r == 1:   # audit 5: gaps are to the onset roster (sides after month 0), as the paper's stage 2
                MA0, MB0, RA0, RB0 = w["M"][A].mean(), w["M"][Bs].mean(), w["R"][A].mean(), w["R"][Bs].mean()
            tAk = T[np.ix_(k, A)].mean(1); tBk = T[np.ix_(k, Bs)].mean(1)
            lAk = L[np.ix_(k, A)].min(1); lBk = L[np.ix_(k, Bs)].min(1)
            if r == 0 and E.get("net"):   # NET: co-originators are the activated partners chosen at the targeting step
                ya = np.isin(k, net_partners); yb = np.zeros(len(k), bool)
                if ya.any():
                    coal = True; d["coorig"] += int(ya.sum())
                if keep:
                    MB, RB = w["M"][Bs].mean(), w["R"][Bs].mean()
                    s0.append(np.column_stack([tAk, tBk, lAk, (w["M"][k] - MB) / S_M, (w["R"][k] - RB) / w["sR"], ya]))
            elif r == 0:   # co-originators: attacker side only, own intercept
                BT_, BO_ = par.get("BT", SHELL["BT"]), par.get("BO", SHELL["BO"])   # audit 11: month 0 is binary (co-originate or not)
                uO = cal["A0_O"] + BT_ * tAk - BO_ * tBk - SHELL["GAMMA"] * lAk + tt.g_term(jr, par, capA, capB, cs[k])
                pa = 1 / (1 + np.exp(-uO)); ya = rng.random(len(k)) < pa; yb = np.zeros(len(k), bool)
                if ya.any():
                    coal = True; d["coorig"] += int(ya.sum())
                if keep:
                    MB, RB = w["M"][Bs].mean(), w["R"][Bs].mean()
                    s0.append(np.column_stack([tAk, tBk, lAk, (w["M"][k] - MB) / S_M, (w["R"][k] - RB) / w["sR"], ya]))
            else:
                if jr == "TH":
                    pa, pb = jp_th(par, cal["A0"], tAk, tBk, lAk, lBk, capA, capB, w["Rstd"][A].mean(), w["Rstd"][Bs].mean(), cs[k], V0)
                else:
                    pa, pb = jp(jr, par, cal["A0"], tAk, tBk, lAk, lBk, capA, capB, cs[k])
                u = rng.random(len(k)); ya = u < pa; yb = (~ya) & (u < pa + pb)
                if keep:
                    MA, MB, RA, RB = MA0, MB0, RA0, RB0
                    gA_m = (w["M"][k] - MB) / S_M; gA_r = (w["R"][k] - RB) / w["sR"]   # join A: vs side B
                    gB_m = (w["M"][k] - MA) / S_M; gB_r = (w["R"][k] - RA) / w["sR"]   # join B: vs side A
                    s2.append(np.column_stack([tAk, tBk, np.full(len(k), capA / (capA + capB)), np.full(len(k), np.log(len(A))),
                                               np.full(len(k), np.log(len(Bs))), lAk, lBk, gA_m, gA_r, gB_m, gB_r, ya, yb]))
                d["joinA"] += int(ya.sum()); d["joinB"] += int(yb.sum())
            A += list(k[ya]); Bs += list(k[yb]); part[k[ya | yb]] = True
        if E.get("pos"):
            coal = bool(coal_mode)   # positive control: the mode is drawn, not coded from month-0 joins
        d["coal"] += int(coal)
        if keep:
            s1.append((y, i, j, int(coal)))
        d["wars"] += 1
    return s1, (np.vstack(s2) if s2 else None), d, (np.vstack(s0) if s0 else None)


# ---- fits --------------------------------------------------------------------------------------------------------------------------
def clogit_vcov(X, ch, starts, b):
    gid = np.repeat(np.arange(len(ch)), np.diff(starts)); eta = X @ b
    mx = np.maximum.reduceat(eta, starts[:-1])[gid]; e = np.exp(eta - mx); pr = e / np.add.reduceat(e, starts[:-1])[gid]
    xb = np.vstack([np.add.reduceat(X[:, c] * pr, starts[:-1]) for c in range(X.shape[1])]).T[gid]
    Xc = X - xb; H = (Xc * pr[:, None]).T @ Xc
    return np.linalg.pinv(H)


def fit_stage1(world, s1):
    blocks, ch, starts = [], [], [0]
    for (y, i, j, coal) in s1:
        w = world[y]; cand = np.array([k for k in range(w["n"]) if k != i])
        dm = (w["M"][i] - w["M"][cand]) / S_M; dr = (w["R"][i] - w["R"][cand]) / w["sR"]
        S = surf(dm, dr); co = float(coal)
        blocks.append(np.column_stack([S * (1 - co), S * co, w["L"][i, cand], w["C"][i, cand]]))
        ch.append(starts[-1] + int(np.where(cand == j)[0][0])); starts.append(starts[-1] + len(cand))
    X = np.vstack(blocks); ch = np.array(ch); starts = np.array(starts)
    co = np.array([c for (_, _, _, c) in s1])
    assert co.sum() >= 5 and (1 - co).sum() >= 5, "too few wars of one mode to fit the contrasts"
    b = tt.clogit(X, ch, starts); V = clogit_vcov(X, ch, starts, b)
    return b, V


def pt_w(dm, dr):
    return np.array([dm, dm ** 2, dr, dr ** 2, dm * dr])


def stage1_quantities(b, V):
    out = {}
    def lin(a):
        return float(a @ b), float(np.sqrt(max(a @ V @ a, 0)))
    for nm_, (dm, dr) in {"H2_M": (-1, 0), "H2_R": (0, 1), "H2_D": (-1, 1)}.items():
        a = np.zeros(len(b)); a[5:10] = pt_w(dm, dr); a[0:5] = -pt_w(dm, dr); out[nm_] = lin(a)
    A = np.zeros((5, len(b))); A[:, 5:10] = np.eye(5); A[:, 0:5] = -np.eye(5)
    dd = A @ b; out["W_coal_solo"] = float(dd @ np.linalg.pinv(A @ V @ A.T) @ dd)
    return out


def fit_stage2(rows):
    tA, tB, shA, nA, nB, lA, lB, gAm, gAr, gBm, gBr, yA, yB = (rows[:, c] for c in range(13))
    one = np.ones(len(tA))
    XA = np.column_stack([one, tA, tB, shA, nA, nB, lA, surf(gAm, gAr)])
    XB = np.column_stack([one, tB, tA, 1 - shA, nA, nB, lB, surf(gBm, gBr)])
    b = tt.mnl(XA, XB, yA, yB)
    # observed information for the MNL
    pA = XA.shape[1]; uA = XA @ b[:pA]; uB = XB @ b[pA:]; m = np.maximum(0, np.maximum(uA, uB)); den = np.exp(-m) + np.exp(uA - m) + np.exp(uB - m)
    qA = np.exp(uA - m) / den; qB = np.exp(uB - m) / den
    HAA = (XA * (qA * (1 - qA))[:, None]).T @ XA; HBB = (XB * (qB * (1 - qB))[:, None]).T @ XB; HAB = -(XA * (qA * qB)[:, None]).T @ XB
    V = np.linalg.pinv(np.block([[HAA, HAB], [HAB.T, HBB]]))
    out = {}
    def lin(a):
        return float(a @ b), float(np.sqrt(max(a @ V @ a, 0)))
    sA, sB = slice(7, 12), slice(pA + 7, pA + 12)
    for side, sl in (("A", sA), ("B", sB)):
        for nm_, (dm, dr) in {"M": (-1, 0), "R": (0, -1), "D": (1, 1)}.items():
            a = np.zeros(len(b)); a[sl] = pt_w(dm, dr); out[f"H3_{nm_}{side}"] = lin(a)
    a = np.zeros(len(b)); a[1] = 1; out["H3_TA"] = lin(a)              # A: own tie (tie to side A)
    a = np.zeros(len(b)); a[pA + 2] = 1; out["H3_TB"] = lin(a)         # B: opposing tie = tie to the attacker side
    Aw = np.zeros((5, len(b))); Aw[:, sA] = np.eye(5); Aw[:, sB] = -np.eye(5); dd = Aw @ b
    out["W_A_B"] = float(dd @ np.linalg.pinv(Aw @ V @ Aw.T) @ dd)
    surfs = dict(A=(b[sA], V[sA, sA]), B=(b[sB], V[sB, sB]))
    joins = (np.concatenate([gAm[yA == 1], gBm[yB == 1]]), np.concatenate([gAr[yA == 1], gBr[yB == 1]]))
    return out, surfs, joins


def logit_fit(X, y, it=60):
    b = np.zeros(X.shape[1]); b[0] = np.log(max(y.mean(), 1e-4) / (1 - max(y.mean(), 1e-4)))
    for _ in range(it):
        p = 1 / (1 + np.exp(-(X @ b))); g = X.T @ (y - p); H = (X * (p * (1 - p))[:, None]).T @ X
        step = np.linalg.lstsq(H, g, rcond=None)[0]; b = b + step
        if np.max(np.abs(step)) < 1e-8:
            break
    p = 1 / (1 + np.exp(-(X @ b))); V = np.linalg.pinv((X * (p * (1 - p))[:, None]).T @ X)
    return b, V


def fit_O(rows0):
    """co-originators (month 0): logit join-A-at-onset vs stay out; own tie (to A), opposing tie, log distance, gap surface vs side B."""
    tA, tB, lA, gm, gr, y = (rows0[:, c] for c in range(6))
    X = np.column_stack([np.ones(len(y)), tA, tB, lA, surf(gm, gr)]); b, V = logit_fit(X, y)
    out = {}
    def lin(a):
        return float(a @ b), float(np.sqrt(max(a @ V @ a, 0)))
    for nm_, (dm, dr) in {"M": (-1, 0), "R": (0, -1), "D": (1, 1)}.items():
        a = np.zeros(len(b)); a[4:9] = pt_w(dm, dr); out[f"H3_{nm_}O"] = lin(a)
    a = np.zeros(len(b)); a[1] = 1; out["H3_TO"] = lin(a)
    return out, b[4:9], V[4:9, 4:9], gm[y == 1], gr[y == 1]


def realized_stage1(world, s1):
    co = np.array([c for (*_, c) in s1]); dm = np.array([world[y]["M"][i] - world[y]["M"][j] for (y, i, j, _) in s1])
    dr = np.array([world[y]["R"][i] - world[y]["R"][j] for (y, i, j, _) in s1])
    return dict(H2_absM=float(np.mean(dm[co == 1] > 0) - np.mean(dm[co == 0] > 0)), H2_absR=float(np.mean(dr[co == 1] > 0) - np.mean(dr[co == 0] > 0)))


def wald_sep(b1, V1, b2, V2):
    """surfaces from separate fits on disjoint rows: covariance block-diagonal (an approximation: same wars)."""
    d = b1 - b2
    return float(d @ np.linalg.pinv(V1 + V2) @ d)


def run_replicate(world, name, cal, seed, pos_b=None):
    t0 = time.time()
    s1, rows, d, rows0 = simulate(world, name, cal, seed, pos_b=pos_b)
    b1, V1 = fit_stage1(world, s1)
    o2, surfs, (jm, jr_) = fit_stage2(rows)
    oO, bO, VO, om, or_ = fit_O(rows0)
    gm = np.concatenate([jm, om]); gr = np.concatenate([jr_, or_])
    out = dict(entry=name, seed=seed, **cal, **stage1_quantities(b1, V1), **realized_stage1(world, s1), **o2, **oO)
    out.update(W_A_O=wald_sep(*surfs["A"], bO, VO), W_B_O=wald_sep(*surfs["B"], bO, VO),
               H3_absM=float(np.mean(gm < 0) - 0.5), H3_absR=float(np.mean(gr < 0) - 0.5))
    out.update(coal_share=d["coal"] / d["wars"], joiners_per_war=(d["joinA"] + d["joinB"]) / d["wars"], war_rate=d["wars"] / d["opps"],
               concession=1 - d["wars"] / max(d["attacks"], 1), secs=time.time() - t0)
    return out


# ---- calibration of the nuisance intercepts ----------------------------------------------------------------------------------------
def bisect(f, lo, hi, target, steps, label, expand=0):
    flo, fhi = f(lo), f(hi)
    for _ in range(expand):   # audit 6: widen the bracket until the target is inside it
        if (flo - target) * (fhi - target) < 0:
            break
        w_ = hi - lo; lo, hi = lo - w_ / 2, hi + w_ / 2; flo, fhi = f(lo), f(hi)
    if (flo - target) * (fhi - target) >= 0:   # unreachable target (e.g. a war-rate ceiling): take the nearer end and say so
        best = lo if abs(flo - target) <= abs(fhi - target) else hi
        print(f"WARNING {label}: target {target:.4f} not reachable in [{lo}, {hi}] -> [{flo:.4f}, {fhi:.4f}]; using {best}", flush=True)
        return best
    for _ in range(steps):
        mid = (lo + hi) / 2; fm = f(mid)
        if (fm - target) * (flo - target) > 0:
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    return (lo + hi) / 2


def calibrate(world, name, seed, n_pilot=539, steps=8, pos_b=None):
    cal = dict(A0=-6.0, A0_O=-8.0, KAPPA0=2.0)
    if ENTRIES[name].get("net"):
        cal.update(KAPPA0=-2.0, MARGIN=0.02, A0_O=0.0)   # NET starts where wars are frequent enough to measure the joining moments
    # joining moments on a fixed number of wars (opportunities capped so a rare-war setting cannot run forever);
    # the war rate on a fixed number of opportunities
    n_opp = int(round(n_pilot / TARGETS["war_rate"]))
    sim = lambda c: simulate(world, name, c, seed, n_wars=n_pilot, keep=False, pos_b=pos_b, max_opps=20 * n_opp)[2]
    simo = lambda c: simulate(world, name, c, seed, n_wars=10 ** 9, keep=False, pos_b=pos_b, max_opps=n_opp)[2]
    for _ in range(2):
        cal["A0"] = bisect(lambda a: (lambda d: (d["joinA"] + d["joinB"]) / max(d["wars"], 1))(sim({**cal, "A0": a})), -14.0, 8.0,
                           TARGETS["joiners_per_war"], steps, "A0")
        if pos_b is not None:   # audit 3: POS draws the mode, so A0_O is calibrated to co-originators per war instead
            cal["A0_O"] = bisect(lambda a: (lambda d: d["coorig"] / max(d["wars"], 1))(sim({**cal, "A0_O": a})), -14.0, 8.0, TARGETS["coorig_per_war"], steps, "A0_O")
        else:
            cal["A0_O"] = bisect(lambda a: (lambda d: d["coal"] / max(d["wars"], 1))(sim({**cal, "A0_O": a})), -14.0, 8.0, TARGETS["coal_share"], steps, "A0_O")
        if ENTRIES[name].get("net"):   # NET: war iff beliefs diverge by more than the bargaining range; calibrate that range (cost margin)
            cal["KAPPA0"] = -2.0        # fixed low outside option: most opportunities become demands, beliefs decide war
            cal["MARGIN"] = bisect(lambda m: -(lambda d: d["wars"] / d["opps"])(simo({**cal, "MARGIN": m})), 0.0, 0.3, -TARGETS["war_rate"], steps, "MARGIN")
        else:
            cal["KAPPA0"] = bisect(lambda k: -(lambda d: d["wars"] / d["opps"])(simo({**cal, "KAPPA0": k})), -4.0, 12.0, -TARGETS["war_rate"], steps, "KAPPA0", expand=4)
    return cal


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--world", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "threshold_tournament", "world_gz"))
    ap.add_argument("--entry", required=True, choices=list(ENTRIES)); ap.add_argument("--reps", type=int, default=50)
    ap.add_argument("--seed", type=int, default=123); ap.add_argument("--out", required=True)
    ap.add_argument("--n_wars", type=int, default=None); ap.add_argument("--pilot", type=int, default=539)
    ap.add_argument("--pos_coef", default=None, help="json with bil/coal surfaces + logD/contig (POS entry only)")
    ap.add_argument("--theta", type=float, default=None, help="NET: joining threshold (threshold sweep)")
    ap.add_argument("--pi_act", type=float, default=None, help="NET: activation probability of a tie")
    ap.add_argument("--scale", type=float, default=None, help="NETC: logistic scale of support (smaller = more selective)")
    ap.add_argument("--gd", type=float, default=None, help="THEORY: Tullock decisiveness exponent (sensitivity; PI Dec 28: gentler than 2)")
    a = ap.parse_args()
    if a.theta is not None:
        ENTRIES[a.entry]["THETA"] = a.theta
    if a.pi_act is not None:
        ENTRIES[a.entry]["PI_ACT"] = a.pi_act
    if a.scale is not None:
        ENTRIES[a.entry]["SCALE"] = a.scale
    if a.gd is not None:
        assert a.entry == "THEORY", "--gd is for the THEORY entry"
        ENTRIES[a.entry]["GD"] = a.gd
    if a.n_wars:
        SHELL["N_WARS"] = a.n_wars
    world = load(a.world)
    pos_b = None
    if ENTRIES[a.entry].get("pos"):
        assert a.pos_coef, "POS needs --pos_coef"
        pc = json.load(open(a.pos_coef)); pos_b = {k: (np.array(v) if isinstance(v, list) else float(v)) for k, v in pc.items()}
    cal = calibrate(world, a.entry, a.seed + 1_000_000, n_pilot=a.pilot, pos_b=pos_b)
    print(f"[{a.entry}] calibrated {cal}", flush=True)
    _, _, dchk, _ = simulate(world, a.entry, cal, a.seed + 2_000_000, n_wars=539, keep=False, pos_b=pos_b)
    print(f"[{a.entry}] check: coal share {dchk['coal'] / dchk['wars']:.3f} (target {TARGETS['coal_share']:.3f}), joiners/war {(dchk['joinA'] + dchk['joinB']) / dchk['wars']:.3f} "
          f"({TARGETS['joiners_per_war']:.3f}), war rate {dchk['wars'] / dchk['opps']:.4f} ({TARGETS['war_rate']:.4f}), co-originators/war {dchk['coorig'] / dchk['wars']:.3f}", flush=True)
    res = []
    for r in range(a.reps):
        o = run_replicate(world, a.entry, cal, a.seed + r, pos_b=pos_b); o["THETA"] = ENTRIES[a.entry].get("THETA"); o["PI_ACT"] = ENTRIES[a.entry].get("PI_ACT"); o["SCALE"] = ENTRIES[a.entry].get("SCALE")
        if a.entry == "NETC":
            o["entry"] = f"NETC_s{ENTRIES[a.entry]['SCALE']:g}"   # one scored row per selectivity level (response curve)
        if a.entry == "THEORY" and a.gd is not None:
            o["entry"] = f"THEORY_g{a.gd:g}"; o["GD"] = a.gd
        res.append(o)
        print(f"[{a.entry}] rep {r} H2_D {o['H2_D'][0]:.2f} H3_MB {o['H3_MB'][0]:.2f} coal {o['coal_share']:.3f} {o['secs']:.0f}s", flush=True)
    flat = [{**{k: (v[0] if isinstance(v, tuple) else v) for k, v in o.items()}, **{k + "_se": v[1] for k, v in o.items() if isinstance(v, tuple)}} for o in res]
    pd.DataFrame(flat).to_csv(a.out, index=False)
    print("BT_DONE", a.out)
