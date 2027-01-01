# v4: v3c sweep model with on/off switches that abstract mechanisms away (all off = v3c exactly).
#   no_prem  leader spoils premium off (pi = 0): spoils split by capability share only
#   no_rel   reliability slope off (rel = 1): a tie's support no longer depends on the tied state's strength and embeddedness
#   no_sj    standing allies off: the target's expected defense comes only from the capped counter-coalition
#   Q0       base-rate coalition belief off (Q = 0): a coalition is seen only through visibility Iq
#   rel_tie  reliability comes from ties: a partner's reliability = w/(w + wbar), w the tie strength, wbar the mean tie strength (no TB slope)
#            used for mobilization, the counter pool, recruitment (leader-recruit tie) and late joining (tie to the side joined)
#   sj_tie   standing allies = tie-weighted partner capability, no reliability term
#   rank_spoils  spoils weight decays with entry rank: onset members (initiator, co-originators) rank 1; late joiners rank 2, 3, ... per side
#                in decision order, weight 1/rank (replaces late_share; premium off via no_prem)
#   one_emb  information and coordination share one embeddedness function g = logistic(iq_slope*Rz): Iq = g, noise = sig_flat*2*(1-g)
# Sweep version of the targeting ABM (v3c, empirically matched). Every constant is a named parameter with its v3c value as default.
# v3c = v3b + no major-power discount, 10 candidate targets, coalition anticipation KAP = 1,
#       + co-originator stage-1 rows (1/n). Embeddedness is log PageRank on the raw tie network (the book measure's logic).
import numpy as np, pandas as pd
from scipy.spatial import Delaunay

P0 = dict(sd_cap=2.35, rho_cs=0.3, rho_cv=0.5, rho_sv=0.3, soc_slope=0.5, contig_w=1.5, dist_w=4.0, density=0.057, beta_a=2.0,
          damping=0.85, choice_decay=6.0, C=0.10, L=0.10, PI0=0.30, MU=0.2, U0=0.6, Q=0.25, TB=1.5, OBS=0.5, sig_flat=0.6,
          iq_slope=2.0, late_share=0.5, Bmax=2.0)
N, T, K = 150, 30, 10

def _pagerank(Wm, d):
    Pm = Wm / np.where(Wm.sum(1, keepdims=True) > 0, Wm.sum(1, keepdims=True), 1); r = np.full(N, 1 / N)
    for _ in range(5000):
        r2 = (1 - d) / N + d * (Pm.T @ r)
        if np.abs(r2 - r).sum() < 1e-12: return r2
        r = r2
    return r2

ABS = ["no_prem", "no_rel", "no_sj", "Q0", "one_emb", "rel_tie", "sj_tie", "rank_spoils", "local_cands", "const_w", "const_B"]   # const_w: every tie weight 0.5 (beta_a unused); const_B: every state values spoils B = 1 (Bmax and valuation unused)   # local_cands (PI 2027-01-01): candidates = contiguous states + tie partners, uniform, no choice_decay

def run(seed=123, abst=(), **par):
    badA = set(abst) - set(ABS); assert not badA, f"unknown switches {badA}"
    on = lambda s: s in abst
    bad = set(par) - set(P0); assert not bad, f"unknown parameters {bad}"
    p = dict(P0, **par)
    S = np.array([[1, p["rho_cs"], p["rho_cv"]], [p["rho_cs"], 1, p["rho_sv"]], [p["rho_cv"], p["rho_sv"], 1]])
    assert np.linalg.eigvalsh(S).min() > 0, "correlation matrix not positive definite"
    rng2 = np.random.default_rng(seed + 100000); rng0 = np.random.default_rng(seed); rng3 = np.random.default_rng(seed + 200000)
    # D1, D2: strength, sociability, valuation; geography and ties
    xy = rng0.uniform(size=(N, 2)); Zl = rng0.standard_normal((N, 3)) @ np.linalg.cholesky(S).T   # Cholesky: same world on every BLAS
    logcap = p["sd_cap"] * Zl[:, 0]; soc = Zl[:, 1]; val = Zl[:, 2]
    cap = np.exp(logcap - logcap.max()); z = (logcap - logcap.mean()) / logcap.std()
    contig = np.zeros((N, N), bool)
    for s in Delaunay(xy).simplices:
        for a in s:
            for b in s:
                if a != b: contig[a, b] = True
    dist = np.sqrt(((xy[:, None] - xy[None]) ** 2).sum(-1))
    Uu = np.triu(rng0.uniform(size=(N, N)), 1); Uu = Uu + Uu.T; Bw = rng0.beta(p["beta_a"], p["beta_a"], size=(N, N))
    rest = p["contig_w"] * contig - p["dist_w"] * dist; off = ~np.eye(N, dtype=bool)
    lin = lambda a0: a0 + p["soc_slope"] * (soc[:, None] + soc[None, :]) + rest
    lo, hi = -10.0, 5.0
    assert (1 / (1 + np.exp(-lin(lo))))[off].mean() < p["density"] < (1 / (1 + np.exp(-lin(hi))))[off].mean(), "density target outside bisection bracket"
    for _ in range(60):
        a0 = (lo + hi) / 2; dens = (1 / (1 + np.exp(-lin(a0))))[off].mean()
        lo, hi = (a0, hi) if dens < p["density"] else (lo, a0)
    pr_tie = 1 / (1 + np.exp(-lin(a0)))
    E = (Uu < pr_tie) & off; Bw = np.full((N, N), 0.5) if on("const_w") else Bw; W = np.where(E, Bw * pr_tie, 0.0); W = np.triu(W, 1); W = W + W.T
    assert abs(E.mean() - p["density"]) < 0.015, f"density {E.mean():.3f} far from target {p['density']:.3f}"
    r2 = _pagerank(W, p["damping"]); Rz = (np.log(r2) - np.log(r2).mean()) / np.log(r2).std()
    assert np.isfinite(Rz).all(), "non-finite embeddedness"
    cands_all = [np.where(E[i])[0] for i in range(N)]; tiecap = (W * cap[None, :]).sum(1)
    win = lambda a, b: a / (a + b)
    settle = lambda VA, VT: min(max((VA + 1 - VT) / 2, 0.0), 1.0)
    C, L, MU, U0, Q, KAP = p["C"], p["L"], p["MU"], p["U0"], (0.0 if on("Q0") else p["Q"]), 1.0
    B = np.ones(N) if on("const_B") else p["Bmax"] / (1 + np.exp(-val))                                  # D6 spoils value, in units of the pie
    rng = np.random.default_rng(seed)
    sig = np.repeat((p["sig_flat"] * np.exp(-p["OBS"] * Rz))[:, None], N, 1); np.fill_diagonal(sig, 0)
    pi = np.zeros(N) if on("no_prem") else p["PI0"] / (1 + np.exp(-(z + Rz)))
    rel = np.ones(N) if on("no_rel") else 1 / (1 + np.exp(-p["TB"] * (z + Rz))); Iq = 1 / (1 + np.exp(-p["iq_slope"] * Rz))
    if on("one_emb"):
        sig = np.repeat((p["sig_flat"] * 2 * (1 - Iq))[:, None], N, 1); np.fill_diagonal(sig, 0)
    side = lambda a, b, kk: W[a, kk] / (W[a, kk] + W[b, kk])
    wbar = W[W > 0].mean(); Rt = np.where(W > 0, W / (W + wbar), 0.0)   # tie-based reliability (rel_tie)
    def mobil(a, b, plain=False):
        kk = cands_all[a]; kk = kk[kk != b]
        if plain: return KAP * (W[a, kk] * cap[kk] * side(a, b, kk)).sum()
        if on("rel_tie"): return KAP * (Rt[a, kk] * W[a, kk] * cap[kk] * side(a, b, kk)).sum()
        return rel[a] * KAP * (W[a, kk] * cap[kk] * side(a, b, kk)).sum()
    pool = KAP * (Rt * W * cap[None, :]).sum(1) if on("rel_tie") else rel * KAP * tiecap
    EV = lambda Pw, s: Pw - (C + (1 - Pw) * L) / B[s]
    capview = lambda o, t: cap[t] * np.exp(rng.normal(0, sig[o, t]))
    counter = lambda j, x: min(x, pool[j])
    def warval(i, mi, tpow):
        tot = cap[i] + mi; Pw = win(tot, tpow)
        return (pi[i] + (1 - pi[i]) * cap[i] / tot) * Pw - (cap[i] / tot) * (C + (1 - Pw) * L) / B[i]
    ch_rows, mem_rows, third_rows = [], [], []; wid = 0
    for t in range(T):
        busy = set()
        for i in range(N):
            if on("local_cands"):
                pool_i = np.where((contig[i] | E[i]) & (np.arange(N) != i))[0]; assert len(pool_i) > 0, f"state {i} has no local candidates"
                js = rng.choice(pool_i, size=min(K, len(pool_i)), replace=False)
            else:
                w8 = np.exp(-p["choice_decay"] * dist[i]); w8[i] = 0
                js = rng.choice(N, size=K, replace=False, p=w8 / w8.sum())
            vals, plans = [], []
            for j in js:
                sj = 0.0 if on("no_sj") else mobil(j, i, plain=on("sj_tie")); mi = mobil(i, j)
                e_ij = capview(i, j) + sj * np.exp(rng.normal(0, sig[i, j]))
                seen = cap[i] + Iq[j] * mi + (1 - Iq[j]) * Q * tiecap[i]; ctr = counter(j, Iq[j] * mi)
                tpow = e_ij + ctr; PAb = win(cap[i] + mi, tpow); PTb = win(tpow, seen)
                v = warval(i, mi, tpow) if EV(PAb, i) + EV(PTb, j) > 1 else settle(EV(PAb, i), EV(PTb, j))
                vals.append(v); plans.append((e_ij, sj, mi))
            vals = np.array(vals)
            if rng.uniform() >= 1 / (1 + np.exp(-(vals.max() - U0) / MU)): continue
            u = vals / MU; prc = np.exp(u - u.max()); prc /= prc.sum(); c = rng.choice(len(prc), p=prc)
            j = js[c]; e_ij, sj, mi = plans[c]
            coal_seen = (Iq[j] * mi + (1 - Iq[j]) * Q * tiecap[i]) * np.exp(rng.normal(0, sig[j, i])); ctr = counter(j, Iq[j] * mi)
            PA = win(cap[i] + mi, e_ij + ctr); PT = win(cap[j] + sj + ctr, capview(j, i) + coal_seen)
            war = int(EV(PA, i) + EV(PT, j) > 1); team = []
            if war:
                tc = 0.0; cc = cands_all[i]; cc = cc[cc != j]
                cc = cc[rng.uniform(size=len(cc)) < side(i, j, cc)]
                Pw = win(cap[i], e_ij + ctr); val_i = Pw - (C + (1 - Pw) * L) / B[i]
                for k in cc[np.argsort(-(W[i, cc] * cap[cc]))]:
                    tc2 = tc + cap[k]; tot = cap[i] + tc2; shk = cap[k] / tot
                    Pk = win(cap[i] + tc2, capview(k, j) + (sj + ctr) * np.exp(rng.normal(0, sig[k, j])))
                    if (Rt[i, k] if on("rel_tie") else rel[i]) * (1 - pi[i]) * shk * Pk - shk * (C + (1 - Pk) * L) / B[k] <= 0: continue
                    Pn = win(cap[i] + tc2, e_ij + ctr); val_n = (pi[i] + (1 - pi[i]) * cap[i] / tot) * Pn - (cap[i] / tot) * (C + (1 - Pn) * L) / B[i]
                    if val_n <= val_i: continue
                    team.append(k); tc = tc2; val_i = val_n
            mem = [i] + team; wgt = 1 / len(mem) if war else 1.0
            def chrow(a, jset, role):
                d = dict(seed=seed, year=t, war_id=(wid if war else np.nan), initiator=a, target=j, initiator_strength_z=z[a],
                         target_strength_z=z[j], avail_strength_z_mean=np.mean(z[jset]), war=war, coalition=int(len(mem) > 1), role_row=role, weight=wgt)
                for nm, R in [("", Rz)]:
                    d[f"initiator_central_z{nm}"] = R[a]; d[f"target_central_z{nm}"] = R[j]; d[f"avail_central_z_mean{nm}"] = np.mean(R[jset])
                    d[f"avail_quad_share{nm}"] = np.mean((z[jset] > z[a]) & (R[jset] < R[a]))
                return d
            ch_rows.append(chrow(i, js, "leader"))
            if war:
                for k in team:                                          # each co-originator: own stage-1 decision, own choice set, weight 1/n
                    if on("local_cands"):
                        pool_k = np.where((contig[k] | E[k]) & (np.arange(N) != k) & (np.arange(N) != j))[0]
                        jk = np.r_[j, rng3.choice(pool_k, size=min(K - 1, len(pool_k)), replace=False)] if len(pool_k) else np.array([j])
                    else:
                        w8k = np.exp(-p["choice_decay"] * dist[k]); w8k[k] = 0; w8k[j] = 0
                        jk = np.r_[j, rng3.choice(N, size=K - 1, replace=False, p=w8k / w8k.sum())]
                    ch_rows.append(chrow(k, jk, "coorig"))
                for k, role, sd in [(i, "leader", "A")] + [(k, "coorig", "A") for k in team] + [(j, "target", "D")]:
                    mem_rows.append(dict(seed=seed, war_id=wid, state=k, side=sd, role=role, strength=cap[k], strength_z=z[k], central_z=Rz[k]))
                busy.update(mem + [j]); A_, D_ = list(mem), [j]
                third = set(np.where(E[A_].any(0) | E[D_].any(0))[0]) - busy
                capA, capD = cap[A_].sum(), cap[D_].sum(); decided = []; nj = {True: 0, False: 0}
                for k in sorted(third):
                    wA, wD = W[k, A_].sum(), W[k, D_].sum()
                    pA = wA / (wA + wD); toA = rng2.uniform() < pA
                    own, oth, lead = (capA, capD, i) if toA else (capD, capA, j)
                    ownv = own * np.exp(rng2.normal(0, sig[k, lead])); othv = oth * np.exp(rng2.normal(0, sig[k, i if not toA else j]))
                    tot = own + cap[k]; shk = cap[k] / tot; Pk = win(ownv + cap[k], othv)
                    ws = wA if toA else wD; rl = ws / (ws + wbar) if on("rel_tie") else rel[lead]
                    ls = 1 / (2 + nj[toA]) if on("rank_spoils") else p["late_share"]
                    v = rl * (1 - pi[lead]) * ls * shk * Pk - shk * (C + (1 - Pk) * L) / B[k]
                    decided.append((k, toA, v > 0)); nj[toA] += int(v > 0)
                    third_rows.append(dict(seed=seed, war_id=wid, state=k, side_considered="A" if toA else "D", joined=int(v > 0),
                                           tie_A=wA, tie_D=wD, strength_z=z[k], central_z=Rz[k]))
                joinA = [k for k, a, jn in decided if jn and a]; joinD = [k for k, a, jn in decided if jn and not a]
                for k in joinA + joinD:
                    mem_rows.append(dict(seed=seed, war_id=wid, state=k, side="A" if k in joinA else "D", role="joiner",
                                         strength=cap[k], strength_z=z[k], central_z=Rz[k]))
                busy.update(joinA + joinD); wid += 1
    return pd.DataFrame(ch_rows), pd.DataFrame(mem_rows), pd.DataFrame(third_rows)


# ---------------- scoring (same definitions as the tournament harness; H1 weighted 1/n per onset member) ----------------
WANT = dict(H1a_mat=1, H1a_rel=-1, H1b=1, H1c_dM=1, H1c_dR=1, H2a_mat=1, H2a_rel=1, H2b=1, H2c=1, H2d_str=1, H2d_emb=1)
HK = list(WANT)
MEASURES = ["raw"]       # embeddedness = log PageRank on the agents' own (raw) tie network, as in the book measure

def use_measure(ch, mem, th, meas):
    """One measure: log PageRank on the raw tie network (the central columns as written by run)."""
    assert meas == "raw", meas
    return ch, mem, th

def _wm(x, w): return float(np.sum(x * w) / np.sum(w)) if len(x) else np.nan

def h1w(ch, mem):
    if len(ch) == 0 or len(mem) == 0 or "war" not in ch.columns:                # no challenges or no wars: nothing to score
        return dict(wars=0 if len(mem) == 0 else np.nan, coal_wars=0, **{k: np.nan for k in ["H1a_mat", "H1a_rel", "H1b", "H1c_dM", "H1c_dR",
                    "lead_z_coal", "iso_strong_fail"]}, weak_fail=np.nan)
    w = ch[ch.war == 1]; c, s = w[w.coalition == 1], w[w.coalition == 0]
    lead = ch[ch.role_row == "leader"]; cw = c[c.role_row == "leader"]
    out = dict(wars=int((lead.war == 1).sum()), coal_wars=len(cw))
    if len(cw) == 0 or len(s) == 0:
        return dict(out, **{k: np.nan for k in ["H1a_mat", "H1a_rel", "H1b", "H1c_dM", "H1c_dR"]}, lead_z_coal=np.nan,
                    iso_strong_fail=np.nan, weak_fail=lead[lead.initiator_strength_z < -0.43].war.mean())
    onA = mem[(mem.side == "A") & mem.role.isin(["leader", "coorig"])].groupby(["seed", "war_id"])[["strength_z", "central_z"]].mean()
    cw = cw.merge(onA.rename(columns={"strength_z": "A_M", "central_z": "A_R"}), left_on=["seed", "war_id"], right_index=True, how="left")
    quad = lambda d: ((d.target_strength_z > d.initiator_strength_z) & (d.target_central_z < d.initiator_central_z)).astype(float)
    st = lead[lead.target_strength_z > 0.43]
    return dict(out,
                H1a_mat=_wm(c.target_strength_z - c.avail_strength_z_mean, c.weight) - _wm(s.target_strength_z - s.avail_strength_z_mean, s.weight),
                H1a_rel=_wm(c.target_central_z - c.avail_central_z_mean, c.weight) - _wm(s.target_central_z - s.avail_central_z_mean, s.weight),
                H1b=_wm(quad(c) - c.avail_quad_share, c.weight) - _wm(quad(s) - s.avail_quad_share, s.weight),
                H1c_dM=(cw.A_M - cw.target_strength_z).mean(), H1c_dR=(cw.A_R - cw.target_central_z).mean(),
                lead_z_coal=cw.initiator_strength_z.mean(),
                iso_strong_fail=st[st.target_central_z < -0.43].war.mean() - st[st.target_central_z > 0.43].war.mean(),
                weak_fail=lead[lead.initiator_strength_z < -0.43].war.mean())

def h2_seed(mem, th):
    keys = ["H2a_mat", "H2a_rel", "H2b", "H2c", "H2d_str", "H2d_emb", "join_rate", "joiners_A"]
    if len(th) == 0 or len(mem) == 0: return {k: np.nan for k in keys}
    on = mem[mem.role.isin(["leader", "coorig", "target"])]
    sides = on.groupby(["war_id", "side"]).agg(S=("strength", "sum"), R=("central_z", "mean")).unstack("side")
    sides.columns = [f"{a}_{b}" for a, b in sides.columns]
    co_keys = set(zip(mem[mem.role == "coorig"].war_id, mem[mem.role == "coorig"].state))
    th = th[[(w, s) not in co_keys for w, s in zip(th.war_id, th.state)]]
    t = th.merge(sides, left_on="war_id", right_index=True, how="left"); a = t.side_considered == "A"
    t["s_str"] = np.where(a, t.S_A > t.S_D, t.S_D > t.S_A).astype(int); t["s_emb"] = np.where(a, t.R_A > t.R_D, t.R_D > t.R_A).astype(int)
    t["more_tied"] = (np.where(a, t.tie_A >= t.tie_D, t.tie_D >= t.tie_A)).astype(int)
    g = t.groupby(["s_str", "s_emb"]).joined.mean(); jn = t[t.joined == 1]
    co = mem[mem.role == "coorig"].merge(sides, left_on="war_id", right_index=True, how="left"); ca = co.side == "A"
    co_str = np.where(ca, co.S_A > co.S_D, co.S_D > co.S_A).astype(int); co_emb = np.where(ca, co.R_A > co.R_D, co.R_D > co.R_A).astype(int)
    d_str = np.r_[jn.s_str.values, co_str]; d_emb = np.r_[jn.s_emb.values, co_emb]
    mn = lambda x: x.mean() if len(x) else np.nan
    return dict(H2a_mat=mn(t[t.s_str == 1].joined) - mn(t[t.s_str == 0].joined), H2a_rel=mn(t[t.s_emb == 1].joined) - mn(t[t.s_emb == 0].joined),
                H2b=(g.get((1, 1), np.nan) - g.get((0, 1), np.nan)) - (g.get((1, 0), np.nan) - g.get((0, 0), np.nan)),
                H2c=mn(jn.more_tied) - 0.5, H2d_str=mn(d_str) - 0.5, H2d_emb=mn(d_emb) - 0.5,
                join_rate=mn(t.joined), joiners_A=mn(jn.side_considered == "A"))

def score_point(frames, seeds):
    """frames: list of (ch, mem, th), one per seed. Returns pooled rows (one per measure) and per-seed rows."""
    pooled, perseed = [], []
    for meas in MEASURES:
        fr = [use_measure(*f, meas) for f in frames]
        ch = pd.concat([f[0] for f in fr]); mem = pd.concat([f[1] for f in fr]); th = pd.concat([f[2] for f in fr])
        row = dict(measure=meas, **h1w(ch, mem))
        h2 = pd.DataFrame([h2_seed(f[1], f[2]) for f in fr]); row.update(h2.mean(numeric_only=True).to_dict())
        for sd, f, h in zip(seeds, fr, h2.to_dict("records")):
            perseed.append(dict(measure=meas, seed=sd, **h1w(f[0], f[1]), **h))
        for k in HK: row[f"holds_{k}"] = bool(np.isfinite(row[k]) and np.sign(row[k]) == WANT[k])
        pooled.append(row)
    return pooled, perseed
