"""Score the tournament entries against the frozen fingerprints (revised plan, Dec 27 2026).

Observed values: stage-1 quantities from reference.json (the real wars refit with the simulation's own estimator); stage-2 and joiner
quantities from fingerprints.json (the frozen main model: note the estimator differs from the simulation's simplified stage 2).
Primary: predictive p-value of the observed value under each entry (normal approximation over its replicates), two-sided, per fingerprint,
and a joint Mahalanobis predictive p over all point fingerprints (simulated covariance, generalized inverse). Secondary: share of replicates
matching the frozen sign with one-sided z > 1.645. Every entry is reported in one table.
Usage: python score.py --fp fingerprints.json --ref reference.json --sims DIR --out tournament_table.csv
"""
import argparse, glob, json, os
import numpy as np
import pandas as pd
try:
    from scipy import stats
    norm_sf, chi2_sf = stats.norm.sf, stats.chi2.sf
except ImportError:   # Roar venv without scipy: exact normal tail, Wilson-Hilferty chi-square tail (approximation, labelled in the output)
    import math
    norm_sf = lambda z: 0.5 * math.erfc(z / math.sqrt(2))
    chi2_sf = lambda x, k: norm_sf(((x / k) ** (1 / 3) - (1 - 2 / (9 * k))) / math.sqrt(2 / (9 * k)))
    print("scipy not installed: joint p uses the Wilson-Hilferty approximation")

ap = argparse.ArgumentParser()
ap.add_argument("--fp", required=True); ap.add_argument("--ref", required=True); ap.add_argument("--sims", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
FP = json.load(open(a.fp)); REF = json.load(open(a.ref))
obs, sign = {}, {}
for k in ["H2_M", "H2_R", "H2_D", "H2_absM", "H2_absR"]:
    v = REF[k]; obs[k] = v[0] if isinstance(v, list) else v
    sign[k] = FP["fingerprints"][k]["sign"]
for k in ["H3_MA", "H3_MB", "H3_RA", "H3_RB", "H3_DA", "H3_DB", "H3_MO", "H3_RO", "H3_DO", "H3_TO", "H3_TA", "H3_TB", "H3_absM", "H3_absR"]:
    obs[k] = FP["fingerprints"][k]["observed"][0]; sign[k] = FP["fingerprints"][k]["sign"]
walds = {"W_coal_solo": REF["W_coal_solo"], "W_A_B": FP["wald"]["H1_A_B"]["stat"], "W_A_O": FP["wald"]["H1_A_O"]["stat"], "W_B_O": FP["wald"]["H1_B_O"]["stat"]}
pts = list(obs)

rows = []
for f in sorted(glob.glob(os.path.join(a.sims, "*.csv"))):
    S = pd.read_csv(f); name = S.entry.iloc[0]; R = len(S)
    assert R >= 20, f"{name}: only {R} replicates"
    row = dict(entry=name, reps=R, coal_share=S.coal_share.mean(), joiners_per_war=S.joiners_per_war.mean(), war_rate=S.war_rate.mean(),
               concession=S.concession.mean())
    for k in pts + list(walds):
        x = S[k].to_numpy(float); m, sd = np.nanmean(x), np.nanstd(x, ddof=1)
        o = obs.get(k, walds.get(k))
        row[f"{k}_sim"] = m; row[f"{k}_p"] = float(2 * norm_sf(abs(o - m) / sd)) if sd > 0 else np.nan
        if k in sign and f"{k}_se" in S:
            z = S[k] / S[f"{k}_se"]; row[f"{k}_sig"] = float(np.mean(z > 1.645) if sign[k] == "positive" else np.mean(z < -1.645))
    Xs = S[pts].to_numpy(float); ok = ~np.isnan(Xs).any(1); mu = Xs[ok].mean(0); C = np.cov(Xs[ok].T)
    d = np.array([obs[k] for k in pts]) - mu; D2 = float(d @ np.linalg.pinv(C) @ d); df = np.linalg.matrix_rank(C)
    row.update(joint_D2=D2, joint_df=int(df), joint_p=float(chi2_sf(D2, df)),
               n_plausible=int(sum(row[f"{k}_p"] >= 0.05 for k in pts)), n_points=len(pts))
    rows.append(row)
T = pd.DataFrame(rows).sort_values("joint_p", ascending=False)
T.to_csv(a.out, index=False)
print(T[["entry", "reps", "joint_p", "n_plausible", "n_points", "coal_share", "concession"]].to_string(index=False))
print("SCORE_DONE", a.out)
