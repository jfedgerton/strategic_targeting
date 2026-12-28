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
    norm_sf, chi2_sf, f_sf = stats.norm.sf, stats.chi2.sf, stats.f.sf
except ImportError:   # Roar venv without scipy: exact normal tail, Wilson-Hilferty chi-square tail (approximation, labelled in the output)
    import math
    norm_sf = lambda z: 0.5 * math.erfc(z / math.sqrt(2))
    chi2_sf = lambda x, k: norm_sf(((x / k) ** (1 / 3) - (1 - 2 / (9 * k))) / math.sqrt(2 / (9 * k)))
    def f_sf(F, d1, d2):   # Paulson's normal approximation to the F tail
        a, b = 2 / (9 * d1), 2 / (9 * d2); z = ((1 - b) * F ** (1 / 3) - (1 - a)) / math.sqrt(b * F ** (2 / 3) + a); return norm_sf(z)
    print("scipy not installed: joint p uses Paulson's approximation to the F tail")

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
## audit 1 (Dec 28): the frozen stage-2 coefficients come from the main model's richer estimator, so their predictive p would measure the
## estimator gap. Predictive p (and the joint test) use the points measured the same way in data and simulation: the stage-1 contrasts
## (reference refit with the simulation's estimator) and the realized-gap shares. Stage-2 coefficients are scored on sign and one-sided
## significance only; stage-2 Walds are reported, not scored.
STAGE2_COEF = [k for k in obs if k.startswith("H3_") and not k.startswith("H3_abs")]
## the approved plan reports the realized-gap ("absolute terms") parts as a check against the null control, not as scored fingerprints:
## they depend on who initiates (the shell's initiator draw), and the positive control misses them (Dec 28 run). So the joint test and
## n_plausible use the stage-1 contrasts only; realized parts keep their predictive p as a reported check.
REALIZED = [k for k in obs if "_abs" in k]
pts = [k for k in obs if k not in STAGE2_COEF and k not in REALIZED]

rows = []
for f in sorted(glob.glob(os.path.join(a.sims, "*.csv"))):
    S = pd.read_csv(f, keep_default_na=False, na_values=['']); name = str(S.entry.iloc[0]); R = len(S)
    assert R >= 20, f"{name}: only {R} replicates"
    row = dict(entry=name, reps=R, coal_share=S.coal_share.mean(), joiners_per_war=S.joiners_per_war.mean(), war_rate=S.war_rate.mean(),
               concession=S.concession.mean())
    for k in pts + REALIZED + STAGE2_COEF + list(walds):
        x = S[k].to_numpy(float); m, sd = np.nanmean(x), np.nanstd(x, ddof=1)
        o = obs.get(k, walds.get(k))
        row[f"{k}_sim"] = m
        if k in pts or k in REALIZED:
            row[f"{k}_p"] = float(2 * norm_sf(abs(o - m) / sd)) if sd > 0 else np.nan
        elif k in walds:   # audit 13: empirical rank p for the skewed Wald statistics
            row[f"{k}_p"] = float((1 + np.sum(x >= o)) / (len(x) + 1))
        if k in sign and f"{k}_se" in S:
            z = S[k] / S[f"{k}_se"]; row[f"{k}_sig"] = float(np.mean(z > 1.645) if sign[k] == "positive" else np.mean(z < -1.645))
    Xs = S[pts].to_numpy(float); ok = ~np.isnan(Xs).any(1); mu = Xs[ok].mean(0); C = np.cov(Xs[ok].T)
    d = np.array([obs[k] for k in pts]) - mu; D2 = float(d @ np.linalg.pinv(C) @ d); p_ = int(np.linalg.matrix_rank(C)); n_ = int(ok.sum())
    T2 = n_ / (n_ + 1) * D2; Fst = (n_ - p_) / (p_ * (n_ - 1)) * T2   # audit 2: Hotelling prediction test, estimated covariance
    row.update(joint_D2=D2, joint_df=p_, joint_F=Fst, joint_p=float(f_sf(Fst, p_, n_ - p_)),
               n_plausible=int(sum(row[f"{k}_p"] >= 0.05 for k in pts)), n_points=len(pts),
               stage2_sign_match=int(sum((row[f"{k}_sim"] > 0) == (sign[k] == "positive") for k in STAGE2_COEF)), n_stage2=len(STAGE2_COEF))
    rows.append(row)
T = pd.DataFrame(rows).sort_values("joint_p", ascending=False)
T.to_csv(a.out, index=False)
print(T[["entry", "reps", "joint_p", "n_plausible", "n_points", "stage2_sign_match", "n_stage2", "coal_share", "concession"]].to_string(index=False))
print("SCORE_DONE", a.out)
