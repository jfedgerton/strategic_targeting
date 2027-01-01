#!/usr/bin/env python3
"""Latin hypercube over the simplified ABM (v4 ladder result, PI 2027-01-01): 13 free parameters.
Fixed by the ladder: no_prem, one_emb, rel_tie, sj_tie, const_w, const_B switches on; choice_decay = 0, rho_* = 0, dist_w = 0.
Same design as the v3c sweep for comparability: 1,000 draws, design seed 123, model seeds 123-127, v3c ranges.
Writes out_v4/lhs/results.jsonl (resumable), out_v4/lhs_pooled.csv, out_v4/lhs_pass_rates.csv. Usage: python lhs_v4.py [--workers 4]"""
import argparse, json, os, sys, time
import numpy as np, pandas as pd
from scipy.stats import qmc
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sweep_model_v4 as M
ABST = ("no_prem", "one_emb", "rel_tie", "sj_tie", "const_w", "const_B")
FIXED = dict(choice_decay=0.0, rho_cs=0.0, rho_cv=0.0, rho_sv=0.0, dist_w=0.0)
RANGES = dict(sd_cap=(1.175, 3.525), soc_slope=(0.25, 0.75), contig_w=(0.75, 2.25), density=(0.0285, 0.0855), damping=(0.6, 0.95),
              C=(0.05, 0.15), L=(0.05, 0.15), MU=(0.1, 0.3), U0=(0.3, 0.9), Q=(0.125, 0.375), sig_flat=(0.3, 0.9), iq_slope=(1.0, 3.0),
              late_share=(0.25, 0.75))
assert len(RANGES) == 13 and not set(RANGES) & set(FIXED)
for k, (lo, hi) in RANGES.items(): assert lo <= M.P0[k] <= hi, k
SEEDS = [123, 124, 125, 126, 127]; OUT = os.path.join(HERE, "out_v4")

def eval_point(a):
    pid, par = a; t0 = time.time()
    try:
        fr = [M.run(seed=s, abst=ABST, **{**FIXED, **par}) for s in SEEDS]
        pooled, _ = M.score_point(fr, SEEDS); r = pooled[0]; err = None
        row = {k: (None if not np.isfinite(r[k]) else float(r[k])) for k in M.HK}
    except Exception as e:
        row, err = {}, f"{type(e).__name__}: {e}"
    return dict(pid=pid, params=par, res=row, error=err, secs=round(time.time() - t0, 2))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=4); ap.add_argument("--draws", type=int, default=1000); a = ap.parse_args()
    os.makedirs(f"{OUT}/lhs", exist_ok=True); path = f"{OUT}/lhs/results.jsonl"
    U = qmc.LatinHypercube(d=len(RANGES), seed=123).random(a.draws); names = list(RANGES)
    pts = [(i, {k: float(RANGES[k][0] + U[i, j] * (RANGES[k][1] - RANGES[k][0])) for j, k in enumerate(names)}) for i in range(a.draws)]
    json.dump(dict(draws=a.draws, seed=123, seeds=SEEDS, abst=ABST, fixed=FIXED, ranges=RANGES), open(f"{OUT}/lhs/design.json", "w"), indent=1)
    done = set()
    if os.path.exists(path): done = {json.loads(l)["pid"] for l in open(path)}
    todo = [p for p in pts if p[0] not in done]; print(f"{len(todo)} of {len(pts)} draws to run", flush=True)
    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(a.workers) as ex, open(path, "a") as fh:
        for n, fu in enumerate(as_completed([ex.submit(eval_point, p) for p in todo]), 1):
            fh.write(json.dumps(fu.result()) + "\n"); fh.flush()
            if n % 50 == 0: print(f"{n}/{len(todo)} done", flush=True)
    R = [json.loads(l) for l in open(path)]; errs = [r for r in R if r["error"]]
    print(f"{len(R)} draws, {len(errs)} errors"); assert len(R) == a.draws
    D = pd.DataFrame([{**r["params"], **r["res"], "pid": r["pid"]} for r in R if not r["error"]]).sort_values("pid")
    D.to_csv(f"{OUT}/lhs_pooled.csv", index=False)
    ok = pd.DataFrame({k: np.sign(D[k]) == M.WANT[k] for k in M.HK})
    pr = pd.DataFrame({"part": list(M.HK) + ["all 11"], "pass_rate": [ok[k].mean() for k in M.HK] + [ok.all(axis=1).mean()], "n": len(D)})
    pr.to_csv(f"{OUT}/lhs_pass_rates.csv", index=False); print(pr.to_string(index=False))
