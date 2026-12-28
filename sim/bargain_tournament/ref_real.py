"""Reference fit of the REAL wars with the tournament's own simplified stage-1 estimator (methods review, Dec 27 2026).

Input: a csv of the main frame's 539 war decisions (c1, c2, yr, coal), written by export_wars.R from bayes/out_fp_fmid/s1_export.rds.
Positions are those of year yr - 1 (the paper's t - 1 timing); a decision whose initiator or target is not in the world at yr - 1 is
dropped and counted. Writes reference.json (stage-1 fingerprints on the simulation's estimator) and pos_coef.json (the fitted surfaces,
used by the POS positive-control entry).
Usage: python ref_real.py --wars wars.csv --out_dir DIR [--world ../threshold_tournament/world_gz]
"""
import argparse, json, os
import numpy as np
import pandas as pd
import bt

ap = argparse.ArgumentParser()
ap.add_argument("--wars", required=True); ap.add_argument("--out_dir", required=True)
ap.add_argument("--world", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "threshold_tournament", "world_gz"))
a = ap.parse_args()
world = bt.load(a.world)
W = pd.read_csv(a.wars); assert {"c1", "c2", "yr", "coal"} <= set(W.columns) and len(W) > 0
s1, drop = [], 0
for r in W.itertuples():
    y = int(r.yr) - 1
    if y not in world:
        drop += 1; continue
    cc = list(world[y]["cc"])
    if r.c1 not in cc or r.c2 not in cc:
        drop += 1; continue
    s1.append((y, cc.index(r.c1), cc.index(r.c2), int(r.coal)))
print(f"wars {len(W)}, used {len(s1)}, dropped {drop} (not in the world at yr - 1); coalition share {np.mean([c for *_, c in s1]):.3f}")
assert len(s1) >= 0.9 * len(W), "more than 10% of the real wars could not be placed in the world"
b, V = bt.fit_stage1(world, s1)
q = bt.stage1_quantities(b, V); q.update(bt.realized_stage1(world, s1))
for k, v in q.items():
    print(k, v)
os.makedirs(a.out_dir, exist_ok=True)
json.dump({**{k: (list(v) if isinstance(v, tuple) else v) for k, v in q.items()}, "n_used": len(s1), "n_dropped": drop},
          open(os.path.join(a.out_dir, "reference.json"), "w"), indent=1)
json.dump(dict(bil=list(b[0:5]), coal=list(b[5:10]), logD=float(b[10]), contig=float(b[11])), open(os.path.join(a.out_dir, "pos_coef.json"), "w"), indent=1)
print("REF_DONE")
