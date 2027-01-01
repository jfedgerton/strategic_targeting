# Global sensitivity sweep for the targeting ABM: Morris screening, then a Latin hypercube over the influential parameters.
# Each design point runs SEEDS (5 seeds, 123-127) and is scored on both embeddedness measures (raw PageRank, book-style netted).
# Results are appended to JSONL after every point, so an interrupted sweep resumes where it stopped. Failures are recorded with a reason.
import json, os, sys, time, traceback, platform
import numpy as np, pandas as pd
import sweep_model as sm

SEEDS = [123, 124, 125, 126, 127]
RANGES = dict(sd_cap=(1.175, 3.525), rho_cs=(0.0, 0.6), rho_cv=(0.0, 0.6), rho_sv=(0.0, 0.6), soc_slope=(0.25, 0.75),
              contig_w=(0.75, 2.25), dist_w=(2.0, 6.0), density=(0.0285, 0.0855), beta_a=(1.0, 3.0), damping=(0.6, 0.95),
              choice_decay=(3.0, 9.0), C=(0.05, 0.15), L=(0.05, 0.15), PI0=(0.15, 0.45), MU=(0.1, 0.3), U0=(0.3, 0.9),
              Q=(0.125, 0.375), TB=(0.75, 2.25), OBS=(0.25, 0.75), sig_flat=(0.3, 0.9), iq_slope=(1.0, 3.0), late_share=(0.25, 0.75),
              Bmax=(1.0, 3.0))
assert set(RANGES) == set(sm.P0), set(RANGES) ^ set(sm.P0)
for k, (lo, hi) in RANGES.items(): assert lo <= sm.P0[k] <= hi, f"default of {k} outside its range"

def eval_point(args):
    phase, pid, par = args
    t0 = time.time(); frames = []
    try:
        for sd in SEEDS: frames.append(sm.run(sd, **par))
        pooled, perseed = sm.score_point(frames, SEEDS); err = None
    except Exception as e:
        pooled, perseed, err = [], [], f"{type(e).__name__}: {e}"
    return dict(phase=phase, pid=pid, params=par, pooled=pooled, perseed=perseed, error=err, secs=round(time.time() - t0, 2))

def _clean(o):
    if isinstance(o, dict): return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, list): return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)): return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o

def run_design(phase, points, outdir, workers=4, log_every=25):
    """points: list of (pid, param dict). Skips pids already in the checkpoint."""
    from concurrent.futures import ProcessPoolExecutor, as_completed
    os.makedirs(outdir, exist_ok=True); path = os.path.join(outdir, "results.jsonl")
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                try: done.add(json.loads(line)["pid"])
                except Exception: pass                                   # a line cut short at an interruption is rerun
    todo = [(phase, pid, par) for pid, par in points if pid not in done]
    print(f"[{phase}] {len(points)} points, {len(done)} already done, {len(todo)} to run on {workers} workers", flush=True)
    t0 = time.time(); n = 0
    with ProcessPoolExecutor(workers) as ex, open(path, "a") as f:
        futs = [ex.submit(eval_point, a) for a in todo]
        for fu in as_completed(futs):
            r = fu.result(); f.write(json.dumps(_clean(r)) + "\n"); f.flush(); n += 1
            if n % log_every == 0 or n == len(todo):
                el = time.time() - t0; print(f"[{phase}] {n}/{len(todo)} done, {el/60:.1f} min, about {el/n*(len(todo)-n)/60:.1f} min left", flush=True)
    return path

def load(path):
    pooled, perseed, fails = [], [], []
    with open(path) as f:
        for line in f:
            try: r = json.loads(line)
            except Exception: continue
            if r["error"]: fails.append(dict(pid=r["pid"], error=r["error"], **r["params"])); continue
            for p in r["pooled"]: pooled.append(dict(pid=r["pid"], **r["params"], **p))
            for p in r["perseed"]: perseed.append(dict(pid=r["pid"], **r["params"], **p))
    return pd.DataFrame(pooled), pd.DataFrame(perseed), pd.DataFrame(fails)

def versions():
    import importlib.metadata as md
    return dict(python=platform.python_version(), platform=platform.platform(),
                **{p: md.version(p) for p in ["numpy", "scipy", "pandas", "SALib", "matplotlib"]},
                run_seeds=SEEDS, design_seed=123)
