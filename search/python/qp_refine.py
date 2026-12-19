"""Polish a solution of the quadrangular pyramid.
  sym   : search with 4 variables under mirror symmetry (b, d and p on the plane of symmetry, a and c mirror images)
  maxmin: maximize the least depth of overlap over all edge unfoldings (with a lower bound on the margin of the embedding)
"""
import json
import os
import sys
import time
import numpy as np
from ceval import CEvaluator
from search import TYPES, cmaes
from paths import runs

FACES = TYPES["QP"]["faces"]
ce = CEvaluator(FACES, 5)


def build_sym(y):
    xa, ya, xp, zp = y
    return np.array([[xa, ya, 0], [0, 0, 0], [xa, -ya, 0], [1, 0, 0], [xp, 0, zp]], float)


def obj_hinge(V, margin, emb_min):
    rc, s, emb, curv = ce.evaluate(V)
    if rc != 0 or emb < emb_min:
        return 1e3 + 1e2 * (emb_min - max(emb, -1.0)), None
    s = s.copy()
    return float(np.maximum(0.0, margin - s).sum()), s


def obj_maxmin(V, emb_min):
    rc, s, emb, curv = ce.evaluate(V)
    if rc != 0 or emb < emb_min:
        return 1e3 + 1e2 * (emb_min - max(emb, -1.0)), None
    s = s.copy()
    return -float(s.min()), s


def worker(args):
    mode, seed, seconds, emb_min, starts = args
    rng = np.random.default_rng(seed)
    out = os.path.join(runs("qp_refine"), f"{mode}_{emb_min}_{seed}.jsonl")
    t0 = time.time()
    with open(out, "a") as fp:
        while time.time() - t0 < seconds:
            if mode == "sym":
                f = lambda y: obj_hinge(build_sym(y), 0.02, emb_min)
                while True:
                    y0 = np.array([rng.uniform(-4, 0), rng.uniform(0.01, 1), rng.uniform(-3, 1),
                                   rng.uniform(-1, 1)])
                    if f(y0)[1] is not None:
                        break
                (J, y, s), ev = cmaes(f, y0, rng.choice([0.05, 0.2]), max_evals=20000, rng=rng)
                if s is None:
                    continue
                # if found, polish it by max-min
                g = lambda y: obj_maxmin(build_sym(y), emb_min)
                (J2, y2, s2), _ = cmaes(g, y, 0.02, max_evals=20000, rng=rng)
                if s2 is not None and s2.min() > s.min():
                    y, s = y2, s2
                rec = dict(mode=mode, emb_min=emb_min, nonover=int((s <= 1e-9).sum()),
                           min_score=float(s.min()), y=list(map(float, y)))
            else:
                x0 = np.array(starts[rng.integers(len(starts))])
                f = lambda x: obj_maxmin(TYPES["QP"]["build"](x), emb_min)
                if f(x0)[1] is None:
                    # if the margin of the embedding is too small, first by hinge
                    h = lambda x: obj_hinge(TYPES["QP"]["build"](x), 0.02, emb_min)
                    (J, x0, s), _ = cmaes(h, x0, 0.05, max_evals=10000, rng=rng)
                    if s is None:
                        continue
                (J, x, s), ev = cmaes(f, x0, rng.choice([0.01, 0.05, 0.1]), max_evals=30000, rng=rng)
                if s is None:
                    continue
                rec = dict(mode=mode, emb_min=emb_min, nonover=int((s <= 1e-9).sum()),
                           min_score=float(s.min()), x=list(map(float, x)))
            fp.write(json.dumps(rec) + "\n")
            fp.flush()


if __name__ == "__main__":
    from multiprocessing import Pool
    from summarize import load
    mode = sys.argv[1]
    nproc = int(sys.argv[2])
    seconds = float(sys.argv[3])
    emb_min = float(sys.argv[4])
    starts = [r["x"] for r in load() if r["type"] == "QP" and r["nonover"] == 0]
    base = int(time.time()) % 100000 * 100
    with Pool(nproc) as pool:
        pool.map(worker, [(mode, base + i, seconds, emb_min, starts) for i in range(nproc)])
