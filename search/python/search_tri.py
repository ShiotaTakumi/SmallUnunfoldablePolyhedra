"""Search for triangulated polyhedra (which also have convex faces) all of whose edge unfoldings overlap.

Usage: python3 search_tri.py <n> <type numbers,...|all> <processes> <seconds> [margin] [emb_min]
A type number is an index into triangulations.json (the lists of faces for each n).
"""
import json
import os
import sys
import time
import numpy as np
from ceval import CEvaluator
from search import cmaes

from paths import DATA, runs

TRI_FILE = os.path.join(DATA, "triangulations.json")


def load_triangulations():
    if not os.path.exists(TRI_FILE):
        from triangulations import all_triangulations
        data = {str(n): [list(map(list, f)) for f in all_triangulations(n)] for n in range(5, 10)}
        json.dump(data, open(TRI_FILE, "w"))
    return json.load(open(TRI_FILE))


def build(x, n):
    V = np.zeros((n, 3))
    V[1] = [1, 0, 0]
    V[2, :2] = x[:2]
    V[3:] = np.asarray(x[2:]).reshape(n - 3, 3)
    return V


class Obj:
    def __init__(self, faces, n, margin, emb_min):
        self.ce = CEvaluator(faces, n)
        self.n, self.margin, self.emb_min = n, margin, emb_min

    def __call__(self, x):
        rc, s, emb, curv = self.ce.evaluate(build(x, self.n))
        if rc != 0 or emb < self.emb_min:
            return 1e3 + 1e2 * (self.emb_min - max(emb, -1.0)), None
        s = s.copy()
        return float(np.maximum(0.0, self.margin - s).sum()), s


def worker(args):
    n, kinds, seed, seconds, margin, emb_min = args
    tri = load_triangulations()[str(n)]
    rng = np.random.default_rng(seed)
    objs = {k: Obj(tri[k], n, margin, emb_min) for k in kinds}
    dim = 3 * n - 7
    out = os.path.join(runs("tri"), f"T{n}_{seed}.jsonl")
    t0 = time.time()
    with open(out, "a") as fp:
        while time.time() - t0 < seconds:
            k = kinds[rng.integers(len(kinds))]
            obj = objs[k]
            x0 = None
            for _ in range(5000):
                x = rng.uniform(-1.5, 1.5, dim) * rng.choice([0.5, 1, 2])
                if obj(x)[1] is not None:
                    x0 = x
                    break
            if x0 is None:
                continue
            budget = int(os.environ.get("BUDGET", 0)) or {6: 20000, 7: 12000, 8: 4000}.get(n, 3000)
            (J, xb, s), ev = cmaes(obj, x0, rng.choice([0.05, 0.2, 0.5]), max_evals=budget, rng=rng)
            if s is None:
                continue
            rec = dict(n=n, kind=int(k), seed=seed, J=J, nonover=int((s <= 1e-9).sum()),
                       T=int(len(s)), min_score=float(s.min()), x=list(map(float, xb)), evals=ev)
            fp.write(json.dumps(rec) + "\n")
            fp.flush()


if __name__ == "__main__":
    from multiprocessing import Pool
    n = int(sys.argv[1])
    tri = load_triangulations()[str(n)]
    kinds = list(range(len(tri))) if sys.argv[2] == "all" else [int(t) for t in sys.argv[2].split(",")]
    nproc, seconds = int(sys.argv[3]), float(sys.argv[4])
    margin = float(sys.argv[5]) if len(sys.argv) > 5 else 0.02
    emb_min = float(sys.argv[6]) if len(sys.argv) > 6 else 0.01
    base = int(time.time()) % 100000 * 100
    with Pool(nproc) as pool:
        pool.map(worker, [(n, kinds, base + i, seconds, margin, emb_min) for i in range(nproc)])
